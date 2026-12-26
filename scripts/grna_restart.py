"""Preserve prior guide evidence and warn before rebuilding integrated AnnData.

Two restart rules:

* `archive_step1c` moves the previous Step 1c products of one library into
  `<namespace>/restarts/<run id>_<library>/`, the step record
  (`<LIB>_grna_matches.record.json`) first, so an interrupted restart never
  leaves a record that describes files already moved away.
* `write_anndata` replaces the final object with no partially written file at
  the final path: the new object is written to a temporary name, the old one
  (and any companion files) is hard-linked into
  `<parent>/grna_restarts/<run id>/`, then one rename replaces it. A failed
  write removes its temporary file and leaves the old object in place.
"""
import json
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

try:
    from scripts import grna_io
except ModuleNotFoundError as _error:
    if _error.name not in ('scripts', 'scripts.grna_io'):
        raise
    import grna_io

# Failed reads of a match file (`<LIB>_grna_failed.tsv.gz`, written by Step 1c / Step 3).
FAILED_READS_SUFFIX = '_grna_failed.tsv.gz'
# Step 1c products of one library, by suffix of `<namespace>/grna_matches/<LIB>`.
# The record (name owned by grna_io) comes first: it is moved before the files it lists.
STEP1C_SUFFIXES = (
    grna_io.MATCH_RECORD_SUFFIX,
    '_grna_matches.tsv.gz', '_grna_matches_unfiltered.tsv.gz', FAILED_READS_SUFFIX,
    '_matching_stats.yaml', '_recovery.json', '_design.yaml', '_relaxed.complete.json')


def run_id():
    return datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid4().hex[:8]


def archive_step1c(namespace, library):
    root = Path(namespace)
    names = [root/'grna_matches'/f'{library}{STEP1C_SUFFIXES[0]}', root/'manifests'/f'{library}.step1c.complete.json']
    names += [root/'grna_matches'/f'{library}{suffix}' for suffix in STEP1C_SUFFIXES[1:]]
    existing = [path for path in names if path.exists()]
    if not existing:
        return None
    archive = root/'restarts'/f'{run_id()}_{library}'
    archive.mkdir(parents=True)
    print(f'WARNING: rebuilding Step 1c for {library}; previous guide evidence is preserved in {archive}', flush=True)
    moves = []
    for path in existing:
        dest = archive/path.relative_to(root)
        dest.parent.mkdir(parents=True, exist_ok=True)
        path.rename(dest)
        moves.append({'original': str(path), 'archived': str(dest)})
    (archive/'relocation.json').write_text(json.dumps(moves, indent=2)+'\n')
    return archive


def _annotation_summary(destination):
    """Slots of the previous object (read with h5py); {} when it cannot be read."""
    summary = {}
    try:
        import h5py
        with h5py.File(destination, 'r') as handle:
            for slot in ('obs', 'var'):
                columns = list(handle[slot].attrs.get('column-order', [])) if slot in handle else []
                summary[slot] = [str(x.decode() if isinstance(x, bytes) else x) for x in columns]
            for slot in ('obsm', 'varm', 'layers', 'uns', 'obsp', 'varp'):
                summary[slot] = list(handle[slot]) if slot in handle else []
    except (OSError, ImportError) as error:
        summary = {'unreadable': f'{type(error).__name__}: {error}'}
    return summary


def _link_or_copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(source, target)
    except OSError:
        shutil.copy2(source, target)


def _remove_quietly(path):
    try:
        os.unlink(path)
    except FileNotFoundError:
        pass


def _default_writer(adata, path):
    adata.write_h5ad(path)


def write_anndata(adata, destination, *, writer=None, staged=(), retire=(), archive_files=None):
    """Write `adata` to `destination` by link-then-rename; return the archive or None.

    writer         `writer(adata, path)` writes the object (default
                   `adata.write_h5ad(path)`).
    staged         `(staging, final)` pairs of companion files already written
                   to a staging name; each existing `final` is archived, then
                   the staging file is renamed onto it.
    retire         companion files of the previous object that the new one no
                   longer has; they are archived and removed.
    archive_files  `{name: text}` written into the archive (for example the
                   previous completion record, removed before the rebuild).

    The new object goes to a temporary name beside `destination`; a failed
    write removes it (and the staging files) and changes nothing else. Then
    the previous object and companions are hard-linked (or copied where links
    are not supported) into `<parent>/grna_restarts/<run id>/`, the staged
    files are renamed into place, the retired ones removed, and one rename
    puts the new object at `destination`. A failure in any of these steps
    rolls back (`_roll_back`): the temporary object and staging files are
    removed and replaced or removed companions are restored, so the previous
    object never sits beside new companion files.
    """
    destination = Path(destination)
    writer = writer or _default_writer
    identifier = run_id()
    archive = destination.parent/'grna_restarts'/identifier
    temporary = destination.with_name(f'.{destination.stem}.{identifier}.h5ad')
    staged = [(Path(stage), Path(final)) for stage, final in staged]
    retire = [Path(path) for path in retire]
    try:
        writer(adata, temporary)
    except BaseException:
        _remove_quietly(temporary)
        for stage, _ in staged:
            _remove_quietly(stage)
        raise
    companions = [final for _, final in staged if final.exists()] + [path for path in retire if path.exists()]
    keep = destination.exists() or companions or archive_files

    def archived(path):
        try:
            relative = path.resolve().relative_to(destination.parent.resolve())
        except ValueError:
            relative = Path(path.name)
        return archive/relative

    created_archive = False
    renamed, removed = [], []
    try:
        if keep:
            archive.mkdir(parents=True)
            created_archive = True
        if destination.exists():
            summary = _annotation_summary(destination)
            print('WARNING: Step 5 rebuilds AnnData from GEX and guide products. Existing downstream '
                  'annotations, embeddings, layers and analyses are not merged into the rebuilt file.', flush=True)
            print(f'The complete previous AnnData will be preserved at {archive/destination.name}', flush=True)
            print('Previous annotation inventory: ' + json.dumps(summary), flush=True)
            _link_or_copy(destination, archive/destination.name)
            (archive/'annotations.json').write_text(json.dumps(summary, indent=2)+'\n')
        for path in companions:
            _link_or_copy(path, archived(path))
        for name, text in (archive_files or {}).items():
            (archive/name).write_text(text)
        for stage, final in staged:
            final.parent.mkdir(parents=True, exist_ok=True)
            os.replace(stage, final)
            renamed.append(final)
        for path in retire:
            if path.exists():
                os.unlink(path)
                removed.append(path)
        os.replace(temporary, destination)
    except BaseException:
        _roll_back(temporary, staged, renamed, removed, companions, archived,
                   archive if created_archive else None)
        raise
    return archive if keep else None


def _roll_back(temporary, staged, renamed, removed, companions, archived, archive):
    """Undo a replacement that stopped after the new object was written.

    The temporary object and staging files not yet renamed are removed; each
    companion already replaced or removed is put back from its archived link
    (a companion that did not exist before is removed); the archive made by
    this call is then removed, since the previous files are all in place again.
    A step of the roll-back that fails is reported and the archive is kept.
    """
    complete = True
    _remove_quietly(temporary)
    for stage, _ in staged:
        _remove_quietly(stage)
    previous = set(companions)
    for path in renamed + removed:
        try:
            if path in previous:
                os.replace(archived(path), path)
            else:
                _remove_quietly(path)
        except OSError as error:
            complete = False
            print(f'WARNING: could not restore {path} from {archived(path)} ({error}); '
                  'the previous file stays in the archive', flush=True)
    if archive is not None and complete:
        shutil.rmtree(archive, ignore_errors=True)
    elif archive is not None:
        print(f'WARNING: the interrupted replacement left its archive at {archive}', flush=True)
