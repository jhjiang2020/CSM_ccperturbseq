"""Exercise the compiled paired-reader and every two-anchor-substitution seed case."""
import csv
import gzip
import itertools
import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

class SeedScannerTests(unittest.TestCase):
    def test_all_two_substitution_anchor_cases_and_pair_contract(self):
        binary=os.environ['SEED_SCANNER']
        stem='GTTTGAGAGCTAAGCAGGA';tracr='GACTGCTTAGCAAGTT'
        seeds=[stem[:9],stem[9:],tracr];anchor=stem+tracr
        seqs=['A'*120]
        for left,right in itertools.combinations(range(len(anchor)),2):
            for a,b in itertools.product('ACGT',repeat=2):
                if a==anchor[left] or b==anchor[right]:continue
                mutated=list(anchor);mutated[left]=a;mutated[right]=b
                seqs.append('AAGCAGTGGTATCAACGCAGAGTGAATGGG'+'G'*57+''.join(mutated[:19])+'ACGTACG'+''.join(mutated[19:]))
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);(d/'seeds').write_text('\n'.join(seeds)+'\n')
            for mate in ('R1','R2'):
                with gzip.open(d/(mate+'.gz'),'wt') as h:
                    for i,s in enumerate(seqs):
                        s=s if mate=='R1' else 'C'*90
                        h.write(f'@r{i} 1:N:0:1\n{s}\n+\n'+('I'*len(s))+'\n')
            def run(n):
                return subprocess.run([binary,str(d/'R1.gz'),str(d/'R2.gz'),str(d/'out.gz'),str(d/'summary'),str(d/'seeds'),str(n)],capture_output=True,text=True)
            result=run(0);self.assertEqual(result.returncode,0,result.stderr)
            summary=json.loads((d/'summary').read_text())
            self.assertEqual(summary['raw_pairs'],len(seqs));self.assertEqual(summary['seed_candidates'],len(seqs)-1)
            with gzip.open(d/'out.gz','rt') as h:
                rows=list(csv.DictReader(h,delimiter='\t'))
            self.assertEqual(rows[0]['read_id'],'r1');self.assertEqual(rows[-1]['read_id'],f'r{len(seqs)-1}')
            self.assertEqual(rows[0]['r2_seq'],'C'*90)
            result=run(7);self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(json.loads((d/'summary').read_text())['raw_pairs'],7)
            with gzip.open(d/'R2.gz','wt') as h:h.write('@wrong\nC\n+\nI\n')
            result=run(0);self.assertNotEqual(result.returncode,0)

if __name__=='__main__':unittest.main()
