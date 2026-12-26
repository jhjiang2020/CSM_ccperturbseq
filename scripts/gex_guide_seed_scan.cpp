// Lossless seed prefilter for <=2 combined stem/tracr substitutions.
// Aho-Corasick scans R1 once; a second thread decodes synchronized R2.
#include <zlib.h>
#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <deque>
#include <fstream>
#include <iostream>
#include <mutex>
#include <queue>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

struct Lines {
    gzFile file;
    std::vector<char> buffer;
    size_t pos=0,end=0;
    explicit Lines(const std::string& path):buffer(4*1024*1024) {
        file=gzopen(path.c_str(),"rb");
        if(!file) throw std::runtime_error("Cannot open "+path);
        gzbuffer(file,4*1024*1024);
    }
    ~Lines(){gzclose(file);}
    bool next(std::string* line) {
        if(line) line->clear();
        bool any=false;
        for(;;){
            if(pos==end){
                int n=gzread(file,buffer.data(),buffer.size());
                if(n<0) throw std::runtime_error("gzip decode error");
                if(n==0) return any;
                pos=0;end=n;
            }
            const char* begin=buffer.data()+pos;
            const char* nl=static_cast<const char*>(memchr(begin,'\n',end-pos));
            size_t count=nl?static_cast<size_t>(nl-begin):end-pos;
            if(line) line->append(begin,count);
            any=true;pos+=count+(nl?1:0);
            if(nl){if(line&&!line->empty()&&line->back()=='\r')line->pop_back();return true;}
        }
    }
};

struct Record {std::string h,s,p,q;};
bool read_record(Lines& in,Record* r){
    if(!in.next(r?&r->h:nullptr))return false;
    if(!in.next(r?&r->s:nullptr)||!in.next(r?&r->p:nullptr)||!in.next(r?&r->q:nullptr))
        throw std::runtime_error("Truncated FASTQ");
    if(r&&(r->h.empty()||r->h[0]!='@'||r->p.empty()||r->p[0]!='+'||r->s.size()!=r->q.size()))
        throw std::runtime_error("Malformed FASTQ");
    return true;
}
std::string id(const std::string& h){return h.substr(1,h.find(' ')-1);}

struct Matcher {
    struct Node {std::array<int,5> next{};int fail=0;bool hit=false;};
    std::vector<Node> nodes{Node{}};
    std::array<int,256> alphabet{};
    explicit Matcher(const std::vector<std::string>& seeds){
        alphabet.fill(4);alphabet['A']=0;alphabet['C']=1;alphabet['G']=2;alphabet['T']=3;
        for(const auto& seed:seeds){int state=0;for(unsigned char c:seed){int a=alphabet[c];
            if(!nodes[state].next[a]){nodes[state].next[a]=nodes.size();nodes.push_back(Node{});}
            state=nodes[state].next[a];}nodes[state].hit=true;}
        std::queue<int> q;
        for(int a=0;a<5;++a)if(nodes[0].next[a])q.push(nodes[0].next[a]);
        while(!q.empty()){int s=q.front();q.pop();for(int a=0;a<5;++a){int n=nodes[s].next[a];
            if(n){nodes[n].fail=nodes[nodes[s].fail].next[a];nodes[n].hit=nodes[n].hit||nodes[nodes[n].fail].hit;q.push(n);}
            else nodes[s].next[a]=nodes[nodes[s].fail].next[a];}}
    }
    bool matches(const std::string& s)const {int state=0;for(unsigned char c:s){state=nodes[state].next[alphabet[c]];if(nodes[state].hit)return true;}return false;}
};

struct Candidate {size_t offset;uint64_t ordinal;Record record;};
struct Batch {size_t count=0;std::vector<Candidate> selected;};

int main(int argc,char** argv){
    if(argc!=7){std::cerr<<"usage: scan R1 R2 candidates.tsv.gz summary.json seeds.txt max_reads\n";return 2;}
    try{
        std::ifstream seed_file(argv[5]);std::vector<std::string> seeds;std::string seed;
        while(std::getline(seed_file,seed))if(!seed.empty())seeds.push_back(seed);
        if(seeds.empty())throw std::runtime_error("No seeds");
        Matcher matcher(seeds);Lines first(argv[1]),second(argv[2]);
        gzFile output=gzopen(argv[3],"wb1");if(!output)throw std::runtime_error("Cannot open output");
        gzputs(output,"ordinal\tread_id\tr1_seq\tr1_qual\tr2_seq\tr2_qual\n");
        uint64_t max_reads=std::stoull(argv[6]),seen=0,emitted=0,paired=0;
        std::mutex mutex;std::condition_variable available,room;std::deque<Batch> pending;
        bool finished=false;std::exception_ptr reader_error;
        std::thread mate([&]{try{for(;;){Batch batch;{
            std::unique_lock<std::mutex> lock(mutex);available.wait(lock,[&]{return finished||!pending.empty();});
            if(pending.empty())break;batch=std::move(pending.front());pending.pop_front();room.notify_one();}
            size_t candidate_index=0;
            for(size_t i=0;i<batch.count;++i){bool wanted=candidate_index<batch.selected.size()&&batch.selected[candidate_index].offset==i;
                Record r;if(!read_record(second,wanted?&r:nullptr))throw std::runtime_error("R2 shorter than R1");++paired;
                if(wanted){const auto& c=batch.selected[candidate_index++];if(id(c.record.h)!=id(r.h))throw std::runtime_error("Read ID mismatch");
                    std::string line=std::to_string(c.ordinal)+"\t"+id(r.h)+"\t"+c.record.s+"\t"+c.record.q+"\t"+r.s+"\t"+r.q+"\n";
                    if(gzwrite(output,line.data(),line.size())<=0)throw std::runtime_error("Output write error");++emitted;}}
        }
        if(!max_reads&&read_record(second,nullptr))throw std::runtime_error("R2 longer than R1");
        }catch(...){reader_error=std::current_exception();{std::lock_guard<std::mutex> lock(mutex);finished=true;}room.notify_all();}});
        try{
            bool eof=false;
            while(!eof&&(!max_reads||seen<max_reads)){
                Batch batch;for(size_t i=0;i<10000&&(!max_reads||seen<max_reads);++i){Record r;
                    if(!read_record(first,&r)){eof=true;break;}++seen;
                    if(matcher.matches(r.s))batch.selected.push_back(Candidate{i,seen,std::move(r)});++batch.count;}
                if(batch.count){std::unique_lock<std::mutex> lock(mutex);room.wait(lock,[&]{return pending.size()<8||finished;});
                    if(finished)break;pending.push_back(std::move(batch));available.notify_one();}
                if(seen&&seen%10000000==0)std::cerr<<"R1_records="<<seen<<"\n";
            }
        }catch(...){ {std::lock_guard<std::mutex> lock(mutex);finished=true;}available.notify_all();mate.join();gzclose(output);throw;}
        {std::lock_guard<std::mutex> lock(mutex);finished=true;}available.notify_all();mate.join();gzclose(output);
        if(reader_error)std::rethrow_exception(reader_error);
        if(seen!=paired)throw std::runtime_error("Pair count mismatch");
        std::ofstream summary(argv[4]);summary<<"{\"raw_pairs\":"<<seen<<",\"seed_candidates\":"<<emitted<<",\"mate_pairs\":"<<paired<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    return 0;
}
