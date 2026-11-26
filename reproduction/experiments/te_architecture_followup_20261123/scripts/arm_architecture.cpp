// Query exact annotation blocks for streamed locus80 IR representatives.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using Interval = pair<int,int>;
vector<string> split(const string& line, char delimiter='\t') {
    vector<string> result; string value; istringstream input(line);
    while (getline(input,value,delimiter)) result.push_back(value);
    return result;
}
long long union_bp(vector<Interval> intervals) {
    sort(intervals.begin(),intervals.end()); long long total=0; int start=-1,end=-1;
    for (auto interval:intervals) {
        if (interval.first>end) {if(start>=0)total+=end-start;start=interval.first;end=interval.second;}
        else end=max(end,interval.second);
    }
    return total+(start<0?0:end-start);
}
struct Block {int start,end;string label,family,strand,copy;};
struct AnnotationIndex {
    vector<Block> blocks; vector<int> starts,maxends;
    void build() {
        sort(blocks.begin(),blocks.end(),[](const Block&a,const Block&b){return a.start<b.start;});
        int end=0; for(auto& b:blocks){starts.push_back(b.start);end=max(end,b.end);maxends.push_back(end);}
    }
    vector<Block> overlaps(int start,int end) const {
        vector<Block> result;
        int i=int(lower_bound(starts.begin(),starts.end(),end)-starts.begin())-1;
        for(;i>=0 && maxends[i]>start;--i) if(blocks[i].end>start)result.push_back(blocks[i]);
        return result;
    }
};
struct Mask {
    vector<int> starts,ends; vector<long long> sums{0};
    void load(const string& filename,const string& chrom) {
        ifstream f(filename);string line;vector<Interval> v;
        while(getline(f,line)){auto x=split(line);if(x.size()>=3 && x[0]==chrom)v.emplace_back(stoi(x[1]),stoi(x[2]));}
        sort(v.begin(),v.end());vector<Interval> merged;
        for(auto p:v){if(merged.empty() || p.first>merged.back().second)merged.push_back(p);else merged.back().second=max(merged.back().second,p.second);}
        for(auto p:merged){starts.push_back(p.first);ends.push_back(p.second);sums.push_back(sums.back()+p.second-p.first);}
    }
    long long prefix(int coordinate)const {
        int i=lower_bound(starts.begin(),starts.end(),coordinate)-starts.begin();
        return sums[i]-(i?max(0,ends[i-1]-coordinate):0);
    }
    long long count(int start,int end)const{return prefix(end)-prefix(start);}
};
struct Stats {
    int bp=0,ncopies=0,maxcopy=0,maxtract=0,maxcontiguous=0;
    set<string> strands;
};
struct Arm {map<string,Stats> labels;int all_l1=0,top_bp=0;string top_label;};
Arm describe(int start,int end,const AnnotationIndex& l1,const AnnotationIndex& all,const set<string>& focal) {
    Arm out;map<string,vector<Interval>> labels;map<string,map<string,vector<Interval>>> copies;
    map<string,set<string>> strands;vector<Interval> any;
    for(auto& b:l1.overlaps(start,end)){
        Interval iv{max(start,b.start),min(end,b.end)};any.push_back(iv);
        if(!focal.count(b.label))continue;
        labels[b.label].push_back(iv);copies[b.label][b.copy].push_back(iv);strands[b.label].insert(b.strand);
    }
    if(labels.empty())return out;
    out.all_l1=union_bp(any);
    map<string,vector<Interval>> repeats;
    for(auto& b:all.overlaps(start,end))repeats[b.label].emplace_back(max(start,b.start),min(end,b.end));
    for(auto& kv:repeats){int n=union_bp(kv.second);if(n>out.top_bp){out.top_bp=n;out.top_label=kv.first;}}
    for(auto& kv:labels){
        Stats stats;stats.bp=union_bp(kv.second);stats.ncopies=copies[kv.first].size();stats.strands=strands[kv.first];
        for(auto& copy:copies[kv.first]){
            stats.maxcopy=max(stats.maxcopy,int(union_bp(copy.second)));
            for(auto interval:copy.second)stats.maxtract=max(stats.maxtract,interval.second-interval.first);
        }
        auto v=kv.second;sort(v.begin(),v.end());int a=-1,b=-1;
        for(auto iv:v){if(iv.first>b){if(a>=0)stats.maxcontiguous=max(stats.maxcontiguous,b-a);a=iv.first;b=iv.second;}else b=max(b,iv.second);}
        if(a>=0)stats.maxcontiguous=max(stats.maxcontiguous,b-a);
        out.labels[kv.first]=stats;
    }
    return out;
}
int main(int argc,char**argv){
    if(argc!=7){cerr<<"annotation labels chrom sd censat outprefix\n";return 2;}
    string chrom=argv[3],line;ifstream f(argv[1]),fl(argv[2]);set<string> focal;
    while(getline(fl,line))focal.insert(line);
    AnnotationIndex all,l1;
    while(getline(f,line)){auto x=split(line);Block b{stoi(x[0]),stoi(x[1]),x[2],x[3],x[4],x[5]};all.blocks.push_back(b);if(b.family=="L1")l1.blocks.push_back(b);}
    all.build();l1.build();Mask sd,cen;sd.load(argv[4],chrom);cen.load(argv[5],chrom);
    ofstream arms(string(argv[6])+".arms.tsv"),pairs(string(argv[6])+".pairs.tsv");
    arms<<"ir_id\tchrom\tsubfamily\tside\tstart\tend\tlength\tfocal_bp\tall_l1_bp\tn_copies\tmax_copy_bp\tmax_tract_bp\tmax_contiguous_bp\ttop_repeat_label\ttop_repeat_bp\tspacer\tidentity\tsd_bp\tcensat_bp\tcluster_size\n";
    pairs<<"ir_id\tchrom\tsubfamily\tleft_start\tleft_end\tright_start\tright_end\tleft_bp\tright_bp\tspacer\tidentity\topposite_copies\tsd_left_bp\tsd_right_bp\tcensat_left_bp\tcensat_right_bp\tcluster_size\tprevious_class\n";
    getline(cin,line);auto header=split(line);map<string,int> ix;for(int i=0;i<int(header.size());++i)ix[header[i]]=i;
    long long total=0,associated=0,armcount=0;
    while(getline(cin,line)){
        auto x=split(line);if(x.size()!=header.size())return 3;
        auto value=[&](string name)->string{return x[ix.at(name)];};
        int a=stoi(value("left_start"))-1,b=stoi(value("left_end")),c=stoi(value("right_start"))-1,d=stoi(value("right_end"));
        if(b-a!=stoi(value("arm_len_left")) || d-c!=stoi(value("arm_len_right")) || c-b!=stoi(value("spacer_len")))return 4;
        total++; Arm left=describe(a,b,l1,all,focal),right=describe(c,d,l1,all,focal);
        set<string> labs;for(auto kv:left.labels)labs.insert(kv.first);for(auto kv:right.labels)labs.insert(kv.first);
        if(labs.empty())continue;associated++;
        for(auto lab:labs){
            Stats L=left.labels.count(lab)?left.labels.at(lab):Stats{},R=right.labels.count(lab)?right.labels.at(lab):Stats{};
            bool opposite=(L.strands.count("+")&&R.strands.count("C")) || (L.strands.count("C")&&R.strands.count("+")) || (L.strands.count("+")&&R.strands.count("-")) || (L.strands.count("-")&&R.strands.count("+"));
            pairs<<value("ir_id")<<'\t'<<chrom<<'\t'<<lab<<'\t'<<a<<'\t'<<b<<'\t'<<c<<'\t'<<d<<'\t'<<L.bp<<'\t'<<R.bp<<'\t'<<c-b<<'\t'<<value("identity")<<'\t'<<opposite<<'\t'<<sd.count(a,b)<<'\t'<<sd.count(c,d)<<'\t'<<cen.count(a,b)<<'\t'<<cen.count(c,d)<<'\t'<<value("locus80_cluster_size")<<'\t'<<value("primary_class_t50")<<'\n';
            for(int side=0;side<2;++side){
                const Arm& arm=side?right:left;Stats st=side?R:L;if(!st.bp)continue;int start=side?c:a,end=side?d:b;
                arms<<value("ir_id")<<'\t'<<chrom<<'\t'<<lab<<'\t'<<(side?"R":"L")<<'\t'<<start<<'\t'<<end<<'\t'<<end-start<<'\t'<<st.bp<<'\t'<<arm.all_l1<<'\t'<<st.ncopies<<'\t'<<st.maxcopy<<'\t'<<st.maxtract<<'\t'<<st.maxcontiguous<<'\t'<<arm.top_label<<'\t'<<arm.top_bp<<'\t'<<c-b<<'\t'<<value("identity")<<'\t'<<sd.count(start,end)<<'\t'<<cen.count(start,end)<<'\t'<<value("locus80_cluster_size")<<'\n';armcount++;
            }
        }
    }
    cerr<<chrom<<'\t'<<total<<'\t'<<associated<<'\t'<<armcount<<'\n';
    return 0;
}
