#define main saved_architecture_main
#include "arm_architecture.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=2)return 2;string line;AnnotationIndex l1;ifstream f(argv[1]);
    while(getline(f,line)){auto x=split(line);if(x[3]=="L1")l1.blocks.push_back({stoi(x[0]),stoi(x[1]),x[2],x[3],x[4],x[5]});}
    l1.build();cout<<"start\tend\tany_l1_copy_count\tany_l1_max_copy_bp\tany_l1_max_tract_bp\tany_l1_max_contiguous_bp\n";
    while(getline(cin,line)){
        auto x=split(line);int a=stoi(x[0]),b=stoi(x[1]);map<string,vector<Interval>>copies;vector<Interval> any;int maxtract=0,maxcopy=0,maxcontig=0;
        for(auto v:l1.overlaps(a,b)){int s=max(a,v.start),e=min(b,v.end);copies[v.copy].emplace_back(s,e);any.emplace_back(s,e);maxtract=max(maxtract,e-s);}
        for(auto& kv:copies)maxcopy=max(maxcopy,int(union_bp(kv.second)));
        sort(any.begin(),any.end());int s=-1,e=-1;
        for(auto v:any){if(v.first>e){if(s>=0)maxcontig=max(maxcontig,e-s);s=v.first;e=v.second;}else e=max(e,v.second);}
        if(s>=0)maxcontig=max(maxcontig,e-s);
        cout<<a<<'\t'<<b<<'\t'<<copies.size()<<'\t'<<maxcopy<<'\t'<<maxtract<<'\t'<<maxcontig<<'\n';
    }
    return 0;
}
