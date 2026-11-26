#define main saved_architecture_main
#include "arm_architecture.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=3)return 2;
    AnnotationIndex alu;string line;ifstream input(argv[1]);
    while(getline(input,line)){auto x=split(line);if(x[3]=="Alu")alu.blocks.push_back({stoi(x[0]),stoi(x[1]),x[2],x[3],x[4],x[5]});}
    alu.build();ifstream pairs(argv[2]);getline(pairs,line);cout<<"pair_id\tleft_alu_bp\tright_alu_bp\tcompatible_opposite\tcompatible_majority\tsubfamily\tleft_copy\tright_copy\tleft_tract_start\tleft_tract_end\tright_tract_start\tright_tract_end\n";
    while(getline(pairs,line)){
        auto x=split(line);int a=stoi(x[2]),b=stoi(x[3]),c=stoi(x[4]),d=stoi(x[5]);
        auto left=alu.overlaps(a,b),right=alu.overlaps(c,d);vector<Interval>L,R;
        for(auto &v:left)L.emplace_back(max(a,v.start),min(b,v.end));
        for(auto &v:right)R.emplace_back(max(c,v.start),min(d,v.end));
        int compatible=0,majority=0;double best=0;Block bestL{},bestR{};
        for(auto& v:left)for(auto& w:right){
            if(v.label!=w.label || v.strand==w.strand || v.copy==w.copy)continue;
            compatible=1;double f=min(double(min(b,v.end)-max(a,v.start))/(b-a),double(min(d,w.end)-max(c,w.start))/(d-c));
            if(f>=.5)majority=1;
            if(f>best){best=f;bestL=v;bestR=w;}
        }
        cout<<x[0]<<'\t'<<union_bp(L)<<'\t'<<union_bp(R)<<'\t'<<compatible<<'\t'<<majority<<'\t'<<(compatible?bestL.label:"NA")<<'\t'<<(compatible?bestL.copy:"NA")<<'\t'<<(compatible?bestR.copy:"NA")<<'\t'<<max(a,bestL.start)<<'\t'<<min(b,bestL.end)<<'\t'<<max(c,bestR.start)<<'\t'<<min(d,bestR.end)<<'\n';
    }
}
