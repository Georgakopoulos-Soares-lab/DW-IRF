#include <fstream>
#include <iostream>
#include <sstream>
#include <map>
#include <set>
#include <vector>
#include <string>
using namespace std;
vector<string> split(string s){vector<string>v;istringstream f(s);string x;while(getline(f,x,'\t'))v.push_back(x);return v;}
int main(int argc,char**argv){
    if(argc!=2)return 2;ifstream f(argv[1]);string line;set<string>labels;while(getline(f,line))labels.insert(line);
    map<string,int> ix;map<pair<string,string>,vector<long long>>counts;
    while(getline(cin,line)){
        auto x=split(line);
        if(x[0]=="ir_id"){ix.clear();for(int i=0;i<int(x.size());i++)ix[x[i]]=i;continue;}
        string lab=x[ix.at("best_shared_te_subfamily")];
        if(!labels.count(lab) || x[ix.at("best_shared_te_family")]!="LINE/L1" || stod(x[ix.at("best_shared_te_subfamily_fraction")])<.5 || stoi(x[ix.at("spacer_len")])<10000)continue;
        auto&v=counts[{x[ix.at("chrom")],lab}];if(v.empty())v.resize(3);
        v[0]++;v[1]+=x[ix.at("opposite_orientation_te_pair")]=="True";v[2]+=x[ix.at("primary_class_t50")]=="Same-subfamily TE-dominated";
    }
    cout<<"chrom\tsubfamily\tsaved_joined_span_majority\tsaved_opposite_tag\tsaved_primary_TE_dominated\n";
    for(auto&kv:counts)cout<<kv.first.first<<'\t'<<kv.first.second<<'\t'<<kv.second[0]<<'\t'<<kv.second[1]<<'\t'<<kv.second[2]<<'\n';
}
