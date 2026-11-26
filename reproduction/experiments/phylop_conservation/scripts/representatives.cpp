// hg38 phyloP-blind locus representatives and full-arm gene containment.
// All input/output coordinates below are BED 0-based, half-open after parsing.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
vector<string> split(const string&s,char d='\t'){vector<string>v;stringstream z(s);string x;while(getline(z,x,d))v.push_back(x);return v;}
struct IR{string id;int l,e,r,t;double identity,score;int n=1;};
struct Gene{string id;int s,e;};
bool reciprocal(int a,int b,int c,int d){int o=min(b,d)-max(a,c);return o>0&&5LL*o>=4LL*(b-a)&&5LL*o>=4LL*(d-c);}
uint64_t key(int a,int b){return (uint64_t(uint32_t(a))<<32)|uint32_t(b);}
int main(int argc,char**argv){
 if(argc!=7){cerr<<"source.tsv genes.tsv chrom reps.tsv same_gene.tsv counts.tsv\n";return 2;}
 string chrom=argv[3],line;vector<IR> calls;ifstream f(argv[1]);getline(f,line);
 while(getline(f,line)){auto v=split(line);if(v.size()<18)continue;calls.push_back({chrom+"|"+v[0],stoi(v[5])-1,stoi(v[6]),stoi(v[7])-1,stoi(v[8]),stod(v[14]),stod(v[16]),1});}
 vector<int>order(calls.size());iota(order.begin(),order.end(),0);
 sort(order.begin(),order.end(),[&](int i,int j){auto&a=calls[i];auto&b=calls[j];if(a.score!=b.score)return a.score>b.score;int al=a.e-a.l+a.t-a.r,bl=b.e-b.l+b.t-b.r;if(al!=bl)return al>bl;return a.id<b.id;});
 vector<int>reps;unordered_map<uint64_t,vector<int>>bins;
 for(int i:order){auto&a=calls[i];int lc=(a.l+a.e)/2,rc=(a.r+a.t)/2;int lw=max(10000,int(ceil(.25*(a.e-a.l)))),rw=max(10000,int(ceil(.25*(a.t-a.r))));int match=-1;
  for(int lb=max(0,(lc-lw)/10000);lb<=(lc+lw)/10000&&match<0;lb++)for(int rb=max(0,(rc-rw)/10000);rb<=(rc+rw)/10000&&match<0;rb++){
   auto it=bins.find(key(lb,rb));if(it==bins.end())continue;
   for(int j:it->second){auto&b=calls[j];if(reciprocal(a.l,a.e,b.l,b.e)&&reciprocal(a.r,a.t,b.r,b.t)){match=j;break;}}
  }
  if(match>=0)calls[match].n++;else{reps.push_back(i);bins[key(lc/10000,rc/10000)].push_back(i);}
 }
 vector<Gene>genes;ifstream gf(argv[2]);getline(gf,line);while(getline(gf,line)){auto v=split(line);if(v[0]==chrom)genes.push_back({v[3],stoi(v[1]),stoi(v[2])});}
 sort(genes.begin(),genes.end(),[](auto&a,auto&b){return a.s<b.s;});vector<int>prefix;int mx=0;for(auto&g:genes){mx=max(mx,g.e);prefix.push_back(mx);}
 auto containing=[&](int s,int e){vector<string>out;auto it=upper_bound(genes.begin(),genes.end(),s,[](int a,const Gene&g){return a<g.s;});for(int j=int(it-genes.begin())-1;j>=0&&prefix[j]>=e;j--)if(genes[j].e>=e)out.push_back(genes[j].id);sort(out.begin(),out.end());return out;};
 ofstream ro(argv[4]),sg(argv[5]);string header="ir_id\tchrom\tleft_start\tleft_end\tright_start\tright_end\tleft_length\tright_length\tspacer_length\tidentity\tscore\tcluster_size";ro<<header<<'\n';sg<<header<<"\tsame_gene_ids\n";
 long both=0,same=0,zero=0,one=0,different=0;
 sort(reps.begin(),reps.end(),[&](int i,int j){auto&a=calls[i];auto&b=calls[j];if(a.l!=b.l)return a.l<b.l;if(a.r!=b.r)return a.r<b.r;return a.id<b.id;});
 for(int i:reps){auto&a=calls[i];stringstream z;z.precision(12);z<<a.id<<'\t'<<chrom<<'\t'<<a.l<<'\t'<<a.e<<'\t'<<a.r<<'\t'<<a.t<<'\t'<<a.e-a.l<<'\t'<<a.t-a.r<<'\t'<<a.r-a.e<<'\t'<<a.identity<<'\t'<<a.score<<'\t'<<a.n;ro<<z.str()<<'\n';auto left=containing(a.l,a.e),right=containing(a.r,a.t);if(left.empty()&&right.empty())zero++;else if(left.empty()||right.empty())one++;else both++;
  vector<string>shared;set_intersection(left.begin(),left.end(),right.begin(),right.end(),back_inserter(shared));
  if(!shared.empty()){same++;sg<<z.str()<<'\t';for(size_t k=0;k<shared.size();k++){if(k)sg<<';';sg<<shared[k];}sg<<'\n';}else if(!left.empty()&&!right.empty())different++;
 }
 ofstream co(argv[6]);co<<"chrom\tretained_calls\trepresentative_irs\tneither_arm_contained_in_gene\tone_arm_contained_in_gene\tboth_arms_in_any_genes\tboth_arms_different_genes_only\tsame_gene_irs\n"<<chrom<<'\t'<<calls.size()<<'\t'<<reps.size()<<'\t'<<zero<<'\t'<<one<<'\t'<<both<<'\t'<<different<<'\t'<<same<<'\n';
 cerr<<chrom<<": "<<calls.size()<<" retained, "<<reps.size()<<" representatives, "<<same<<" same-gene\n";
}
