#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <tuple>
#include <cmath>
using namespace std;
struct Row{int a,b,c,d,n=1;string id;double ident;};
bool match(int a,int b,int c,int d,double t){return min(b,d)-max(a,c)>=t*max(b-a,d-c);}
int main(int argc,char** argv){
 double t=stod(argv[1]); cout<<"chrom\tcall_id\tls\tle\trs\tre\tidentity\tn_calls\n";
 long long seen=0,eligible=0,groups=0;
 for(int i=2;i<argc;i++){
 ifstream f(argv[i]); if(!f)return 1;string l,chr;getline(f,l);vector<Row> v;
 while(getline(f,l)){
  seen++; vector<string> x;size_t p=0,q;while((q=l.find('\t',p))!=string::npos){x.push_back(l.substr(p,q-p));p=q+1;}x.push_back(l.substr(p));
  if(x.size()!=21)return 2;chr=x[4];Row r{stoi(x[5])-1,stoi(x[6]),stoi(x[7])-1,stoi(x[8]),1,x[0],stod(x[14])};
  if(r.a<0||r.b-r.a<1000||r.d-r.c<1000||r.c-r.b<10000||!isfinite(r.ident)||r.ident<0||r.ident>100)continue;
  eligible++;v.push_back(move(r));
 }
 stable_sort(v.begin(),v.end(),[](auto &a,auto &b){return tie(a.a,a.b,a.c,a.d,a.id)<tie(b.a,b.b,b.c,b.d,b.id);});
 vector<vector<int>> bins(32);
 for(int j=0;j<(int)v.size();j++){
 auto &r=v[j];int len=r.b-r.a, k=31-__builtin_clz(len),best=-1;
 for(int g=max(0,k-1);g<=min(30,k+1);g++){
 auto &z=bins[g];for(auto it=z.rbegin();it!=z.rend();it++){
 auto &s=v[*it]; if(r.a-s.a>(1-t)*len/t+1)break;
 if(match(r.a,r.b,s.a,s.b,t)&&match(r.c,r.d,s.c,s.d,t))best=max(best,*it);
 }}
 if(best>=0){v[best].n++;continue;}
 bins[k].push_back(j);
 }
 for(auto &bin:bins)for(int j:bin){auto &r=v[j];groups++;cout<<chr<<'\t'<<r.id<<'\t'<<r.a<<'\t'<<r.b<<'\t'<<r.c<<'\t'<<r.d<<'\t'<<r.ident<<'\t'<<r.n<<'\n';}
 }
 cerr<<seen<<'\t'<<eligible<<'\t'<<groups<<'\n';
}
