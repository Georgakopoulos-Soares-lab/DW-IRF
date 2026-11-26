// Reuse the original hg38 IR index, pair membership and offset implementation.
// The immutable source snapshot is staged into ../vendor by the staging script.
#define main saved_sv_engine_main
#include "../vendor/sv_ir_paired.cpp"
#undef main

int main(int argc,char**argv){
 try {
  if(argc!=8)throw std::runtime_error("usage: tcga_quality CHROM EVENTS IR_ROOT SIZES COUNTS_OUT OBSERVED_OUT ITERATIONS");
  string chrom=argv[1];int cidx=chrom_index(chrom),sz=read_chrom_size(argv[4],chrom),niter=std::stoi(argv[7]);
  if(cidx<0||niter<0||niter>200)throw std::runtime_error("bad chromosome or iteration budget");
  ArmIndex index(sz);index.load(find_ir_path(argv[3],chrom));
  struct QEvent{long long id;int cs,p1,p2,group,hq;};std::vector<QEvent> evs;
  std::ifstream in(argv[2]);string line;if(!in)throw std::runtime_error("missing events");std::getline(in,line);
  while(std::getline(in,line)){auto f=split_tab(line);if(f.size()!=6)throw std::runtime_error("event schema");
   evs.push_back({std::stoll(f[0]),std::stoi(f[1]),std::stoi(f[2]),std::stoi(f[3]),std::stoi(f[4]),std::stoi(f[5])});}
  std::ofstream out(argv[5]),obs(argv[6]);
  out<<"iteration\tcallset_index\torientation_group\toriginal_positive\thigh_quality_positive\n";
  obs<<"event_index\tcallset_index\tchrom\tpos1\tpos2\torientation_group\thigh_quality\n";
  for(int it=0;it<=niter;it++){
   std::map<std::pair<int,int>,std::array<int,2>> counts;
   for(const auto&e:evs){int a=e.p1,b=e.p2;
    if(it){int offset=offset_for(20260910ULL+it,e.cs,cidx,sz);a=shift_pos(a,offset,sz);b=shift_pos(b,offset,sz);}
    if(actual_pairs(index.hits(a),index.hits(b),a,b).empty())continue;
    for(int g:{0,e.group}){ // group is 1 or 2 for every retained intrachromosomal row
     auto&v=counts[{e.cs,g}];v[0]++;v[1]+=e.hq;}
    if(!it)obs<<e.id<<'\t'<<e.cs<<'\t'<<chrom<<'\t'<<e.p1<<'\t'<<e.p2<<'\t'<<e.group<<'\t'<<e.hq<<'\n';
   }
   for(const auto&kv:counts)out<<it<<'\t'<<kv.first.first<<'\t'<<kv.first.second<<'\t'<<kv.second[0]<<'\t'<<kv.second[1]<<'\n';
  }
  return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
