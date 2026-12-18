// Exhaustive Myers substring endpoint scan, SIMD across independent queries.
// Each lane is an independent scalar recurrence. Free reference-prefix cost.
// Output is deterministic worker order; no endpoint truncation or seed heuristic.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <stdexcept>
#include <cctype>
#include <thread>
#include <algorithm>
#include <exception>
#if defined(__aarch64__)
#include <arm_neon.h>
#endif
struct Query {std::string id,s;std::array<uint64_t,256> masks{};};
#if defined(__aarch64__)
struct Group {std::array<uint32x4_t,256> masks;uint32x4_t high;int32x4_t initial;size_t first,count;};
#endif
int main(int argc,char**argv){try{
 if(argc<4||argc>6)throw std::runtime_error("usage: scanner queries.tsv reference.fa max_ed [artifact_prefix] [threads]");
 const int k=std::stoi(argv[3]);const std::string prefix=argc>4?argv[4]:"scan_workers";
 std::ifstream qf(argv[1]);if(!qf)throw std::runtime_error("query input unavailable");
 std::vector<Query> qs;std::string line;
 while(std::getline(qf,line)){auto p=line.find('\t');if(p==std::string::npos)throw std::runtime_error("invalid query TSV");Query q;q.id=line.substr(0,p);q.s=line.substr(p+1);
 if(q.s.empty()||q.s.size()>63)throw std::runtime_error("unsupported query length");
 for(size_t i=0;i<q.s.size();++i)q.masks[(unsigned char)q.s[i]]|=uint64_t(1)<<i;qs.push_back(q);}
 if(qs.empty())return 0;
 unsigned nt=argc>5?std::stoul(argv[5]):std::min(8u,std::max(1u,std::thread::hardware_concurrency()));
 nt=std::min(nt,(unsigned)((qs.size()+3)/4));if(!nt)throw std::runtime_error("invalid threads");
 std::vector<std::thread> threads;std::vector<std::exception_ptr> errors(nt);
 for(unsigned tid=0;tid<nt;++tid)threads.emplace_back([&,tid](){try{
  std::ifstream rf(argv[2]);if(!rf)throw std::runtime_error("reference unavailable");
  std::ofstream out(prefix+".worker"+std::to_string(tid)+".tsv"),log(prefix+".worker"+std::to_string(tid)+".log");
  if(!out||!log)throw std::runtime_error("worker output unavailable");
  size_t ng=(qs.size()+3)/4;size_t lo=(ng*tid/nt)*4,hi=std::min(qs.size(),(ng*(tid+1)/nt)*4);
#if defined(__aarch64__)
  std::vector<Group> groups;bool simd=std::all_of(qs.begin()+lo,qs.begin()+hi,[](const Query&q){return q.s.size()<=31;});
  if(simd)for(size_t b=lo;b<hi;b+=4){Group g;g.first=b;g.count=std::min(size_t(4),hi-b);uint32_t high[4]={0,0,0,0};int32_t init[4]={1000,1000,1000,1000};
   for(size_t z=0;z<g.count;++z){high[z]=uint32_t(1)<<(qs[b+z].s.size()-1);init[z]=qs[b+z].s.size();}
   g.high=vld1q_u32(high);g.initial=vld1q_s32(init);
   for(int c=0;c<256;++c){uint32_t masks[4]={0,0,0,0};for(size_t z=0;z<g.count;++z)masks[z]=(uint32_t)qs[b+z].masks[c];g.masks[c]=vld1q_u32(masks);}groups.push_back(g);}
#endif
  std::string id,seq,l;size_t records=0,total=0,hits=0;
  auto run=[&](){if(id.empty())return;
#if defined(__aarch64__)
   if(simd){for(const auto&g:groups){auto pv=vdupq_n_u32(~uint32_t(0)),mv=vdupq_n_u32(0);auto score=g.initial;
    for(size_t j=0;j<seq.size();++j){auto eq=g.masks[(unsigned char)seq[j]],xv=vorrq_u32(eq,mv);auto xh=vorrq_u32(veorq_u32(vaddq_u32(vandq_u32(eq,pv),pv),pv),eq);
     auto ph=vorrq_u32(mv,vmvnq_u32(vorrq_u32(xh,pv))),mh=vandq_u32(pv,xh);
     auto inc=vandq_u32(vcgtq_u32(vandq_u32(ph,g.high),vdupq_n_u32(0)),vdupq_n_u32(1));
     auto dec=vandq_u32(vcgtq_u32(vandq_u32(mh,g.high),vdupq_n_u32(0)),vdupq_n_u32(1));
     score=vsubq_s32(vaddq_s32(score,vreinterpretq_s32_u32(inc)),vreinterpretq_s32_u32(dec));ph=vshlq_n_u32(ph,1);mh=vshlq_n_u32(mh,1);
     pv=vorrq_u32(mh,vmvnq_u32(vorrq_u32(xv,ph)));mv=vandq_u32(ph,xv);
     if(vminvq_s32(score)<=k){int32_t ss[4];vst1q_s32(ss,score);for(size_t z=0;z<g.count;++z)if(ss[z]<=k){out<<qs[g.first+z].id<<'\t'<<id<<'\t'<<j+1<<'\n';++hits;}}
    }}
   }else
#endif
   {for(size_t qi=lo;qi<hi;++qi){const auto&q=qs[qi];uint64_t pv=~uint64_t(0),mv=0,high=uint64_t(1)<<(q.s.size()-1);int score=q.s.size();
    for(size_t j=0;j<seq.size();++j){uint64_t eq=q.masks[(unsigned char)seq[j]],xv=eq|mv,xh=(((eq&pv)+pv)^pv)|eq,ph=mv|~(xh|pv),mh=pv&xh;
     if(ph&high)++score;if(mh&high)--score;ph<<=1;mh<<=1;pv=mh|~(xv|ph);mv=ph&xv;
     if(score<=k){out<<q.id<<'\t'<<id<<'\t'<<j+1<<'\n';++hits;}
    }}}
   ++records;total+=seq.size();if(records%1000==0)log<<"records="<<records<<" nt="<<total<<" endpoints="<<hits<<std::endl;
  };
  while(std::getline(rf,l)){if(l.empty())continue;if(l[0]=='>'){run();std::istringstream h(l.substr(1));h>>id;seq.clear();}else for(char c:l)if(!std::isspace((unsigned char)c))seq+=std::toupper((unsigned char)c);}
  run();if(!records)throw std::runtime_error("empty reference");log<<"COMPLETE records="<<records<<" nt="<<total<<" endpoints="<<hits<<"\n";
 }catch(...){errors[tid]=std::current_exception();}});
 for(auto&t:threads)t.join();for(auto&e:errors)if(e)std::rethrow_exception(e);
 for(unsigned tid=0;tid<nt;++tid){std::ifstream in(prefix+".worker"+std::to_string(tid)+".tsv");if(in.peek()!=EOF)std::cout<<in.rdbuf();}
 std::cerr<<"COMPLETE threads="<<nt<<" queries="<<qs.size()<<"\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
