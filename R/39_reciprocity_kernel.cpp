// Rcpp implementation for R/39_reciprocity_null_ensembles.R.
// Symmetric proposals; every rejection remains a self-transition.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <numeric>
#include <set>
using namespace Rcpp;
using Pair = std::pair<int,int>;

class ReciprocalChain {
public:
 int n, nd, E; bool constrained;
 std::vector<unsigned char> a, original;
 std::vector<int> domain, pos, expected_in, expected_out, expected_mut, mix;
 std::vector<Pair> asym, mutual;
 std::vector<std::vector<int>> abuckets;
 std::vector<int> bucketpos;
 std::vector<double> attempts, accepted, changed, bucket_attempt, bucket_accept;
 std::vector<double> arc_turnover, dyad_turnover, arc_frequency, dyad_frequency;
 std::mt19937 rng;
 std::vector<List> targeted_audits;
 double iterations=0, draws=0;
 int at(int u,int v) const {return u*n+v;}
 int uniform(int upper){return std::uniform_int_distribution<int>(0,upper-1)(rng);}
 std::vector<int> pick(int total,int k) {
   std::vector<int> z; if(k>total)return z;
   if(k==total){z.resize(total);std::iota(z.begin(),z.end(),0);return z;}
   while((int)z.size()<k){int j=uniform(total);if(std::find(z.begin(),z.end(),j)==z.end())z.push_back(j);}return z;
 }
 ReciprocalChain(IntegerMatrix input,IntegerVector d,bool c,unsigned seed):
  n(input.nrow()),nd(max(d)+1),E(0),constrained(c),a(n*n),original(n*n),domain(d.begin(),d.end()),pos(n*n,-1),
  expected_in(n),expected_out(n),expected_mut(n),mix(nd*nd),abuckets(nd*nd),attempts(9),accepted(9),changed(9),
  bucket_attempt(9*2*nd*nd),bucket_accept(9*2*nd*nd),arc_turnover(n*n),dyad_turnover(n*n),arc_frequency(n*n),dyad_frequency(n*n),rng(seed) {
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)a[at(u,v)]=input(u,v)!=0;
  original=a;
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(a[at(u,v)]){
   if(u==v)stop("Input self-loop"); E++; expected_out[u]++;expected_in[v]++;mix[domain[u]*nd+domain[v]]++;
   if(a[at(v,u)]){expected_mut[u]++;if(u<v)mutual.push_back({u,v});}
   else {pos[at(u,v)]=asym.size();asym.push_back({u,v});}
  }
  bucketpos.resize(asym.size());
  for(int i=0;i<(int)asym.size();i++){auto p=asym[i];int b=domain[p.first]*nd+domain[p.second];bucketpos[i]=abuckets[b].size();abuckets[b].push_back(i);}
 }
 void buckets(const std::vector<Pair>& olda,const std::vector<Pair>& oldm,int type,bool ok){
  auto &t=ok?bucket_accept:bucket_attempt;
  for(auto p:olda)t[(type*2)*nd*nd+domain[p.first]*nd+domain[p.second]]++;
  for(auto p:oldm){int u=domain[p.first],v=domain[p.second];if(u>v)std::swap(u,v);t[(type*2+1)*nd*nd+u*nd+v]++;}
 }
 // Generic atomic update, also used by exhaustive small-graph tests via exported helper.
 bool apply(const std::vector<int>& ai,const std::vector<int>& mi,const std::vector<Pair>& na,const std::vector<Pair>& nm,int type,double log_ratio=0){
  std::vector<Pair> oa,om; for(int i:ai)oa.push_back(asym[i]);for(int i:mi)om.push_back(mutual[i]);
  buckets(oa,om,type,false);
  if(log_ratio<0 && std::log(std::generate_canonical<double,53>(rng))>log_ratio)return false;
  std::vector<int> delta(nd*nd,0);
  auto adjust=[&](Pair p,int sign,bool both){delta[domain[p.first]*nd+domain[p.second]]+=sign;if(both)delta[domain[p.second]*nd+domain[p.first]]+=sign;};
  if(constrained){
   for(auto p:oa)adjust(p,-1,false);for(auto p:om)adjust(p,-1,true);
   for(auto p:na)adjust(p,1,false);for(auto p:nm)adjust(p,1,true);
   for(int z:delta)if(z!=0)return false;
  }
  std::vector<int> oldkeys,newkeys;
  for(auto p:oa)oldkeys.push_back(at(p.first,p.second));
  for(auto p:om){oldkeys.push_back(at(p.first,p.second));oldkeys.push_back(at(p.second,p.first));}
  for(int k:oldkeys)a[k]=0;
  bool valid=true;
  auto put=[&](Pair p,bool both){int u=p.first,v=p.second;if(!valid)return;if(u==v||a[at(u,v)]||a[at(v,u)]){valid=false;return;}a[at(u,v)]=1;newkeys.push_back(at(u,v));if(both){a[at(v,u)]=1;newkeys.push_back(at(v,u));}};
  for(auto p:nm)put(p,true);for(auto p:na)put(p,false);
  if(!valid){for(int k:newkeys)a[k]=0;for(int k:oldkeys)a[k]=1;return false;}
  accepted[type]++;buckets(oa,om,type,true);
  if(type==8 && targeted_audits.size()<12){
   auto mat=[](const std::vector<Pair>& z){IntegerMatrix ans(z.size(),2);for(unsigned i=0;i<z.size();i++){ans(i,0)=z[i].first+1;ans(i,1)=z[i].second+1;}return ans;};
   IntegerVector bc(nd*nd);for(int b=0;b<nd*nd;b++)bc[b]=abuckets[b].size();
   targeted_audits.push_back(List::create(_["old_asym"]=mat(oa),_["new_asym"]=mat(na),_["old_mutual"]=mat(om),_["new_mutual"]=mat(nm),_["asym_bucket_counts_before"]=bc,_["log_q_reverse_over_forward"]=log_ratio));
  }
  bool any=false;
  for(int k:oldkeys)if(std::find(newkeys.begin(),newkeys.end(),k)==newkeys.end()){arc_turnover[k]++;any=true;}
  for(int k:newkeys)if(std::find(oldkeys.begin(),oldkeys.end(),k)==oldkeys.end())arc_turnover[k]++;
  for(auto p:om){bool remains=false;for(auto q:nm)if((p==q)||(p.first==q.second&&p.second==q.first))remains=true;if(!remains)dyad_turnover[at(std::min(p.first,p.second),std::max(p.first,p.second))]++;}
  for(auto p:nm){bool was=false;for(auto q:om)if((p==q)||(p.first==q.second&&p.second==q.first))was=true;if(!was)dyad_turnover[at(std::min(p.first,p.second),std::max(p.first,p.second))]++;}
  if(any)changed[type]++;
  for(int i:ai){auto p=asym[i];int b=domain[p.first]*nd+domain[p.second];int last=abuckets[b].back();abuckets[b][bucketpos[i]]=last;bucketpos[last]=bucketpos[i];abuckets[b].pop_back();pos[at(p.first,p.second)]=-1;}
  for(unsigned k=0;k<ai.size();k++){int i=ai[k];asym[i]=na[k];pos[at(na[k].first,na[k].second)]=i;int b=domain[na[k].first]*nd+domain[na[k].second];bucketpos[i]=abuckets[b].size();abuckets[b].push_back(i);}
  for(unsigned k=0;k<mi.size();k++)mutual[mi[k]]=nm[k];
  return true;
 }
 void step(){
  iterations++;
  // State-independent mixture: 40.99% asym swap, 20% mutual swap, 10% triangle,
  // 10% asym block, 5% mutual block, 8% coupled block, 2% larger coupled block,
  // 4% targeted coupled move (MH-corrected), 0.01% full-support joint rematching.
  int r=uniform(10000),type=r<4099?0:r<6099?1:r<7099?2:r<8099?3:r<8599?4:r<9399?5:r<9599?6:r<9999?8:7;
  attempts[type]++;
  std::vector<int> ai,mi;std::vector<Pair> na,nm;double log_ratio=0;
  if(type==8){
   if(mutual.size()<2)return;mi=pick(mutual.size(),2);auto p=mutual[mi[0]],q=mutual[mi[1]];
   if(std::set<int>({p.first,p.second,q.first,q.second}).size()!=4)return;
   if(uniform(2))std::swap(p.first,p.second);if(uniform(2))std::swap(q.first,q.second);
   int u=p.first,v=p.second,x=q.first,y=q.second;
   nm={{u,y},{x,v}};
   // Compensate the four mutual directed-arc changes using two asymmetric swaps.
   std::vector<int> want={domain[u]*nd+domain[y],domain[x]*nd+domain[v],domain[y]*nd+domain[u],domain[v]*nd+domain[x]};
   std::vector<int> used(nd*nd),counts(nd*nd);for(int b=0;b<nd*nd;b++)counts[b]=abuckets[b].size();
   double log_forward=0,log_reverse=0;
   for(int b:want){int available=counts[b]-used[b];if(available<=0)return;log_forward-=std::log((double)available);int i;do{i=abuckets[b][uniform(counts[b])];}while(std::find(ai.begin(),ai.end(),i)!=ai.end());ai.push_back(i);used[b]++;}
   auto a0=asym[ai[0]],a1=asym[ai[1]],a2=asym[ai[2]],a3=asym[ai[3]];
   if(std::set<int>({a0.first,a0.second,a1.first,a1.second}).size()!=4||std::set<int>({a2.first,a2.second,a3.first,a3.second}).size()!=4)return;
   na={{a0.first,a1.second},{a1.first,a0.second},{a2.first,a3.second},{a3.first,a2.second}};
   for(int b:want)counts[b]--;for(auto p:na)counts[domain[p.first]*nd+domain[p.second]]++;
   std::fill(used.begin(),used.end(),0);
   for(auto p:na){int b=domain[p.first]*nd+domain[p.second];int available=counts[b]-used[b];if(available<=0)stop("Impossible MH reverse proposal");log_reverse-=std::log((double)available);used[b]++;}
   log_ratio=log_reverse-log_forward;
  }else if(type==2){
   if(asym.empty())return;Pair p=asym[uniform(asym.size())];int u=p.first,v=p.second,w=uniform(n);
   if(w==u||w==v||pos[at(v,w)]<0||pos[at(w,u)]<0)return;
   ai={pos[at(u,v)],pos[at(v,w)],pos[at(w,u)]};na={{u,w},{v,u},{w,v}};
  }else{
   int ka=0,km=0;
   if(type==0)ka=2;if(type==1)km=2;if(type==3)ka=3+uniform(6);if(type==4)km=3+uniform(4);
   if(type==5){ka=4;km=2;}if(type==6){ka=6;km=3;}if(type==7){ka=asym.size();km=mutual.size();}
   if(ka>(int)asym.size()||km>(int)mutual.size())return;
   ai=pick(asym.size(),ka);mi=pick(mutual.size(),km);
   if(type==0||type==1){
    auto p=type==0?asym[ai[0]]:mutual[mi[0]];auto q=type==0?asym[ai[1]]:mutual[mi[1]];
    std::set<int> endpoints={p.first,p.second,q.first,q.second};if(endpoints.size()!=4)return;
    if(type==0)na={{p.first,q.second},{q.first,p.second}};
    else{if(uniform(2))std::swap(p.first,p.second);if(uniform(2))std::swap(q.first,q.second);nm={{p.first,q.second},{q.first,p.second}};}
   }else{
    std::vector<int> targets,stubs;
    for(int i:ai)targets.push_back(asym[i].second);
    std::shuffle(targets.begin(),targets.end(),rng);
    for(int k=0;k<ka;k++)na.push_back({asym[ai[k]].first,targets[k]});
    for(int i:mi){stubs.push_back(mutual[i].first);stubs.push_back(mutual[i].second);}
    std::shuffle(stubs.begin(),stubs.end(),rng);
    for(int k=0;k<km;k++)nm.push_back({stubs[2*k],stubs[2*k+1]});
   }
  }
  apply(ai,mi,na,nm,type,log_ratio);
 }
 void validate(){
  std::vector<int> di(n),doo(n),dm(n),mx(nd*nd),seen(n*n);int ec=0;
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(a[at(u,v)]){
   if(u==v)stop("Invariant: self-loop");di[v]++;doo[u]++;ec++;mx[domain[u]*nd+domain[v]]++;if(a[at(v,u)])dm[u]++;
  }
  if(di!=expected_in||doo!=expected_out||dm!=expected_mut||ec!=E)stop("Invariant: ID-aligned degrees or edge count");
  if(constrained&&mx!=mix)stop("Invariant: global directed domain matrix");
  for(int i=0;i<(int)asym.size();i++){auto p=asym[i];if(!a[at(p.first,p.second)]||a[at(p.second,p.first)]||pos[at(p.first,p.second)]!=i||seen[at(p.first,p.second)]++)stop("Asym pool invariant");int b=domain[p.first]*nd+domain[p.second];if(abuckets[b][bucketpos[i]]!=i)stop("Bucket-index invariant");}
  for(auto p:mutual){if(!a[at(p.first,p.second)]||!a[at(p.second,p.first)]||seen[at(p.first,p.second)]++||seen[at(p.second,p.first)]++)stop("Mutual pool invariant");}
 }
 List snapshot(bool record){
  validate();IntegerMatrix edges(E,2);int k=0;
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(a[at(u,v)]){edges(k,0)=u+1;edges(k++,1)=v+1;if(record)arc_frequency[at(u,v)]++;}
  if(record){draws++;for(auto p:mutual)dyad_frequency[at(std::min(p.first,p.second),std::max(p.first,p.second))]++;}
  IntegerVector joint(nd*nd*nd);std::vector<std::vector<int>> ins(n),outs(n);
  for(auto p:asym){outs[p.first].push_back(p.second);ins[p.second].push_back(p.first);}
  for(int j=0;j<n;j++)for(int i:ins[j])for(int k:outs[j])if(i!=k&&!a[at(i,k)]&&!a[at(k,i)])joint[(domain[i]*nd+domain[j])*nd+domain[k]]++;
  int overlap=0,moverlap=0;for(int i=0;i<n*n;i++)if(a[i]&&original[i])overlap++;
  for(auto p:mutual)if(original[at(p.first,p.second)]&&original[at(p.second,p.first)])moverlap++;
  return List::create(_["edges"]=edges,_["joint"]=joint,_["iteration"]=iterations,_["edge_overlap"]=overlap,_["mutual_overlap"]=moverlap);
 }
};
// [[Rcpp::export]]
SEXP recip_new(IntegerMatrix A,IntegerVector domain,bool constrained,double seed){return XPtr<ReciprocalChain>(new ReciprocalChain(A,domain,constrained,(unsigned)seed),true);}
// [[Rcpp::export]]
List recip_advance(SEXP handle,int attempts,bool record=true){XPtr<ReciprocalChain> p(handle);for(int i=0;i<attempts;i++){p->step();if(i%100000==0)checkUserInterrupt();}return p->snapshot(record);}
// [[Rcpp::export]]
List recip_diagnostics(SEXP handle){XPtr<ReciprocalChain> p(handle);return List::create(_["attempts"]=p->attempts,_["accepted"]=p->accepted,_["changed"]=p->changed,_["bucket_attempt"]=p->bucket_attempt,_["bucket_accept"]=p->bucket_accept,_["arc_turnover"]=p->arc_turnover,_["dyad_turnover"]=p->dyad_turnover,_["arc_frequency"]=p->arc_frequency,_["dyad_frequency"]=p->dyad_frequency,_["draws"]=p->draws,_["targeted_audits"]=p->targeted_audits);}
// [[Rcpp::export]]
IntegerVector recip_joint(IntegerMatrix A,IntegerVector domain){ReciprocalChain p(A,domain,false,1);return as<IntegerVector>(p.snapshot(false)["joint"]);}
// [[Rcpp::export]]
IntegerMatrix recip_try_swap(IntegerMatrix A,IntegerVector domain,bool constrained,int layer,IntegerVector indices,IntegerMatrix proposed){
 ReciprocalChain p(A,domain,constrained,1);std::vector<int> ix;std::vector<Pair> np;for(int i:indices)ix.push_back(i-1);for(int r=0;r<proposed.nrow();r++)np.push_back({proposed(r,0)-1,proposed(r,1)-1});
 if(layer==0)p.apply(ix,{},np,{},0);else p.apply({},ix,{},np,1);p.validate();IntegerMatrix out(p.n,p.n);for(int u=0;u<p.n;u++)for(int v=0;v<p.n;v++)out(u,v)=p.a[p.at(u,v)];return out;
}
