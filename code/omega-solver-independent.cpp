// Independent verifier: tau-invariant A (order-3 automorphism, 1 fixed index, q 3-cycles)
// with A A^T = N I + lam J.  Search via B B^* = N I over Z[w].
// usage: vsolve q N lam file [mode]   mode: 0 = solve, 1 = stats only
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <ctime>
using namespace std;
typedef signed char i8;
int q, NN, LAM;
struct Opt { int x,y,z,n; bool sym, canon; };
static int nrm(int x,int y,int z){ return x*x+y*y+z*z-x*y-y*z-z*x; }
static bool lexge(int a,int b,int c,int d,int e,int f){ if(a!=d) return a>d; if(b!=e) return b>e; return c>=f; }
vector<Opt> optsFor(int s){
  vector<Opt> o;
  for(int x=0;x<=s;x++) for(int y=0;x+y<=s;y++){ int z=s-x-y; Opt t; t.x=x;t.y=y;t.z=z;t.n=nrm(x,y,z);
    t.sym=(x==y&&y==z);
    // canonical = lexicographically largest among rotations (x,y,z),(z,x,y),(y,z,x)
    t.canon = lexge(x,y,z,z,x,y) && lexge(x,y,z,y,z,x);
    o.push_back(t);} 
  return o;
}
struct RowC { vector<unsigned> bu, bv; vector<i8> uv; vector<unsigned char> fl; int cnt; int nAll, nNorm; }; // fl bit0: all canonical, bit1: first nonsym canonical
vector<vector<int> > M; // (q+1)x(q+1)
vector<RowC> RC;
void genRow(int R){ // R=1..q
  RowC &rc=RC[R]; rc.uv.clear(); rc.fl.clear(); rc.bu.clear(); rc.bv.clear(); rc.cnt=0; rc.nAll=rc.nNorm=0;
  vector<vector<Opt> > O(q);
  for(int c=0;c<q;c++) O[c]=optsFor(M[R][c+1]);
  // reach[c][n]: columns c..q-1 can sum to exactly n
  vector<vector<char> > reach(q+1, vector<char>(NN+1,0)); reach[q][0]=1;
  for(int c=q-1;c>=0;c--) for(int n=0;n<=NN;n++){ char ok=0; for(size_t i=0;i<O[c].size()&&!ok;i++){int m=O[c][i].n; if(m<=n&&reach[c+1][n-m]) ok=1;} reach[c][n]=ok; }
  vector<int> idx(q,0); int c=0; vector<int> rem(q+1); rem[0]=NN; idx[0]=-1;
  while(c>=0){
    idx[c]++;
    if(idx[c]>=(int)O[c].size()){ c--; continue; }
    int m=O[c][idx[c]].n; if(m>rem[c]||!reach[c+1][rem[c]-m]) continue;
    rem[c+1]=rem[c]-m;
    if(c==q-1){
      bool all=true; int fn=-1;
      for(int k=0;k<q;k++){ const Opt&t=O[k][idx[k]]; if(!t.canon) all=false; if(fn<0&&!t.sym) fn=k; }
      bool nm = (fn>=0) && O[fn][idx[fn]].canon;
      for(int k=0;k<q;k++){ const Opt&t=O[k][idx[k]]; rc.uv.push_back((i8)(t.x-t.z)); }
      for(int k=0;k<q;k++){ const Opt&t=O[k][idx[k]]; rc.uv.push_back((i8)(t.y-t.z)); }
      { unsigned bu=0,bv=0; for(int k=0;k<q;k++){ const Opt&t=O[k][idx[k]]; if((t.x-t.z)&1) bu|=1u<<k; if((t.y-t.z)&1) bv|=1u<<k; } rc.bu.push_back(bu); rc.bv.push_back(bv); }
      rc.fl.push_back((all?1:0)|(nm?2:0)); rc.cnt++; if(all) rc.nAll++; if(nm) rc.nNorm++;
    } else { c++; idx[c]=-1; }
  }
}
static inline bool orth(const i8*a,const i8*b){ // <a,b>=sum a_c conj(b_c) == 0
  int re=0, im=0;
  for(int c=0;c<q;c++){ int u=a[c],v=a[c+q],u2=b[c],v2=b[c+q]; re+=u*u2-u*v2+v*v2; im+=v*u2-u*v2; }
  return re==0&&im==0;
}
#ifndef NOPRE
static inline bool pre(unsigned U,unsigned V,unsigned U2,unsigned V2){ // necessary: re and im of <a,b> even
  return !((__builtin_popcount((U&(U2^V2))^(V&V2)) | __builtin_popcount((V&U2)^(U&V2)))&1); }
#else
static inline bool pre(unsigned,unsigned,unsigned,unsigned){ return true; }
#endif
long long nodes[64]; long long nsol; long long ops;
vector<int> chosen; // chosen[R] = cand index
int firstRow;
void triple(int R,int C,int ci,int &x,int &y,int &z){ int u=RC[R].uv[(size_t)ci*2*q+C], v=RC[R].uv[(size_t)ci*2*q+C+q]; int s=M[R][C+1]; z=(s-u-v)/3; x=u+z; y=v+z; }
bool report(){
  int n=3*q+1; vector<vector<int> > A(n, vector<int>(n,0));
  A[0][0]=M[0][0];
  for(int C=1;C<=q;C++) for(int k=0;k<3;k++){ A[0][1+3*(C-1)+k]=M[0][C]; A[1+3*(C-1)+k][0]=M[C][0]; }
  for(int R=1;R<=q;R++) for(int C=1;C<=q;C++){ int t[3]; triple(R,C-1,chosen[R],t[0],t[1],t[2]);
    if(t[0]<0||t[1]<0||t[2]<0||t[0]+t[1]+t[2]!=M[R][C]){ printf("INTERNAL ERROR triple\n"); exit(3);} 
    for(int j=0;j<3;j++) for(int k=0;k<3;k++) A[1+3*(R-1)+j][1+3*(C-1)+k]=t[((k-j)%3+3)%3]; }
  bool ok=true;
  for(int i=0;i<n&&ok;i++) for(int j=0;j<n&&ok;j++){ int s=0,s2=0; for(int k=0;k<n;k++){ s+=A[i][k]*A[j][k]; s2+=A[k][i]*A[k][j]; }
    int want=LAM+(i==j?NN:0); if(s!=want) ok=false; if(s2!=want) ok=false; }
  printf("SOL first=%d fullcheck=%s T:",firstRow,ok?"OK":"FAIL");
  for(int R=1;R<=q;R++) for(int C=1;C<=q;C++){ int x,y,z; triple(R,C-1,chosen[R],x,y,z); printf(" %d%d%d",x,y,z); }
  printf("\n");
  if(ok){ printf("MATRIX\n"); for(int i=0;i<n;i++){ for(int j=0;j<n;j++) printf("%d ",A[i][j]); printf("\n"); } }
  return ok;
}
long long nfullok;
void rec(int depth, vector<int>&remRows, vector<vector<int> >&lists){
  nodes[depth]++;
  if(remRows.empty()){ nsol++; if(report()) nfullok++; return; }
  int bi=0; for(size_t i=1;i<remRows.size();i++) if(lists[remRows[i]].size()<lists[remRows[bi]].size()) bi=i;
  int R=remRows[bi];
  vector<int> rr; for(size_t i=0;i<remRows.size();i++) if((int)i!=bi) rr.push_back(remRows[i]);
  vector<vector<int> > nl(q+1);
  for(size_t ii=0;ii<lists[R].size();ii++){
    int ci=lists[R][ii]; chosen[R]=ci; const i8*a=&RC[R].uv[(size_t)ci*2*q]; unsigned au=RC[R].bu[ci], av=RC[R].bv[ci];
    bool dead=false;
    for(size_t i=0;i<rr.size()&&!dead;i++){ int R2=rr[i]; nl[R2].clear(); const vector<int>&L=lists[R2];
      ops+=L.size();
      const unsigned*BU=&RC[R2].bu[0],*BV=&RC[R2].bv[0];
      for(size_t j=0;j<L.size();j++) if(pre(BU[L[j]],BV[L[j]],au,av)&&orth(&RC[R2].uv[(size_t)L[j]*2*q],a)) nl[R2].push_back(L[j]);
      if(nl[R2].empty()) dead=true; }
    if(!dead) rec(depth+1, rr, nl);
  }
}
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage\n"); return 1; }
  q=atoi(argv[1]); NN=atoi(argv[2]); LAM=atoi(argv[3]); int mode=argc>5?atoi(argv[5]):0;
  int from=argc>6?atoi(argv[6]):0, to=argc>7?atoi(argv[7]):1<<30;
  FILE*f=fopen(argv[4],"r"); if(!f){ fprintf(stderr,"no file\n"); return 1; }
  char tag[16]; int idx=0; long long totsol=0; int withsol=0, done=0; clock_t t00=clock();
  while(fscanf(f,"%15s",tag)==1){
    M.assign(q+1, vector<int>(q+1,0)); bool bad=false;
    for(int i=0;i<=q;i++) for(int j=0;j<=q;j++) if(fscanf(f,"%d",&M[i][j])!=1) bad=true;
    if(bad){ printf("PARSE ERROR at %d\n",idx); return 2; }
    idx++; if(idx-1<from||idx-1>=to) continue;
    clock_t t0=clock();
    RC.assign(q+1, RowC()); firstRow=-1; long long best=-1;
    for(int R=1;R<=q;R++){ genRow(R); if(firstRow<0||RC[R].nAll<best){ best=RC[R].nAll; firstRow=R; } }
    printf("M#%d cands(all/norm/canonAll):",idx-1); for(int R=1;R<=q;R++) printf(" %d/%d/%d",RC[R].cnt,RC[R].nNorm,RC[R].nAll); printf(" first=%d\n",firstRow);
    if(mode==1){ fflush(stdout); continue; }
    memset(nodes,0,sizeof nodes); nsol=0; ops=0; nfullok=0; chosen.assign(q+1,-1);
    vector<vector<int> > lists(q+1); vector<int> remRows;
    for(int R=1;R<=q;R++){ int need=(R==firstRow)?1:2; if(R!=firstRow) remRows.push_back(R);
      for(int i=0;i<RC[R].cnt;i++) if(RC[R].fl[i]&need) lists[R].push_back(i); }
    // first row
    vector<vector<int> > nl(q+1);
    for(size_t ii=0;ii<lists[firstRow].size();ii++){
      int ci=lists[firstRow][ii]; chosen[firstRow]=ci; const i8*a=&RC[firstRow].uv[(size_t)ci*2*q]; nodes[0]++; unsigned au=RC[firstRow].bu[ci], av=RC[firstRow].bv[ci];
      bool dead=false;
      for(size_t i=0;i<remRows.size()&&!dead;i++){ int R2=remRows[i]; nl[R2].clear(); const vector<int>&L=lists[R2]; ops+=L.size();
      const unsigned*BU=&RC[R2].bu[0],*BV=&RC[R2].bv[0];
      for(size_t j=0;j<L.size();j++) if(pre(BU[L[j]],BV[L[j]],au,av)&&orth(&RC[R2].uv[(size_t)L[j]*2*q],a)) nl[R2].push_back(L[j]);
      if(nl[R2].empty()) dead=true; }
    if(!dead) rec(1, remRows, nl);
    }
    printf("RESULT M#%d solutions=%lld fullcheck_ok=%lld nodes:",idx-1,nsol,nfullok); for(int d=0;d<=q;d++) printf(" %lld",nodes[d]);
    printf(" ops=%lld time=%.1fs\n",ops,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
    done++; totsol+=nsol; if(nsol) withsol++;
  }
  printf("SUMMARY done=%d with_solutions=%d total_solutions=%lld time=%.1fs\n",done,withsol,totsol,(double)(clock()-t00)/CLOCKS_PER_SEC);
  return 0;
}
