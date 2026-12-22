// Independent exhaustive search (indep2). Orbit matrix (phase 1) + lift (phase 2).
// usage: srch V r n lam c [-nosb] [-clos] [-split row M P] [-tl sec] [-print k]
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
int V,R,NN,LAM,C,Q,N,MAXE;
int SB=1, CLOS=0, SPLITROW=-1, SPLITM=1, SPLITP=0, PRINTK=3; double TL=1e18;
int O[32][32];
int rs[32], rq[32], ip[32][32], cs[32], cq[32];
int sm3[32][34];      // suffix max (for the current row type, set when needed)
int rowcap[34];
bool eqv[34][34]; // eqv[i][j]: cols j-1,j same type and equal on rows 0..i-1
vector<int> vals[32][32];
ll nodes1=0,nodes2=0,norb=0,nsol=0,splitctr=0;
bool aborted=false;
ll reach[40]; int DUMPROW=-1; FILE*dumpf=0; int NOIP=0,NOCOL=0,NOLF=0;
chrono::steady_clock::time_point T0;
vector<string> sols;

static inline bool inv(int i){return i<C;}
static inline int swt(int i,int j){return (inv(i)&&j>=C)?3:1;}
static inline int coef(int a,int b,int j){bool A=inv(a),B=inv(b); if(A&&B) return j<C?1:3; if(!A&&!B) return j<C?3:1; return 1;}
static inline int rowtgt(int i){return inv(i)?NN+LAM:NN+3*LAM;}
static inline int iptgt(int a,int b){return (!inv(a)&&!inv(b))?3*LAM:LAM;}
static inline int cw(int i,int j){return (j<C&&!inv(i))?3:1;}
static inline int csqw(int i,int j){ if(j<C) return inv(i)?1:3; return inv(i)?3:1;}
static inline int coltgt(int j){return j<C?NN+LAM:NN+3*LAM;}
double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-T0).count();}

// ---------- phase 2: lift ----------
int a[12][12][3];
vector<array<int,3>> trip[64];
int liftT, lrq, ipsh[12][3], cq2[12], sufUB[12][13], sufmn[13], sufmx[13];
int minsq[64], maxsq[64]; unsigned long long sqmask[64][4];

bool lexmaxrot(const array<int,3>&t){
  for(int r=1;r<3;r++){ array<int,3> u={t[r%3],t[(r+1)%3],t[(r+2)%3]}; if(u>t) return false; }
  return true;
}
void buildA(vector<int>&A){
  A.assign(V*V,0);
  for(int i=0;i<V;i++)for(int j=0;j<V;j++){
    int v;
    if(i<C&&j<C) v=O[i][j];
    else if(i<C) v=O[i][C+(j-C)/3];
    else if(j<C) v=O[C+(i-C)/3][j];
    else { int t=(i-C)/3,m=(i-C)%3,s=(j-C)/3,k=(j-C)%3; v=a[t][s][(k-m+3)%3]; }
    A[i*V+j]=v;
  }
}
bool verifyA(const vector<int>&A){
  for(int i=0;i<V;i++){int s=0,t=0; for(int j=0;j<V;j++){s+=A[i*V+j];t+=A[j*V+i];} if(s!=R||t!=R) return false;}
  for(int i=0;i<V;i++)for(int k=i;k<V;k++){int s=0,t=0; for(int j=0;j<V;j++){s+=A[i*V+j]*A[k*V+j]; t+=A[j*V+i]*A[j*V+k];}
    int tg=LAM+(i==k?NN:0); if(s!=tg||t!=tg) return false;}
  auto tau=[&](int i){ if(i<C) return i; int t=(i-C)/3,m=(i-C)%3; return C+3*t+(m+1)%3; };
  for(int i=0;i<V;i++)for(int j=0;j<V;j++) if(A[tau(i)*V+tau(j)]!=A[i*V+j]) return false;
  for(int i=0;i<C;i++)for(int j=0;j<C;j++){ int v=A[i*V+j]%3; if(v!=(i==j?1:0)) return false; }
  return true;
}
void printA(const vector<int>&A,FILE*f){ for(int i=0;i<V;i++){for(int j=0;j<V;j++) fprintf(f,"%d",A[i*V+j]); fprintf(f,"\n");} fprintf(f,"\n"); fflush(f);}

void lift(int t,int s);
void liftRowStart(int t){
  if(t==Q){
    vector<int>A; buildA(A);
    if(!verifyA(A)){ fprintf(stderr,"BUG: lifted matrix fails verification\n"); exit(3); }
    nsol++;
    if(nsol<=PRINTK){ printf("SOLUTION %lld\n",nsol); printA(A,stdout); }
    if(CLOS){ string s(A.begin(),A.end()); for(auto&ch:s) ch+='0'; sols.push_back(s);}
    return;
  }
  int zz=0; for(int j=0;j<C;j++) zz+=O[C+t][j]*O[C+t][j];
  liftT=NN+LAM-zz; lrq=0;
  for(int p=0;p<t;p++){ int b=0; for(int j=0;j<C;j++) b+=O[C+t][j]*O[C+p][j]; for(int m=0;m<3;m++) ipsh[p][m]=b;
    sufUB[p][Q]=0; for(int u=Q-1;u>=0;u--){int mx=max(a[p][u][0],max(a[p][u][1],a[p][u][2])); sufUB[p][u]=sufUB[p][u+1]+O[C+t][C+u]*mx;} }
  sufmn[Q]=sufmx[Q]=0; for(int u=Q-1;u>=0;u--){int w=O[C+t][C+u]; sufmn[u]=sufmn[u+1]+minsq[w]; sufmx[u]=sufmx[u+1]+maxsq[w];}
  lift(t,0);
}
void lift(int t,int s){
  if(aborted) return;
  if(s==Q){
    if(lrq!=liftT) return;
    for(int p=0;p<t;p++)for(int m=0;m<3;m++) if(ipsh[p][m]!=LAM) return;
    int self=0; for(int j=0;j<C;j++) self+=O[C+t][j]*O[C+t][j];
    for(int u=0;u<Q;u++) for(int k=0;k<3;k++) self+=a[t][u][k]*a[t][u][(k+2)%3];
    if(self!=LAM) return;
    int save=liftT, sv2=lrq; int sip[12][3]; memcpy(sip,ipsh,sizeof sip); int ssu[12][13]; memcpy(ssu,sufUB,sizeof ssu);
    int smn[13],smx[13]; memcpy(smn,sufmn,sizeof smn); memcpy(smx,sufmx,sizeof smx);
    liftRowStart(t+1);
    liftT=save; lrq=sv2; memcpy(ipsh,sip,sizeof sip); memcpy(sufUB,ssu,sizeof ssu); memcpy(sufmn,smn,sizeof smn); memcpy(sufmx,smx,sizeof smx);
    return;
  }
  int w=O[C+t][C+s];
  for(auto &tr:trip[w]){
    nodes2++;
    if(SB && t==0 && s>=1 && !lexmaxrot(tr)) continue;
    int sq=tr[0]*tr[0]+tr[1]*tr[1]+tr[2]*tr[2];
    int nrq=lrq+sq; int rem=liftT-nrq; if(rem<sufmn[s+1]||rem>sufmx[s+1]) continue;
    if(cq2[s]+sq>NN+LAM) continue;
    bool ok=true; int add[12][3];
    for(int p=0;p<t&&ok;p++) for(int m=0;m<3;m++){
      int d=0; for(int k=0;k<3;k++) d+=tr[k]*a[p][s][(k-m+3)%3];
      add[p][m]=d; int v=ipsh[p][m]+d; if(v>LAM || v+sufUB[p][s+1]<LAM){ok=false;break;}
    }
    if(!ok) continue;
    for(int p=0;p<t;p++)for(int m=0;m<3;m++) ipsh[p][m]+=add[p][m];
    a[t][s][0]=tr[0];a[t][s][1]=tr[1];a[t][s][2]=tr[2]; lrq=nrq; cq2[s]+=sq;
    lift(t,s+1);
    cq2[s]-=sq; lrq-=sq;
    for(int p=0;p<t;p++)for(int m=0;m<3;m++) ipsh[p][m]-=add[p][m];
  }
}
void doLift(){
  for(int u=0;u<Q;u++){ cq2[u]=0; for(int i=0;i<C;i++) cq2[u]+=O[i][C+u]*O[i][C+u]; }
  liftRowStart(0);
}

// ---------- phase 1: orbit matrices ----------
vector<int> key(int i){
  vector<int> s,o; for(int j=0;j<N;j++){ if(j==i) continue; if(inv(j)==inv(i)) s.push_back(O[i][j]); else o.push_back(O[i][j]); }
  sort(s.rbegin(),s.rend()); sort(o.rbegin(),o.rend());
  vector<int> k; k.push_back(O[i][i]); k.insert(k.end(),s.begin(),s.end()); k.insert(k.end(),o.begin(),o.end()); return k;
}
bool rowEnd(int i){
  if(rs[i]!=R||rq[i]!=rowtgt(i)) return false;
  for(int p=0;p<i;p++) if(ip[i][p]!=iptgt(i,p)) return false;
  if(!inv(i) && !NOLF){ // lift feasibility of row i: sum of a^2 over cycle cells must be achievable
    int zz=0; for(int j=0;j<C;j++) zz+=O[i][j]*O[i][j];
    int T=NN+LAM-zz; if(T<0) return false;
    bitset<512> b; b[0]=1;
    for(int u=0;u<Q;u++){ int w=O[i][C+u]; bitset<512> nb; for(int x=0;x<256;x++) if((sqmask[w][x>>6]>>(x&63))&1ULL) nb|=(b<<x); b=nb; }
    if(T>=512||!b[T]) return false;
  }
  return true;
}
void dfs(int i,int j);
void startRow(int i){
  if(i==N){ norb++; if(norb<=PRINTK){ printf("ORBIT MATRIX %lld\n",norb); for(int x=0;x<N;x++){for(int y=0;y<N;y++) printf("%2d ",O[x][y]); printf("\n");} printf("\n"); fflush(stdout);} doLift(); return; }
  rs[i]=rq[i]=0; for(int p=0;p<i;p++) ip[i][p]=0;
  for(int j=1;j<N;j++) eqv[i][j]= (i==0)? (inv(j-1)==inv(j)) : (eqv[i-1][j] && O[i-1][j-1]==O[i-1][j]);
  // suffix max of 3*coef*O[p][col]/sw for current row type
  for(int p=0;p<i;p++){ sm3[p][N]=0; for(int col=N-1;col>=0;col--){ int v=3*coef(i,p,col)*O[p][col]/swt(i,col); sm3[p][col]=max(sm3[p][col+1],v);} }
  dfs(i,0);
}
void dfs(int i,int j){
  if(aborted) return;
  if(j==N){
    if(!rowEnd(i)) return;
    reach[i]++;
    if(i==DUMPROW){ for(int x=0;x<=i;x++){for(int y=0;y<N;y++) fprintf(dumpf,"%d ",O[x][y]); fprintf(dumpf,"\n");} fprintf(dumpf,"\n"); }
    if(i==SPLITROW){ ll k=splitctr++; if(k%SPLITM!=SPLITP) return; }
    // save sm3 (overwritten by deeper rows)
    static int stk[34][32][34]; memcpy(stk[i],sm3,sizeof(int)*32*34);
    startRow(i+1);
    memcpy(sm3,stk[i],sizeof(int)*32*34);
    return;
  }
  int tg=rowtgt(i), w=swt(i,j), sq=coef(i,i,j), cwt=cw(i,j), cqw=csqw(i,j), ct=coltgt(j);
  int capRest=rowcap[i+1];
  int lexcap = (SB && j>=i+2 && eqv[i][j]) ? O[i][j-1] : 1<<29;
  for(int v:vals[i][j]){
    if(v>lexcap) break;
    nodes1++;
    if((nodes1&((1LL<<30)-1))==0){ fprintf(stderr,"[%.0fs] nodes1=%lld orb=%lld sol=%lld\n",elapsed(),nodes1,norb,nsol); if(elapsed()>TL){aborted=true;return;} }
    int nrs=rs[i]+w*v; if(nrs>R) break; // vals ascending
    int nrq=rq[i]+sq*v*v; if(nrq>tg) break;
    int remS=R-nrs, remQ=tg-nrq;
    int maxmul = inv(i)?MAXE:3*MAXE;
    if(j==N-1){ if(remS||remQ) continue; }
    else { if(remQ<remS || remQ>maxmul*remS || ((remQ-remS)&1)) continue; }
    int ncs=cs[j]+cwt*v, ncq=cq[j]+cqw*v*v;
    if(!NOCOL){ if(ncs>R||ncq>ct) continue;
    { int S=R-ncs, Qr=ct-ncq; if(i==N-1){ if(S||Qr) continue; } else { if(S>capRest||Qr<S||((Qr-S)&1)) continue; } } }
    bool ok=true;
    for(int p=0;p<i;p++){
      int nv=ip[i][p]+coef(i,p,j)*v*O[p][j]; int t2=iptgt(i,p);
      if(nv>t2 || (!NOIP && 3*(t2-nv)>remS*sm3[p][j+1])){ok=false;break;}
    }
    if(!ok) continue;
    O[i][j]=v; rs[i]=nrs; rq[i]=nrq; cs[j]=ncs; cq[j]=ncq;
    for(int p=0;p<i;p++) ip[i][p]+=coef(i,p,j)*v*O[p][j];
    dfs(i,j+1);
    for(int p=0;p<i;p++) ip[i][p]-=coef(i,p,j)*v*O[p][j];
    rs[i]-=w*v; rq[i]-=sq*v*v; cs[j]-=cwt*v; cq[j]-=cqw*v*v;
  }
  O[i][j]=0;
}

// ---------- closure check ----------
void closure(){
  set<string> S;
  vector<int> pc(C),pq(Q); iota(pc.begin(),pc.end(),0);
  ll gsz=0;
  do{ iota(pq.begin(),pq.end(),0);
    do{ int nsig=1; for(int t=0;t<Q;t++) nsig*=3;
      for(int sg=0;sg<nsig;sg++){
        vector<int> pi(V); int x=sg; vector<int> sig(Q); for(int t=0;t<Q;t++){sig[t]=x%3;x/=3;}
        for(int i=0;i<C;i++) pi[i]=pc[i];
        for(int t=0;t<Q;t++)for(int m=0;m<3;m++) pi[C+3*t+m]=C+3*pq[t]+(m+sig[t])%3;
        gsz++;
        for(auto&s:sols){ string u(V*V,'0'); for(int i=0;i<V;i++)for(int j=0;j<V;j++) u[pi[i]*V+pi[j]]=s[i*V+j]; S.insert(u);} }
    }while(next_permutation(pq.begin(),pq.end()));
  }while(next_permutation(pc.begin(),pc.end()));
  // every image must be a valid solution
  for(auto&u:S){ vector<int>A(V*V); for(int k=0;k<V*V;k++)A[k]=u[k]-'0'; if(!verifyA(A)){fprintf(stderr,"BUG closure image invalid\n");exit(4);} }
  printf("CLOSURE: group size %lld, found %zu, union of orbits = %zu\n",gsz,sols.size(),S.size());
}

int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  V=atoi(argv[1]);R=atoi(argv[2]);NN=atoi(argv[3]);LAM=atoi(argv[4]);C=atoi(argv[5]);
  for(int k=6;k<argc;k++){ string s=argv[k];
    if(s=="-nosb")SB=0; else if(s=="-clos")CLOS=1; else if(s=="-noip")NOIP=1; else if(s=="-nocol")NOCOL=1; else if(s=="-nolf")NOLF=1; else if(s=="-dump"){DUMPROW=atoi(argv[++k]); dumpf=fopen(argv[++k],"w");}
    else if(s=="-split"){SPLITROW=atoi(argv[k+1]);SPLITM=atoi(argv[k+2]);SPLITP=atoi(argv[k+3]);k+=3;}
    else if(s=="-tl"){TL=atof(argv[++k]);} else if(s=="-print"){PRINTK=atoi(argv[++k]);} }
  if((V-C)%3){fprintf(stderr,"bad c\n");return 1;}
  if(R*R!=NN+LAM*V){fprintf(stderr,"bad params\n");return 1;}
  Q=(V-C)/3; N=C+Q;
  MAXE=0; while((MAXE+1)*MAXE<=NN+LAM-R) MAXE++;
  for(int w=0;w<=3*MAXE;w++){ minsq[w]=1<<29; maxsq[w]=-1; memset(sqmask[w],0,sizeof sqmask[w]);
    for(int x=0;x<=MAXE;x++)for(int y=0;y<=MAXE;y++){int z=w-x-y; if(z<0||z>MAXE) continue; trip[w].push_back({x,y,z}); int s=x*x+y*y+z*z; minsq[w]=min(minsq[w],s); maxsq[w]=max(maxsq[w],s); sqmask[w][s>>6]|=1ULL<<(s&63);} }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int hi=(!inv(i)&&j>=C)?3*MAXE:MAXE;
    for(int v=0;v<=hi;v++){ if(inv(i)&&j<C){ if(v%3!=(i==j?1:0)) continue; } vals[i][j].push_back(v);} }
  rowcap[N]=0; for(int i=N-1;i>=0;i--) rowcap[i]=rowcap[i+1]+(inv(i)?MAXE:3*MAXE);
  printf("V=%d r=%d n=%d lam=%d c=%d q=%d maxe=%d sb=%d split=%d/%d/%d\n",V,R,NN,LAM,C,Q,MAXE,SB,SPLITROW,SPLITM,SPLITP); fflush(stdout);
  T0=chrono::steady_clock::now();
  memset(O,0,sizeof O);
  startRow(0);
  printf("RESULT %s orbitmatrices=%lld solutions=%lld nodes1=%lld nodes2=%lld time=%.2fs\n",aborted?"ABORTED":"COMPLETE",norb,nsol,nodes1,nodes2,elapsed());
  printf("ROWS COMPLETED:"); for(int i=0;i<N;i++) printf(" %lld",reach[i]); printf("\n");
  if(dumpf) fclose(dumpf);
  if(CLOS) closure();
  return 0;
}
