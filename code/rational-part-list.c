/* rational-part-list.c (method B, 2026-12-22): stage A of a two-stage exhaustive search; stage B (the omega part)
   is not run here: every rational part M found is printed as a line "M ..." (row-major), to be solved by omega-solver.
   (The stage-B functions below are kept from the two-stage program but are not called.)
   Problem: V x V nonneg int A, tau-symmetric (indices 0..c-1 fixed; cycles c+3t+{0,1,2}, tau: +1 in cycle),
   invariant block A[i][i] = DR (mod 3), A[i][j] = 0 (mod 3) (i != j < c), row/col sums RS, A A^T = A^T A = N I + L J.
   Decomposition (tau-isotypic):
     rational part M: inv rows (inv[i][0..c-1], e[i][0..q-1]); cycle rows (a[R][0..c-1], s[R][0..q-1]) where s = triple sum
     omega part B[R][C] = x + y w + z w^2 for triple (x,y,z) = (A[cR][cC+0], A[cR][cC+1], A[cR][cC+2]) (cR = row (R,0));
     conditions:  inv rows:  sum inv + 3 sum e = RS,  sum inv^2 + 3 sum e^2 = N+L, pair: sum inv inv' + 3 sum e e' = L
                  cyc rows:  sum a + sum s = RS,  3 sum a^2 + sum s^2 = N+3L, pair: 3 sum a a' + sum s s' = 3L
                  inv-cyc:   sum inv a + sum e s = L
                  same for columns (dual), and  B B^* = N I  (q x q, Eisenstein).
   Stage A enumerates M with lex-leader rules for perms (S_c simultaneous on inv indices, S_q rows, S_q cols):
     R1 inv row i, inv cols j-1,j > i equal on rows < i => inv[i][j-1] >= inv[i][j]
     R2 col cycles C-1,C equal on placed rows => value(C-1) >= value(C)
     R4 cycle rows (a,s) lex non-increasing
   Stage B for each M: rows of triples, lex-leader rules for rotations (Z3^q rows x Z3^q cols):
     R5 row triple-sequence >= its two row rotations;  R3 column C all-constant in earlier rows => triple >= rotations
   Every solution is rebuilt as the full A and verified directly (A A^T, A^T A, sums, tau, residues).
   Usage: rational-part-list V RS N L c DR VMX sb splitdepth M m outfile   (splitdepth -1, M 1, m 0: no splitting)
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MX 32
int V,RS,N,L,c,q,DR,VMX,SB,SPD,NM,MM,CNT=0,LISTMODE=1; int DG,QR;
int nrow; /* c+q */
int M[MX][MX]; /* rational matrix: rows 0..c-1 inv, c..c+q-1 cycles; cols 0..c-1 inv, c..c+q-1 cycles */
long long nodesA[MX], nM=0, nB=0, nsol=0, prefixid=0, hb=0; FILE *fo;
int isinv(int r){return r<c;}
/* column stats */
int csum[MX], csq[MX], cpair[MX][MX];
static int wsum(int r,int col){ (void)col; return isinv(r)? 1 : 1; }
/* contributions: entry v at (r,col):
   col inv j: row inv -> sum v, sq v^2 ; row cyc -> sum 3v, sq 3v^2
   col cyc C: row inv -> sum v, sq 3v^2 ; row cyc -> sum v, sq v^2
   pair (col1,col2) contribution from row r: inv row: inv-inv: v1v2, inv-cyc: v1v2, cyc-cyc: 3v1v2
                                            cyc row: inv-inv: 3v1v2, inv-cyc: v1v2, cyc-cyc: v1v2
   targets: inv col sum RS sq N+L; cyc col sum RS sq N+3L; pairs inv-inv L, inv-cyc L, cyc-cyc 3L */
static int cs_w(int r,int col){ if(col<c) return isinv(r)?1:3; return 1; }
static int cq_w(int r,int col){ if(col<c) return isinv(r)?1:3; return isinv(r)?3:1; }
static int cp_w(int r,int a,int b){ int ia=a<c, ib=b<c; if(isinv(r)){ if(!ia&&!ib) return 3; return 1;} else { if(ia&&ib) return 3; return 1; } }
static int ctgt_sq(int col){ return col<c? DG: QR; }
static int cp_tgt(int a,int b){ return (a>=c&&b>=c)? 3*L: L; }
/* row targets */
static int rq_w(int r,int col){ if(isinv(r)) return col<c?1:3; return col<c?3:1; }
static int rs_w(int r,int col){ if(isinv(r)) return col<c?1:3; return 1; }
static int rtgt_sq(int r){ return isinv(r)? DG: QR; }
/* pair of rows r1<r2 product weight at column col and target */
static int rp_w(int r1,int r2,int col){ int i1=isinv(r1), i2=isinv(r2);
  if(i1&&i2) return col<c?1:3; if(!i1&&!i2) return col<c?3:1; return 1; }
static int rp_tgt(int r1,int r2){ return (!isinv(r1)&&!isinv(r2))? 3*L: L; }
static long long minsq(int S,int K){ if(S<=0) return 0; if(K<=0) return 1LL<<40; long long t=S/K, r=S%K; return (K-r)*t*t + r*(t+1)*(t+1); }
static int rowsplaced=0;
static int colfeas(void){
  int Ki=c-rowsplaced; if(Ki<0) Ki=0; int Kc= q - (rowsplaced>c? rowsplaced-c:0);
  for(int col=0;col<nrow;col++){
    int S=RS-csum[col], Q=ctgt_sq(col)-csq[col]; if(S<0||Q<0) return 0;
    if(Ki+Kc==0){ if(S||Q) return 0; continue; }
    if(Q<S) return 0;
    if(Ki==0){ /* only cycle rows left */
      if(col<c){ if(S%3||Q%3) return 0; int s=S/3,qq=Q/3; if(qq<minsq(s,Kc)||qq>(long long)s*s) return 0; if((qq-s)&1) return 0; }
      else { if(Q<minsq(S,Kc)||Q>(long long)S*S) return 0; if((Q-S)&1) return 0; }
    }
  }
  for(int a=0;a<nrow;a++) for(int b=a+1;b<nrow;b++){ int t=cp_tgt(a,b); if(cpair[a][b]>t) return 0; if(Ki+Kc==0 && cpair[a][b]!=t) return 0;
    long long D=t-cpair[a][b], Qa=ctgt_sq(a)-csq[a], Qb=ctgt_sq(b)-csq[b]; int mixed=((a<c)!=(b<c)); if(mixed){ if(3*D*D>Qa*Qb) return 0; } else { if(D*D>Qa*Qb) return 0; } }
  return 1; }
static void addrowstats(int r,int sgn){
  for(int col=0;col<nrow;col++){ int v=M[r][col]; csum[col]+=sgn*cs_w(r,col)*v; csq[col]+=sgn*cq_w(r,col)*v*v; }
  for(int a=0;a<nrow;a++) if(M[r][a]) for(int b=a+1;b<nrow;b++) cpair[a][b]+=sgn*cp_w(r,a,b)*M[r][a]*M[r][b]; }
/* ---------- stage B ---------- */
int T[MX][MX][3]; /* chosen triples */
int Bu[MX][MX], Bv[MX][MX]; /* omega part u + v w */
int colnorm[MX];
static int nrm(int u,int v){ return u*u-u*v+v*v; }
static int lex3(int *x,int *y){ for(int t=0;t<3;t++) if(x[t]!=y[t]) return x[t]>y[t]?1:-1; return 0; }
static int verify_full(void){
  static int A[MX*3][MX*3]; int tau[MX*3];
  for(int i=0;i<c;i++) tau[i]=i; for(int t=0;t<V-c;t++) tau[c+t]=c+3*(t/3)+(t%3+1)%3;
  memset(A,0,sizeof(A));
  for(int i=0;i<c;i++){ for(int j=0;j<c;j++) A[i][j]=M[i][j]; for(int C=0;C<q;C++) for(int m=0;m<3;m++) A[i][c+3*C+m]=M[i][c+C]; }
  for(int R=0;R<q;R++){ int r=c+3*R; for(int j=0;j<c;j++) A[r][j]=M[c+R][j]; for(int C=0;C<q;C++) for(int m=0;m<3;m++) A[r][c+3*C+m]=T[R][C][m];
    for(int k=1;k<3;k++){ int rr=r+k, pr=r+k-1; for(int j=0;j<V;j++) A[rr][tau[j]]=A[pr][j]; } }
  for(int i=0;i<V;i++) for(int j=0;j<V;j++) if(A[tau[i]][tau[j]]!=A[i][j]) return 0;
  for(int i=0;i<c;i++) for(int j=0;j<c;j++){ int r=((A[i][j]-(i==j?DR:0))%3+3)%3; if(r) return 0; }
  for(int i=0;i<V;i++){ int s=0,t=0; for(int j=0;j<V;j++){s+=A[i][j]; t+=A[j][i];} if(s!=RS||t!=RS) return 0; }
  for(int i=0;i<V;i++) for(int k=0;k<V;k++){ int s=0,t=0; for(int j=0;j<V;j++){ s+=A[i][j]*A[k][j]; t+=A[j][i]*A[j][k]; }
    int tg=(i==k)?N+L:L; if(s!=tg||t!=tg) return 0; }
  fprintf(fo,"SOL\n"); for(int i=0;i<V;i++){ for(int j=0;j<V;j++) fprintf(fo,"%d ",A[i][j]); fprintf(fo,"\n"); } fflush(fo);
  return 1; }
/* options per (R,C): triples with sum s, entries <= VMX */
int nopt[MX][MX]; int opt[MX][MX][64][3];
static void stageB_row(int R,int C,int norm);
static void stageB(int R){
  if(R==q){ for(int C=0;C<q;C++) if(colnorm[C]!=N) return; nB++; if(verify_full()) nsol++; else { fprintf(fo,"VERIFY-FAIL\n"); fflush(fo);} return; }
  stageB_row(R,0,0); }
static void stageB_row(int R,int C,int norm){
  if(norm>N) return;
  if(C==q){ if(norm!=N) return;
    if(SB){ /* R5: row >= rotations */
      for(int s=1;s<3;s++){ int cmp=0; for(int C2=0;C2<q&&!cmp;C2++){ int y[3]; for(int t=0;t<3;t++) y[t]=T[R][C2][((t-s)%3+3)%3]; cmp=lex3(y,T[R][C2]); } if(cmp>0) return; } }
    for(int R2=0;R2<R;R2++){ long long re=0,im=0; for(int C2=0;C2<q;C2++){ int u=Bu[R][C2],v=Bv[R][C2],u2=Bu[R2][C2],v2=Bv[R2][C2]; re+=u*u2+v*v2-u*v2; im+=v*u2-u*v2; } if(re||im) return; }
    stageB(R+1); return; }
  /* partial orthogonality pruning (Cauchy-Schwarz) */
  for(int R2=0;R2<R;R2++){ long long re=0,im=0; int n2=0; for(int C2=0;C2<C;C2++){ int u=Bu[R][C2],v=Bv[R][C2],u2=Bu[R2][C2],v2=Bv[R2][C2]; re+=u*u2+v*v2-u*v2; im+=v*u2-u*v2; n2+=nrm(u2,v2);}
    long long ab=re*re-re*im+im*im; if(ab > (long long)(N-norm)*(N-n2)) return; }
  int allconst=1; if(SB){ for(int R2=0;R2<R;R2++) if(Bu[R2][C]||Bv[R2][C]) {allconst=0;break;} }
  for(int o=0;o<nopt[R][C];o++){ int *x=opt[R][C][o]; int u=x[0]-x[2], v=x[1]-x[2]; int nn=nrm(u,v);
    if(norm+nn>N || colnorm[C]+nn>N) continue;
    if(SB && allconst){ int y1[3]={x[2],x[0],x[1]}, y2[3]={x[1],x[2],x[0]}; if(lex3(y1,x)>0||lex3(y2,x)>0) continue; }
    memcpy(T[R][C],x,sizeof(int)*3); Bu[R][C]=u; Bv[R][C]=v; colnorm[C]+=nn;
    stageB_row(R,C+1,norm+nn);
    colnorm[C]-=nn; Bu[R][C]=Bv[R][C]=0; }
}
static void runB(void){
  nM++; fprintf(fo,"M");
  for(int i=0;i<nrow;i++) for(int j=0;j<nrow;j++) fprintf(fo," %d",M[i][j]);
  fprintf(fo,"\n"); fflush(fo); }
/* ---------- stage A ---------- */
int rp[MX][MX];
unsigned long long normset[64]; /* bit n set if some triple with sum s, entries<=VMX, has norm n (n<=62) */
static void mknorms(void){ for(int ss=0;ss<64;ss++){ normset[ss]=0; for(int x=0;x<=VMX;x++) for(int y=0;y<=VMX;y++){ int z=ss-x-y; if(z<0||z>VMX) continue; int u=x-z,v=y-z; int n=u*u-u*v+v*v; if(n<=62) normset[ss]|=1ULL<<n; } } } /* partial row-pair products for current row vs placed rows (per depth) */
static void searchA(int r);
int suf[MX][MX+1]; /* suf[r][col] = sum_{col'>=col} rq_w(r,col') M[r][col']^2 for placed rows */
static void mksuf(int r){ suf[r][nrow]=0; for(int col=nrow-1;col>=0;col--) suf[r][col]=suf[r][col+1]+rq_w(r,col)*M[r][col]*M[r][col]; }
long long nbuild=0;
static void buildA(int r,int col,int sum,int sq,int eqprev){
  if(((++nbuild)&((1LL<<22)-1))==0){ fprintf(fo,"HB build=%lld nM=%lld nB=%lld nodes:",nbuild,nM,nB); for(int d=0;d<=nrow;d++) fprintf(fo," %lld",nodesA[d]); fprintf(fo,"\n"); fflush(fo);}
  if(sum>RS||sq>rtgt_sq(r)) return;
  int remS=RS-sum, remQ=rtgt_sq(r)-sq; if(remQ<remS) return; { int slots = isinv(r)? ((col<c? c-col:0) + 3*(nrow-(col<c?c:col))) : (nrow-col); if(remQ<minsq(remS,slots)) return; }
  for(int r2=0;r2<r;r2++){ long long D=rp_tgt(r2,r)-rp[r][r2]; long long bnd=(long long)remQ*suf[r2][col]; int mixed=(isinv(r2)!=isinv(r)); if(mixed){ if(3*D*D>bnd) return; } else { if(D*D>bnd) return; } }
  if(col==nrow){ if(remS||remQ) return;
    for(int r2=0;r2<r;r2++) if(rp[r][r2]!=rp_tgt(r2,r)) return;
    if(!isinv(r)){ /* need norms n_C in Norms(s_C) summing to N */
      unsigned long long reach=1ULL; for(int C=0;C<q;C++){ unsigned long long nr=0, nm=normset[M[r][c+C]]; for(int t=0;t<=N;t++) if(reach>>t&1ULL){ unsigned long long sh=nm<<t; nr|=sh; } reach=nr & ((N>=63)?~0ULL:((1ULL<<(N+1))-1)); }
      if(!(reach>>N&1ULL)) return; }
    addrowstats(r,1); rowsplaced++; mksuf(r);
    if(colfeas()) searchA(r+1);
    rowsplaced--; addrowstats(r,-1); return; }
  int inv=isinv(r); int hi=VMX; if(!inv && col>=c) hi=3*VMX;
  int base=0, step=1; if(inv && col<c){ step=3; base=(col==r)?DR:0; }
  int prevv=-1;
  if(SB){
    if(inv && col<c && col-1>r){ int same=1; for(int i=0;i<r;i++) if(M[i][col-1]!=M[i][col]){same=0;break;} if(same && M[r][col-1]<hi) hi=M[r][col-1]; }
    if(col>c){ int same=1; for(int i=0;i<r;i++) if(M[i][col-1]!=M[i][col]){same=0;break;} if(same && M[r][col-1]<hi) hi=M[r][col-1]; }
    if(!inv && r>c && eqprev){ prevv=M[r-1][col]; if(prevv<hi) hi=prevv; }
  }
  int ws=rs_w(r,col), wq=rq_w(r,col);
  for(int v=hi; v>=0; v--){
    if(step==3 && ((v-base)%3+3)%3) continue;
    if(sum+ws*v>RS || sq+wq*v*v>rtgt_sq(r)) continue;
    if(csum[col]+cs_w(r,col)*v>RS || csq[col]+cq_w(r,col)*v*v>ctgt_sq(col)) continue;
    int bad=0; for(int r2=0;r2<r;r2++){ if(rp[r][r2]+rp_w(r2,r,col)*v*M[r2][col] > rp_tgt(r2,r)){bad=1;break;} }
    if(bad) continue;
    for(int r2=0;r2<r;r2++) rp[r][r2]+=rp_w(r2,r,col)*v*M[r2][col];
    M[r][col]=v;
    buildA(r,col+1,sum+ws*v,sq+wq*v*v, eqprev && prevv==v);
    M[r][col]=0;
    for(int r2=0;r2<r;r2++) rp[r][r2]-=rp_w(r2,r,col)*v*M[r2][col];
  }
}

/* ---------- list-based cycle stage (after all inv rows placed) ---------- */
signed char *LST=0; long long nL=0, capL=0; int LW;
int gv[MX];
static void genrow(int col,int sum,int sq,int *ipinv){
  if(sum>RS||sq>QR) return;
  int remS=RS-sum, remQ=QR-sq; if(remQ<remS) return; if(remQ<minsq(remS,nrow-col)) return;
  for(int i=0;i<c;i++){ long long D=L-ipinv[i]; if(D<0) return; if(3*D*D>(long long)remQ*suf[i][col]) return; }
  if(col==nrow){ if(remS||remQ) return; for(int i=0;i<c;i++) if(ipinv[i]!=L) return;
    unsigned long long reach=1ULL; for(int C=0;C<q;C++){ unsigned long long nr=0, nm=normset[gv[c+C]]; for(int t=0;t<=N;t++) if(reach>>t&1ULL) nr|=nm<<t; reach=nr & ((1ULL<<(N+1))-1); }
    if(!(reach>>N&1ULL)) return;
    if(nL==capL){ capL=capL?2*capL:1<<16; LST=realloc(LST,capL*LW); }
    for(int j=0;j<nrow;j++) LST[nL*LW+j]=(signed char)gv[j]; nL++; return; }
  int hi = col<c? VMX: 3*VMX; int ws=1, wq= col<c?3:1;
  for(int v=hi; v>=0; v--){
    if(sum+ws*v>RS || sq+wq*v*v>QR) continue;
    int ok=1; for(int i=0;i<c;i++) if(ipinv[i]+v*M[i][col]>L){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<c;i++) ipinv[i]+=v*M[i][col];
    gv[col]=v; genrow(col+1,sum+ws*v,sq+wq*v*v,ipinv);
    for(int i=0;i<c;i++) ipinv[i]-=v*M[i][col];
    gv[col]=0; }
}
static int cmpdesc(const void *x,const void *y){ const signed char *a=x,*b=y; for(int j=0;j<LW;j++) if(a[j]!=b[j]) return a[j]>b[j]?-1:1; return 0; }
static int cycip(const signed char *x,const signed char *y){ int t=0; for(int j=0;j<c;j++) t+=3*x[j]*y[j]; for(int j=c;j<nrow;j++) t+=x[j]*y[j]; return t; }
static void cycrec(int R,long long *cand,long long nc){
  int r=c+R; nodesA[r]++;
  if(r==SPD){ long long id=prefixid++; if(CNT) return; if(id%NM!=MM) return; }
  if(R==q){ runB(); return; }
  if(nc < q-R) goto done;
  {
  long long *nxt = malloc(sizeof(long long)*(nc>0?nc:1));
  for(long long t=0;t<nc;t++){
    const signed char *x=LST+cand[t]*LW;
    /* R2: column cycles C-1,C equal on placed rows => x[C-1]>=x[C] */
    if(SB){ int bad=0; for(int col=c+1;col<nrow&&!bad;col++){ int same=1; for(int i=0;i<r;i++) if(M[i][col-1]!=M[i][col]){same=0;break;} if(same && x[col-1]<x[col]) bad=1; } if(bad) continue; }
    for(int j=0;j<nrow;j++) M[r][j]=x[j];
    addrowstats(r,1); rowsplaced++; mksuf(r);
    if(colfeas()){
      long long nn=0; for(long long u=t+1;u<nc;u++){ if(cycip(LST+cand[u]*LW,x)==3*L) nxt[nn++]=cand[u]; }
      cycrec(R+1,nxt,nn);
    }
    rowsplaced--; addrowstats(r,-1); for(int j=0;j<nrow;j++) M[r][j]=0;
  }
  free(nxt);
  }
  done:
  if(r==SPD){ fprintf(fo,"P %lld nM=%lld nB=%lld nsol=%lld\n",prefixid-1,nM,nB,nsol); fflush(fo); }
}
static void cycstart(void){
  LW=nrow; nL=0; int ipinv[MX]; memset(ipinv,0,sizeof(ipinv)); memset(gv,0,sizeof(gv));
  genrow(0,0,0,ipinv);
  qsort(LST,nL,LW,cmpdesc);
  if(getenv("DIAG")){ int hist[200]={0}; for(long long x=0;x<nL;x++) for(long long y=x+1;y<nL;y++){ int t=cycip(LST+x*LW,LST+y*LW); if(t>=0&&t<200) hist[t]++; } fprintf(fo,"DIAG nL=%lld inv:",nL); for(int i=0;i<c;i++){ fprintf(fo," ["); for(int j=0;j<nrow;j++) fprintf(fo,"%d%s",M[i][j],j<nrow-1?",":""); fprintf(fo,"]"); } fprintf(fo," ip54=%d maxip=",hist[54]); int mx=-1; for(int t=0;t<200;t++) if(hist[t]) mx=t; fprintf(fo,"%d\n",mx); fflush(fo); }
  long long *cand=malloc(sizeof(long long)*(nL>0?nL:1)); for(long long t=0;t<nL;t++) cand[t]=t;
  nodesA[c]--; /* cycrec counts node c again */
  cycrec(0,cand,nL); free(cand);
}
static void searchA(int r){
  nodesA[r]++;
  if(((++hb)&((1<<18)-1))==0){ fprintf(fo,"H t=%ld nM=%lld nB=%lld nodes:",(long)(clock()/CLOCKS_PER_SEC),nM,nB); for(int d=0;d<=nrow;d++) fprintf(fo," %lld",nodesA[d]); fprintf(fo,"\n"); fflush(fo); }
  if(r==SPD){ long long id=prefixid++; if(CNT) return; if(id%NM!=MM) return; }
  if(r==nrow){ runB(); return; }
  if(r==c && q>0 && LISTMODE){ cycstart(); return; }
  memset(rp[r],0,sizeof(rp[r])); for(int col=0;col<nrow;col++) M[r][col]=0;
  buildA(r,0,0,0, r>c);
  if(r==SPD){ fprintf(fo,"P %lld t=%ld nM=%lld nB=%lld nsol=%lld\n",prefixid-1,(long)(clock()/CLOCKS_PER_SEC),nM,nB,nsol); fflush(fo); }
}
int main(int argc,char**argv){
  if(argc<13){ fprintf(stderr,"usage: rational-part-list V RS N L c DR VMX sb splitdepth M m outfile [countonly]\n"); return 1; }
  V=atoi(argv[1]);RS=atoi(argv[2]);N=atoi(argv[3]);L=atoi(argv[4]);c=atoi(argv[5]);DR=atoi(argv[6]);VMX=atoi(argv[7]);SB=atoi(argv[8]);
  SPD=atoi(argv[9]);NM=atoi(argv[10]);MM=atoi(argv[11]); fo=fopen(argv[12],"w"); if(argc>13) CNT=atoi(argv[13]);
  DG=N+L; QR=N+3*L; q=(V-c)/3; nrow=c+q; if(c+3*q!=V){ fprintf(stderr,"bad c\n"); return 1; }
  if(N>62){ fprintf(stderr,"N too big for normset\n"); return 1; } mknorms();
  searchA(0);
  fprintf(fo,"END nsol=%lld nM=%lld nB=%lld prefixes=%lld nodesA:",nsol,nM,nB,prefixid); for(int d=0;d<=nrow;d++) fprintf(fo," %lld",nodesA[d]); fprintf(fo,"\n"); fclose(fo);
  printf("END nsol=%lld nM=%lld nB=%lld prefixes=%lld\n",nsol,nM,nB,prefixid); return 0; }
