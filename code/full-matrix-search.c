/* full-matrix-search.c (method C)  exhaustive search over the whole tau-invariant matrix A (2026-12-22).
   Find V x V nonneg int A with tau-symmetry: indices 0..c-1 fixed, cycles c+3t+{0,1,2} shifted +1;
   A[tau i][tau j] = A[i][j]; invariant block: A[i][i] = DR mod 3, A[i][j] = 0 mod 3 (i!=j<c);
   row/col sums RS, A A^T = A^T A = N I + L J.
   Quotient rows: invariant rows 0..c-1, then cycle reps c+3R (rows c+3R+1, +2 are tau-images).
   Symmetry breaking = consequences of lex-max (reading order = quotient vector, row-major):
    R1 inv row i, inv cols j-1,j > i equal on rows < i  => A[i][j-1] >= A[i][j]
    R2 col cycles C-1,C equal on all placed rows          => block(C-1) >= block(C) (e value or triple lex)
    R3 col cycle C constant triple on all placed cycle rows => current triple >= its rotations
    R4 cycle quotient rows lex non-increasing
    R5 cycle quotient row >= its row-rotations
   Usage: full-matrix-search V RS N L c DR VMX sb splitdepth M m [outfile|-] [mode]
     mode 2: count solutions without printing them.
     sb=0 disables all symmetry breaking (for counting controls).  chunk m of M at quotient depth splitdepth. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MX 64
int V,RS,N,L,c,q,DR,VMX,SB,SPD,NM,MM,CNTONLY=0; int DG,HS;
int F[MX][MX], placed[MX], tau[MX];
int cs[MX], ch[MX], cip[MX][MX];
long long nodes[MX], nsol=0, prefixid=0;
FILE *fo;
static int ipf(int *x,int *y){int s=0;for(int j=0;j<V;j++)s+=x[j]*y[j];return s;}
static int minh(int s,int K){ if(s<=0) return 0; if(K<=0) return 1<<29; int a=s/K,r=s%K; return (K-r)*a*(a-1)+r*(a+1)*a; }
static int nplaced=0;
static void putrow(int r,int *x){ memcpy(F[r],x,sizeof(int)*V); placed[r]=1; nplaced++;
  for(int j=0;j<V;j++){cs[j]+=x[j]; ch[j]+=x[j]*(x[j]-1);}
  for(int a=0;a<V;a++) if(x[a]) for(int b=a+1;b<V;b++) cip[a][b]+=x[a]*x[b]; }
static void delrow(int r){ int *x=F[r];
  for(int j=0;j<V;j++){cs[j]-=x[j]; ch[j]-=x[j]*(x[j]-1);}
  for(int a=0;a<V;a++) if(x[a]) for(int b=a+1;b<V;b++) cip[a][b]-=x[a]*x[b];
  placed[r]=0; nplaced--; memset(F[r],0,sizeof(int)*V); }
static int colok(void){ int K=V-nplaced;
  for(int j=0;j<V;j++){ int s=RS-cs[j], h=HS-ch[j]; if(s<0||h<0) return 0; if(minh(s,K)>h) return 0; if(s*(s-1)<h) return 0;
    if(K==0 && (s||h)) return 0; }
  for(int a=0;a<V;a++) for(int b=a+1;b<V;b++){ if(cip[a][b]>L) return 0; if(K==0 && cip[a][b]!=L) return 0; }
  return 1; }
static void search(int k);
int buf[MX][MX];     /* per-depth row buffer (full row of quotient row k) */
int ipb[MX][MX]; /* per-depth partial inner products with full rows */
int nfull; int *dummy;
static int lexcmp(int *x,int *y,int n){for(int i=0;i<n;i++) if(x[i]!=y[i]) return x[i]>y[i]?1:-1; return 0;}
/* quotient vector of cycle row: a[0..c-1], then b[C][0..2] = x at columns c+3C+m */
static void rot_row(int *x,int *y,int s){ /* y = quotient row after row rotation by s: b[C][m] -> b[C][m-s] */
  for(int j=0;j<c;j++) y[j]=x[j];
  for(int C=0;C<q;C++) for(int m=0;m<3;m++) y[c+3*C+m]=x[c+3*C+((m-s)%3+3)%3]; }
static void finish_row(int k){
  int *x=buf[k];
  if(k<c){ int r=k;
    for(int p=0;p<V;p++) if(placed[p] && ipf(x,F[p])!=L) return;
    putrow(r,x); if(colok()) search(k+1); delrow(r); return; }
  int R=k-c, r=c+3*R; int x1[MX],x2[MX];
  for(int j=0;j<V;j++) x1[tau[j]]=x[j];
  for(int j=0;j<V;j++) x2[tau[j]]=x1[j];
  if(SB){ int y[MX]; rot_row(x,y,1); if(lexcmp(y,x,V)>0) return; rot_row(x,y,2); if(lexcmp(y,x,V)>0) return; }
  for(int p=0;p<V;p++) if(placed[p] && ipf(x,F[p])!=L) return;
  if(ipf(x,x1)!=L || ipf(x,x2)!=L || ipf(x1,x2)!=L) return;
  for(int p=0;p<V;p++) if(placed[p] && (ipf(x1,F[p])!=L || ipf(x2,F[p])!=L)) return;
  putrow(r,x); putrow(r+1,x1); putrow(r+2,x2);
  if(colok()) search(k+1);
  delrow(r+2); delrow(r+1); delrow(r); }
/* build position pos of quotient row k. For inv row: pos 0..c-1 inv entries, then cycles C (value e, 3 columns).
   For cycle row: pos 0..c-1 a values, then for C: 3 entries (one at a time). pos indexes full columns. */
static void build(int k,int pos,int s,int sq,int eqprev){
  if(s>RS||sq>DG) return;
  if(pos==V){ if(s==RS&&sq==DG) finish_row(k); return; }
  int *x=buf[k]; int K=V-nplaced; int inv=(k<c);
  /* remaining row capacity check */
  { int rem=RS-s, hrem=(DG-sq)-(RS-s); int slots=V-pos; if(hrem<0) return; if(minh(rem,slots)>hrem) return; }
  if(inv && pos>=c){ int C=(pos-c)/3; /* set 3 columns at once */
    int hi=VMX, lo=0;
    if(SB && C>0){ int same=1; for(int i=0;i<k&&same;i++) if(F[i][pos-3]!=F[i][pos]) same=0; if(same) hi = x[pos-3]<hi? x[pos-3]:hi; }
    for(int v=hi;v>=lo;v--){
      int ok=1; for(int m=0;m<3;m++){ int j=pos+m; if(cs[j]+v>RS || ch[j]+v*(v-1)>HS) {ok=0;break;} }
      if(!ok) continue;
      if(3*v+s>RS) continue;
      /* partial ip */
      int bad=0; for(int p=0;p<V;p++) if(placed[p]){ int t=ipb[k][p]+v*(F[p][pos]+F[p][pos+1]+F[p][pos+2]); if(t>L){bad=1;break;} }
      if(bad) continue;
      for(int p=0;p<V;p++) if(placed[p]) ipb[k][p]+=v*(F[p][pos]+F[p][pos+1]+F[p][pos+2]);
      x[pos]=x[pos+1]=x[pos+2]=v;
      build(k,pos+3,s+3*v,sq+3*v*v,eqprev);
      for(int p=0;p<V;p++) if(placed[p]) ipb[k][p]-=v*(F[p][pos]+F[p][pos+1]+F[p][pos+2]);
      x[pos]=x[pos+1]=x[pos+2]=0; }
    return; }
  int hi=VMX, lo=0, step=1, base=0;
  if(inv){ int i=k; step=3; base=(pos==i)?DR:0; }
  if(!inv && pos<c){ /* cycle row a values: column j gets 3*a (three rows) */ }
  int prevval=-1, eqp_here=eqprev;
  if(SB){
    if(inv && pos<c && pos-1>k){ int same=1; for(int i=0;i<k&&same;i++) if(F[i][pos-1]!=F[i][pos]) same=0; if(same) hi = x[pos-1]<hi? x[pos-1]:hi; }
    if(!inv && eqprev){ int R=k-c; prevval = F[c+3*(R-1)][pos]; if(prevval<hi) hi=prevval; }
    if(!inv && pos>=c){ int C=(pos-c)/3, m=(pos-c)%3;
      /* R2: compare triple of C with C-1 if columns equal on all placed rows */
      if(C>0){ int same=1; for(int p=0;p<V&&same;p++) if(placed[p]) for(int t=0;t<3;t++) if(F[p][pos-m+t]!=F[p][pos-m-3+t]){same=0;break;}
        if(same){ /* lex: triple(C) <= triple(C-1) */ int eq=1; for(int t=0;t<m;t++) if(x[pos-m+t]!=x[pos-m-3+t]){eq=0; if(x[pos-m+t]>x[pos-m-3+t]) return; break;}
          if(eq && x[pos-3]<hi) hi=x[pos-3]; } }
      /* R3: rotation of column cycle C if all placed cycle rows constant on C: check at m==2 */
    }
  }
  for(int v=hi; v>=lo; v--){
    if(inv){ if(((v-base)%3+3)%3) continue; }
    int mult = (!inv && pos<c)?3:1; /* contribution to column */
    int j=pos;
    if(cs[j]+mult*v>RS || ch[j]+mult*v*(v-1)>HS) continue;
    if(SB && !inv && pos>=c && (pos-c)%3==2){ int C=(pos-c)/3; int allc=1;
      for(int R2=0;R2<k-c&&allc;R2++){ int rr=c+3*R2; if(F[rr][pos-2]!=F[rr][pos-1]||F[rr][pos-1]!=F[rr][pos]) allc=0; }
      if(allc){ int t0=x[pos-2],t1=x[pos-1],t2=v; int T[3]={t0,t1,t2}, A1[3]={t1,t2,t0}, A2[3]={t2,t0,t1};
        if(lexcmp(A1,T,3)>0 || lexcmp(A2,T,3)>0) continue; } (void)C; }
    int bad=0; for(int p=0;p<V;p++) if(placed[p]){ if(ipb[k][p]+v*F[p][pos]>L){bad=1;break;} }
    if(bad) continue;
    for(int p=0;p<V;p++) if(placed[p]) ipb[k][p]+=v*F[p][pos];
    x[pos]=v;
    int neq = eqprev && (prevval==v);
    build(k,pos+1,s+v,sq+v*v,neq);
    for(int p=0;p<V;p++) if(placed[p]) ipb[k][p]-=v*F[p][pos];
    x[pos]=0; }
}
int nq;
static long long hb=0;
static void search(int k){
  nodes[k]++;
  if(((++hb)&((1<<20)-1))==0){ fprintf(fo,"H t=%ld nodes:",(long)clock()/CLOCKS_PER_SEC); for(int d=0;d<=nq;d++) fprintf(fo," %lld",nodes[d]); fprintf(fo,"\n"); fflush(fo);}
  if(k==SPD){ long long id=prefixid++; if(CNTONLY) return; if(id%NM!=MM) return; }
  if(k==nq){ nsol++; if(CNTONLY==2) return; fprintf(fo,"SOL"); for(int i=0;i<V;i++){ fprintf(fo,"\n"); for(int j=0;j<V;j++) fprintf(fo,"%d ",F[i][j]); } fprintf(fo,"\n"); fflush(fo); return; }
  memset(buf[k],0,sizeof(buf[k])); memset(ipb[k],0,sizeof(ipb[k]));
  build(k,0,0,0,(k>c)?1:0);
  if(k==SPD){ fprintf(fo,"P %lld t=%ld nsol=%lld nodes:",prefixid-1,(long)clock()/CLOCKS_PER_SEC,nsol); for(int d=0;d<=nq;d++) fprintf(fo," %lld",nodes[d]); fprintf(fo,"\n"); fflush(fo);} 
}
int main(int argc,char**argv){
  if(argc<12){fprintf(stderr,"usage\n");return 1;}
  V=atoi(argv[1]);RS=atoi(argv[2]);N=atoi(argv[3]);L=atoi(argv[4]);c=atoi(argv[5]);DR=atoi(argv[6]);VMX=atoi(argv[7]);SB=atoi(argv[8]);
  SPD=atoi(argv[9]);NM=atoi(argv[10]);MM=atoi(argv[11]); fo = (argc>12 && strcmp(argv[12],"-"))? fopen(argv[12],"w"): stdout; if(argc>13) CNTONLY=atoi(argv[13]);
  DG=N+L; HS=DG-RS; q=(V-c)/3; if(c+3*q!=V){fprintf(stderr,"bad c\n");return 1;}
  if(RS*RS!=N+L*V){fprintf(stderr,"warning: r^2 != n + lambda v\n");}
  for(int i=0;i<c;i++) tau[i]=i; for(int t=0;t<V-c;t++) tau[c+t]=c+3*(t/3)+(t%3+1)%3;
  nq=c+q; search(0);
  fprintf(fo,"END nsol=%lld prefixes=%lld nodes:",nsol,prefixid); for(int k=0;k<=nq;k++) fprintf(fo," %lld",nodes[k]); fprintf(fo,"\n");
  if(fo!=stdout){ printf("END nsol=%lld prefixes=%lld\n",nsol,prefixid);} return 0; }
