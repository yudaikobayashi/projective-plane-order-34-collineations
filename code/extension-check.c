// plain check: extensions of dumped c=7 partial orbit matrices (rows 0..9) by an 11th row (cycle row), no SB, no lift test
#include <stdio.h>
#include <stdlib.h>
int C=7,Q=6,N=13; int cand[13]; int (*L)[13]; long nc=0,cap=1<<20;
void gen(int k,int s,int sq){ if(s>22||sq>88) return; if(k==N){ if(s==22&&sq==88){ if(nc==cap){cap*=2;L=realloc(L,cap*sizeof*L);} for(int j=0;j<N;j++)L[nc][j]=cand[j]; nc++;} return;}
  int hi=k<C?6:18; for(int v=0;v<=hi;v++){cand[k]=v; gen(k+1,s+v,sq+(k<C?3:1)*v*v);} }
int main(int argc,char**argv){ L=malloc(cap*sizeof*L); gen(0,0,0); printf("candidates %ld\n",nc);
  if(argc<2){fprintf(stderr,"usage: extension-check dumpfile\n");return 1;} FILE*f=fopen(argv[1],"r"); if(!f){fprintf(stderr,"cannot open %s\n",argv[1]);return 1;} int O[10][13]; long np=0,ext=0;
  while(1){ int ok=1; for(int i=0;i<10&&ok;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&O[i][j])!=1){ok=0;break;} if(!ok)break; np++;
    int cs[13]; for(int j=0;j<N;j++){cs[j]=0; for(int i=0;i<10;i++) cs[j]+= (j<C && i>=C)?3*O[i][j]:O[i][j];}
    for(long c=0;c<nc;c++){ int *v=L[c]; int good=1;
      for(int j=0;j<N&&good;j++){ int add=(j<C)?3*v[j]:v[j]; if(cs[j]+add>22) good=0; }
      for(int i=0;i<10&&good;i++){ int s=0; if(i<C){ for(int j=0;j<N;j++) s+=O[i][j]*v[j]; if(s!=18) good=0; }
        else { for(int j=0;j<N;j++) s+=(j<C?3:1)*O[i][j]*v[j]; if(s!=54) good=0; } }
      if(good) ext++; } }
  printf("partials %ld extensions %ld\n",np,ext); return 0; }
