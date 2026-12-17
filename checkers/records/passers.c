/* passers.c: the record check's fast loops (its own Montgomery strong test). Strong test convention: base reduced mod n first, a reduced base of 0 passes.
 *   passers count LIMIT BASE...        count odd n in [3, LIMIT) passing every base; every odd prime passes, so the count equals
 *                                      pi(LIMIT-1) - 1 exactly when no odd composite below LIMIT passes. Composite passers are printed.
 *   passers first PATH txt|u64 SET...   SET = K:BOUND:B1,B2,...  read a sorted list of numbers (text, first token per line; or
 *                                      uint64 little-endian) up to the largest BOUND; per set print
 *                                      "SET K rows R first F listed L": R entries below BOUND, F the first entry below BOUND passing
 *                                      every base (0 if none), L = 1 if BOUND itself is in the list.
 * Build: gcc -O3 -march=native -fopenmp passers.c -o passers */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
static inline uint64_t minv(uint64_t n){uint64_t x=n;for(int i=0;i<6;i++)x*=2-n*x;return x;}
/* t < n * 2^64 -> t / 2^64 mod n. Subtraction form: t + m*n would overflow 128 bits for n > 2^63. */
static inline uint64_t redc(u128 t,uint64_t n,uint64_t ni){uint64_t q=(uint64_t)t*ni;uint64_t th=(uint64_t)(t>>64),qh=(uint64_t)(((u128)q*n)>>64);return th>=qh?th-qh:th-qh+n;}
static int sprp(uint64_t n,uint64_t a,uint64_t ni,uint64_t r1,uint64_t r2){
  a%=n; if(a==0) return 1;
  uint64_t d=n-1; int s=__builtin_ctzll(d); d>>=s;
  uint64_t am=redc((u128)a*r2,n,ni), x=r1, mone=n-r1;
  for(int b=63-__builtin_clzll(d);b>=0;b--){x=redc((u128)x*x,n,ni); if((d>>b)&1) x=redc((u128)x*am,n,ni);}
  if(x==r1||x==mone) return 1;
  for(int i=1;i<s;i++){x=redc((u128)x*x,n,ni); if(x==mone) return 1; if(x==r1) return 0;}
  return 0;
}
static int passes(uint64_t n,const uint64_t*B,int k){
  uint64_t ni=minv(n), r1=(uint64_t)(((u128)1<<64)%n), r2=(uint64_t)(((u128)r1*r1)%n);
  for(int i=0;i<k;i++) if(!sprp(n,B[i],ni,r1,r2)) return 0;
  return 1;
}
static int count_mode(int argc,char**argv){
  uint64_t LIMIT=strtoull(argv[2],0,10); int k=argc-3; uint64_t B[64];
  for(int i=0;i<k;i++) B[i]=strtoull(argv[3+i],0,10);
  static const uint64_t W[12]={2,3,5,7,11,13,17,19,23,29,31,37};   /* deterministic below 2^64 */
  uint64_t total=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
  for(uint64_t blk=0; blk<(LIMIT>>24)+1; blk++){
    uint64_t lo=blk<<24, hi=lo+(1ULL<<24); if(hi>LIMIT) hi=LIMIT; if(lo<3) lo=3; if(!(lo&1)) lo++;
    uint64_t cnt=0;
    for(uint64_t n=lo;n<hi;n+=2){
      if(!passes(n,B,k)) continue;
      cnt++;
      int prime=1; for(int w=0;w<12;w++){ if(n==W[w]) break; if(!passes(n,&W[w],1)){prime=0;break;} }
      if(!prime){
        #pragma omp critical
        printf("COMPOSITE_PASSER %llu\n",(unsigned long long)n);
      }
    }
    total+=cnt;
  }
  printf("passers %llu\n",(unsigned long long)total);
  return 0;
}
typedef struct { int k, nb; uint64_t bound, B[16], rows, first; int listed; } Set;
static int first_mode(int argc,char**argv){
  int bin=strcmp(argv[3],"u64")==0, ns=argc-4; Set S[8]; uint64_t limit=0;
  if(ns<1||ns>8){fprintf(stderr,"1-8 sets\n");return 2;}
  for(int i=0;i<ns;i++){
    char*p=argv[4+i]; memset(&S[i],0,sizeof S[i]);
    S[i].k=(int)strtol(p,&p,10); if(*p++!=':') return 2;
    S[i].bound=strtoull(p,&p,10); if(*p++!=':') return 2;
    while(*p && S[i].nb<16){ S[i].B[S[i].nb++]=strtoull(p,&p,10); if(*p==',') p++; }
    if(S[i].bound>limit) limit=S[i].bound;
  }
  FILE*f=fopen(argv[2],"rb"); if(!f){perror(argv[2]);return 2;}
  char line[256]; uint64_t n, prev=0;
  for(;;){
    if(bin){ if(fread(&n,8,1,f)!=1) break; }
    else { if(!fgets(line,sizeof line,f)) break; char*e; n=strtoull(line,&e,10); if(e==line) continue; }
    if(n<prev){fprintf(stderr,"list not sorted at %llu\n",(unsigned long long)n);return 2;}
    prev=n;
    if(n>limit) break;
    for(int i=0;i<ns;i++){
      if(n<S[i].bound){ S[i].rows++; if(!S[i].first && passes(n,S[i].B,S[i].nb)) S[i].first=n; }
      else if(n==S[i].bound) S[i].listed=1;
    }
  }
  fclose(f);
  for(int i=0;i<ns;i++) printf("SET %d rows %llu first %llu listed %d\n",S[i].k,(unsigned long long)S[i].rows,(unsigned long long)S[i].first,S[i].listed);
  return 0;
}
int main(int argc,char**argv){
  if(argc>=4&&!strcmp(argv[1],"count")) return count_mode(argc,argv);
  if(argc>=5&&!strcmp(argv[1],"first")) return first_mode(argc,argv);
  fprintf(stderr,"usage: %s count LIMIT BASE... | first PATH txt|u64 K:BOUND:B1,B2,...\n",argv[0]);
  return 2;
}
