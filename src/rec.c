// Records of Q_k(n) = prod_{i<k} B2(n+i) / n^2, k=2..8, 2<=n<=N.
// Outputs candidate list (superset of records, near-ties within EPS kept) as "k n".
// Exact resolution done in post.py.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define KMAX 8
#define EPS 1e-9
#define SEG (1<<22)

static int *primes; static int np;

typedef struct { int cnt[KMAX+1], cap[KMAX+1]; int64_t *v[KMAX+1]; double *w[KMAX+1]; } Cand;
static void push(Cand *c, int k, int64_t n, double x){
  if(c->cnt[k]==c->cap[k]){ c->cap[k]=c->cap[k]?2*c->cap[k]:16; c->v[k]=realloc(c->v[k],c->cap[k]*sizeof(int64_t)); c->w[k]=realloc(c->w[k],c->cap[k]*sizeof(double)); }
  c->w[k][c->cnt[k]]=x; c->v[k][c->cnt[k]++]=n;
}

int main(int argc,char**argv){
  int64_t N = argc>1? atoll(argv[1]) : 1000000000LL;
  int th = argc>2? atoi(argv[2]) : 3;
  int64_t M = N+KMAX; // need B2 up to N+7
  int lim = (int)sqrt((double)M)+2;
  char *sv=calloc(lim+1,1); primes=malloc(sizeof(int)*(lim+1)); np=0;
  for(int i=2;i<=lim;i++){ if(!sv[i]){ primes[np++]=i; for(long j=(long)i*i;j<=lim;j+=i) sv[j]=1; } }
  int64_t nseg = (N-2)/SEG + 1;
  Cand *cs = calloc(nseg,sizeof(Cand));
  omp_set_num_threads(th);
  #pragma omp parallel
  {
    uint64_t *B = malloc(sizeof(uint64_t)*(SEG+KMAX));
    double *L = malloc(sizeof(double)*(SEG+KMAX));
    #pragma omp for schedule(dynamic,1)
    for(int64_t s=0;s<nseg;s++){
      int64_t lo = 2 + s*SEG; int64_t hi = lo+SEG; if(hi>N+1) hi=N+1; // n in [lo,hi)
      int64_t mhi = hi + KMAX - 1; // m in [lo, mhi)
      int64_t len = mhi-lo;
      for(int64_t i=0;i<len;i++) B[i]=1;
      for(int pi=0;pi<np;pi++){
        int64_t p=primes[pi]; int64_t pp=p*p; if(pp>=mhi) break;
        for(int64_t q=pp, j=2; q<mhi; q*=p, j++){
          uint64_t f = (j==2)? (uint64_t)pp : (uint64_t)p;
          int64_t st = ((lo+q-1)/q)*q;
          for(int64_t m=st;m<mhi;m+=q) B[m-lo]*=f;
          if(q > mhi/p) break;
        }
      }
      for(int64_t i=0;i<len;i++) L[i]= B[i]==1?0.0:log((double)B[i]);
      double mx[KMAX+1]; for(int k=0;k<=KMAX;k++) mx[k]=-1e300;
      Cand *c=&cs[s];
      for(int64_t n=lo;n<hi;n++){
        int64_t i=n-lo; double t=2.0*log((double)n);
        double sum=L[i];
        for(int k=2;k<=KMAX;k++){
          sum+=L[i+k-1];
          double v=sum-t;
          if(v>mx[k]-EPS){ push(c,k,n,v); if(v>mx[k]) mx[k]=v; }
        }
      }
    }
    free(B); free(L);
  }
  // merge: global filter (still with EPS) then print
  for(int k=2;k<=KMAX;k++){
    double gm=-1e300;
    for(int64_t s=0;s<nseg;s++){
      Cand *c=&cs[s];
      for(int j=0;j<c->cnt[k];j++){
        int64_t n=c->v[k][j];
        double x=c->w[k][j];
        if(x>gm-EPS){ printf("%d %lld\n",k,(long long)n); if(x>gm) gm=x; }
      }
    }
  }
  return 0;
}
