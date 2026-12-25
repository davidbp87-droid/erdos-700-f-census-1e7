#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
// f(n)=min_{1<k<=n/2} gcd(n,C(n,k)) exact census for composite n<=N
// Algorithm: if gcd(n,C(n,k))=d then n/d | k (since n/gcd(n,k) | C(n,k) | ... divides d).
// So test divisors d of n ascending, k=(n/d)t, t=1..d/2, first d attained is f(n).
// gcd via Kummer carry counts capped at v_p(n).
static int vp_binom_cap(int n,int k,int p,int cap){
  int carry=0,v=0; int a=k,b=n-k;
  while(a||b){ int s=(a%p)+(b%p)+carry; carry=(s>=p); v+=carry; if(v>=cap) return v; a/=p;b/=p; }
  return v;
}
int main(int argc,char**argv){
  int N=atoi(argv[1]);
  int *spf=malloc((N+1)*sizeof(int));
  for(int i=2;i<=N;i++){ if(!spf[i]){ spf[i]=i; if((long long)i*i<=N) for(long long j=1LL*i;j<=N;j+=i) if(!spf[j]) spf[j]=i; } }
  spf[1]=1;
  long long comp=0,gt=0,eqP=0,eqQ=0; int maxf=0,maxn=0;
  uint64_t hash=1469598103934665603ULL;
  FILE *gtf=fopen(argv[2],"w"); FILE *samp=fopen(argv[3],"w");
  // records of n/f(n) small (part c envelope): track min ratio n/f among f>sqrt? track max f and min n/f overall composite
  double minratio=1e100; int minratio_n=0,minratio_f=0;
  for(int n=4;n<=N;n++){
    int m=n; int pr[8],ex[8],np=0;
    while(m>1){ int p=spf[m],c=0; while(m%p==0){m/=p;c++;} pr[np]=p;ex[np]=c;np++; }
    if(np==1&&ex[0]==1) continue; // prime
    comp++;
    int P=pr[np-1]; int Q=1; for(int i=0;i<np;i++){int q=1;for(int e=0;e<ex[i];e++)q*=pr[i]; if(q>Q)Q=q;}
    // divisors
    int divs[1024]; int nd=1; divs[0]=1;
    for(int i=0;i<np;i++){ int cur=nd; int mult=1; for(int e=1;e<=ex[i];e++){mult*=pr[i]; for(int j=0;j<cur;j++) divs[nd++]=divs[j]*mult;} }
    // sort ascending insertion
    for(int i=1;i<nd;i++){int x=divs[i],j=i-1;while(j>=0&&divs[j]>x){divs[j+1]=divs[j];j--;}divs[j+1]=x;}
    int bound=(np==1?pr[0]:n/Q); int f=-1;
    for(int di=0;di<nd&&f<0;di++){ int d=divs[di]; if(d<pr[0]) continue; if(d>bound) break;
      for(int t=1;t<=d/2;t++){ int k=(n/d)*t; if(k<=1) continue;
        int g=1;
        for(int i=0;i<np;i++){ int v=vp_binom_cap(n,k,pr[i],ex[i]); int e=v<ex[i]?v:ex[i]; for(int j=0;j<e;j++)g*=pr[i]; if(g>d) break; }
        if(g==d){ f=d; break; }
      }
    }
    if(f<0){ fprintf(stderr,"FAIL n=%d bound=%d\n",n,bound); return 1; }
    hash^=(uint64_t)(uint32_t)f; hash*=1099511628211ULL; hash^=(uint64_t)n; hash*=1099511628211ULL;
    if((long long)f*f>n){ gt++; fprintf(gtf,"%d %d\n",n,f); }
    if(f==n/P) eqP++;
    if(f==n/Q) eqQ++;
    if(f>maxf){maxf=f;maxn=n;}
    double ratio=(double)n/f; if(ratio<minratio){minratio=ratio;minratio_n=n;minratio_f=f;}
    if(n<=2000||n%999983==0) fprintf(samp,"%d %d\n",n,f);
  }
  fclose(gtf);fclose(samp);
  printf("N=%d composite=%lld f>sqrt=%lld f=n/P=%lld f=n/Q=%lld maxf=%d at n=%d min_n_over_f=%.6f at n=%d f=%d hash=%016llx\n",
    N,comp,gt,eqP,eqQ,maxf,maxn,minratio,minratio_n,minratio_f,(unsigned long long)hash);
  return 0;
}
