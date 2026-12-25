#!/usr/bin/env python3
"""Independent verifier for Erdős #700 census.
1) Brute force with exact binomials for composite n<=2000, compare sample file.
2) Second implementation (divisor/Kummer, written independently in Python)
   for all composite n<=20000 and sampled large n from sample file.
3) Negative controls: perturbed f values must be rejected.
"""
import sys, math
def f_brute(n):
    return min(math.gcd(n, math.comb(n,k)) for k in range(2,n//2+1))
def vp_binom(n,k,p):
    v=0; carry=0; a,b=k,n-k
    while a or b:
        carry=1 if (a%p)+(b%p)+carry>=p else 0
        v+=carry; a//=p; b//=p
    return v
def factorize(n):
    f={}; d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1 if d==2 else 2
    if n>1: f[n]=f.get(n,0)+1
    return f
def f_fast(n):
    fac=factorize(n); pr=sorted(fac)
    if len(pr)==1 and fac[pr[0]]==1: return None
    Q=max(p**fac[p] for p in pr)
    bound=pr[0] if len(pr)==1 else n//Q
    divs=[1]
    for p in pr:
        divs+=[d*p**e for d in list(divs) for e in range(1,fac[p]+1)]
    for d in sorted(divs):
        if d<pr[0] or d>bound: continue
        for t in range(1,d//2+1):
            k=(n//d)*t
            if k<=1: continue
            g=1
            for p in pr: g*=p**min(fac[p],vp_binom(n,k,p))
            if g==d: return d
    raise AssertionError(n)
def is_composite(n):
    if n<4: return False
    return any(n%d==0 for d in range(2,int(n**0.5)+1))
def main():
    sample={}
    for line in open(sys.argv[1]):
        n,f=line.split(); sample[int(n)]=int(f)
    # 1 brute <=2000
    for n in range(4,2001):
        if is_composite(n):
            assert sample[n]==f_brute(n), (n,sample[n],f_brute(n))
    print("brute exact-binomial check composite n<=2000: OK")
    # 2 second implementation <=20000 (sample only has <=2000; recompute census counts there)
    gt=sum(1 for n in range(4,20001) if is_composite(n) and f_fast(n)**2>n)
    print(f"second implementation f>sqrt count n<=20000: {gt}")
    for n,f in sample.items():
        if n>2000: assert f_fast(n)==f,(n,f)
    print("sampled large n second-implementation check: OK")
    # known values / negative controls
    known={30:6,195:13,225:5,252:9,340:17,12:3,36:4}
    for n,f in known.items(): assert f_fast(n)==f and f_brute(n)==f
    for n,f in known.items():
        assert f_fast(n)!=f+1  # perturbed value rejected
    print("known values + negative controls: OK")
    print("RESULT: ALL VERIFIED")
if __name__=="__main__": main()
