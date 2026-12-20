# For each close pair r^a, q^b from p458_far: is there a prime strictly between them? If not, gather every prime power
# in that prime gap and test the Erdos 458 inequality exactly.
import sys
def is_prime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True   # deterministic for n < 3.3e24; beyond that a strong probable-prime test with 13 bases
def iroot(n,k):
    x=int(round(n**(1.0/k)))
    while x**k>n: x-=1
    while (x+1)**k<=n: x+=1
    return x
def prime_power_base(n):
    for k in range(60,1,-1):
        r=iroot(n,k)
        if r>1 and r**k==n and is_prime(r): return r,k
    return None
tot=0
for line in sys.stdin:
    if not line.startswith("PAIR"): 
        if line.startswith("DONE"): print(line.strip())
        continue
    tot+=1
    a,b=line.split()[1:3]
    r,ea=map(int,a.split('^')); q,eb=map(int,b.split('^'))
    u,v=sorted((r**ea,q**eb))
    between=[t for t in range(u+1,v) if is_prime(t)][:1]
    if between:
        print(f"{r}^{ea}={r**ea}, {q}^{eb}={q**eb}: diff {v-u}, prime {between[0]} lies between -> different gaps"); continue
    P=u-1
    while not is_prime(P): P-=1
    P2=v+1
    while not is_prime(P2): P2+=1
    prod=1; members=[]
    for t in range(P+1,P2):
        pb=prime_power_base(t)
        if pb: prod*=pb[0]; members.append(f"{pb[0]}^{pb[1]}")
    print(f"SAME GAP ({P},{P2}) members {members} prod/p_k={prod/P:.3g} {'COUNTEREXAMPLE' if prod>=P else 'ok'}")
print("pairs checked:",tot)
