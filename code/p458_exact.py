# Exact check of Erdos 458 (Lean indexing: k>=0, p_0=2) for all k with p_{k+1} <= N, using big-integer lcm.
import sys, math
N=int(sys.argv[1])
sieve=bytearray([1])*(N+1); sieve[0]=sieve[1]=0
for i in range(2,int(N**0.5)+1):
    if sieve[i]: sieve[i*i::i]=bytearray(len(sieve[i*i::i]))
primes=[i for i in range(N+1) if sieve[i]]
L=[1]*(N+1)
cur=1
for n in range(1,N+1):
    cur=math.lcm(cur,n); L[n]=cur
bad=[]; worst=0
for k in range(len(primes)-1):
    pk,pk1=primes[k],primes[k+1]
    lhs=L[pk1-1]; rhs=pk*L[pk]
    if not lhs<rhs: bad.append(pk)
    worst=max(worst, (lhs//L[pk])/pk)
print("checked all k with p_{k+1}<=%d (%d values of k); failures:"%(N,len(primes)-1), bad, " max ratio lcm(1..p_{k+1}-1)/(p_k lcm(1..p_k)) =", worst)
