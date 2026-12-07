#!/usr/bin/env python3
"""Self-tests: (1) the hull checker and placement rules on random miniature mixed-radix chains,
each brute-forced for 3-APs; (2) negative controls (bad placements must be caught)."""
import random, itertools
from verify_mixed_radix_stages import hull_ok, qw
def enum_block(ds, r):
    vals=[(0,0)]; w=1
    for p,c in ds:
        vals=[(v+d*w,s+qw(d,c)) for v,s in vals for d in range(p) if s+qw(d,c)<=r]; w*=2*p-1
    return sorted(v for v,s in vals if s==r)
def has3ap(S):
    st=set(S); L=sorted(S)
    for i in range(len(L)):
        for k in range(i+1,len(L)):
            if (L[i]+L[k])%2==0 and (L[i]+L[k])//2 in st: return True
    return False
random.seed(20261207); chains=0; blocks=0
for trial in range(300):
    ds=[]; 
    for _ in range(random.randint(1,4)):
        p=random.randint(2,6); c=random.choice([max(0,p//2-1),(p-3)//2 if p>=3 else 0, random.randrange(p)])
        ds.append((p,c))
    B=enum_block(ds, random.randint(0,6))
    if len(B)<2: continue
    assert not has3ap(B); blocks+=1
Z=[1,2,4,5]; 
for trial in range(200):
    Z=[1,2,4,5,10,11,13,14][:random.randint(2,8)]; z=max(Z)
    for st in range(3):
        while True:
            ds=[(random.randint(2,5),0) for _ in range(random.randint(1,3))]; ds=[(p,random.randrange(p)) for p,_ in ds]
            B=enum_block(ds,random.randint(0,4))
            if B: break
        T0=[v-B[0] for v in B]; t=T0[-1]
        if st==0 and random.random()<0.5:
            m=max(z,t); offs=[m+z+1,3*m+2*t+z+3,3*m+4*t+z+4]
        else: offs=[max(2*z,z+t+1)]
        H=[(1,z)]+[(a,a+t) for a in offs]; assert hull_ok(H)
        Z=Z+[a+u for a in offs for u in T0]; z=max(Z)
    assert not has3ap(Z), Z; chains+=1
# negative controls
bad=0
for z in range(3,40):
    for t in range(1,40):
        for a in range(z+1,2*z+t+2):
            ok=hull_ok([(1,z),(a,a+t)])
            if ok: assert a>=2*z and a>=z+t+1, (z,t,a)
            if not ok: bad+=1
print(f"PASS blocks={blocks} 3-AP-free; chains={chains} brute-forced 3-AP-free; negative controls rejected={bad}; "
      "hull_ok([1,z],[a,a+t]) accepted only when a>=max(2z,z+t+1)")
