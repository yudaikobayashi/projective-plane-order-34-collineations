# numerically check the rational/omega decomposition identities on random tau-invariant matrices
import numpy as np, random
def tauinv(V,c,rng):
    q=(V-c)//3; tau=list(range(c))+[c+3*(t//3)+(t%3+1)%3 for t in range(V-c)]
    A=np.zeros((V,V),int); seen=set()
    for i in range(V):
        for j in range(V):
            if (i,j) in seen: continue
            v=rng.randint(0,6); x,y=i,j
            for _ in range(3): A[x,y]=v; seen.add((x,y)); x,y=tau[x],tau[y]
    return A,tau,q
rng=random.Random(1); bad=0
for trial in range(300):
    c=rng.choice([1,4,7,13]); V=c+3*rng.randint(1,4)
    A,tau,q=tauinv(V,c,rng)
    inv=A[:c,:c]; e=A[:c,c::3]; a=A[c::3,:c]
    s=np.array([[A[c+3*R, c+3*C:c+3*C+3].sum() for C in range(q)] for R in range(q)])
    beta=np.array([[A[c+3*R,c+3*C]+A[c+3*R,c+3*C+1]*np.exp(2j*np.pi/3)+A[c+3*R,c+3*C+2]*np.exp(4j*np.pi/3) for C in range(q)] for R in range(q)])
    G=A@A.T; H=A.T@A
    r=lambda R,k: c+3*R+k
    for i in range(c):
        for i2 in range(c):
            bad+= G[i,i2]!=(inv[i]@inv[i2]+3*e[i]@e[i2])
        for R in range(q):
            for k in range(3): bad+= G[i,r(R,k)]!=(inv[i]@a[R]+e[i]@s[R])
    for R in range(q):
        for R2 in range(q):
            tot=sum(G[r(R,0),r(R2,k)] for k in range(3)); bad+= tot!=(3*a[R]@a[R2]+s[R]@s[R2])
            # omega: ip((R,0),(R2,k)) = a.a' + s.s'/3 + (2/3) Re(w^{?k} sum beta conj beta')
            z=(beta[R]*np.conj(beta[R2])).sum()
            for k in range(3):
                val=a[R]@a[R2]+s[R]@s[R2]/3
                ok=any(abs(G[r(R,0),r(R2,k)]-(val+2/3*(np.exp(sg*2j*np.pi*k/3)*z).real))<1e-6 for sg in (1,-1))
                bad+= not ok
    # columns
    for j in range(c):
        for j2 in range(c): bad+= H[j,j2]!=(inv[:,j]@inv[:,j2]+3*a[:,j]@a[:,j2])
        for C in range(q):
            for m in range(3): bad+= H[j,r(C,m)]!=(inv[:,j]@e[:,C]+a[:,j]@s[:,C])
    for C in range(q):
        for C2 in range(q):
            tot=sum(H[r(C,0),r(C2,m)] for m in range(3)); bad+= tot!=(3*e[:,C]@e[:,C2]+s[:,C]@s[:,C2])
    # sums
    for i in range(c): bad+= A[i].sum()!=inv[i].sum()+3*e[i].sum(); bad+= A[:,i].sum()!=inv[:,i].sum()+3*a[:,i].sum()
    for R in range(q): bad+= A[r(R,0)].sum()!=a[R].sum()+s[R].sum(); bad+= A[:,r(R,0)].sum()!=e[:,R].sum()+s[:,R].sum()
print("identity mismatches:",bad)
