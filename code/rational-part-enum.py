# rational-part-enum.py -- independent enumeration of the rational part M for c = 1 (written from the equations only).
# usage: python rational-part-enum.py out.pkl     (needs numpy; about a minute)
# M = [[d, e_1..e_8],[a_R, s_R1..s_R8]].  Row conditions (these imply the column conditions, A nonsingular):
#   inv row: d + 3 sum e = 22, d^2 + 3 sum e^2 = 52, d = 1 mod 3
#   cyc row: a + sum s = 22, 3a^2 + sum s^2 = 88, d a + sum e s = 18;  two cyc rows: 3 a a' + sum s s' = 54
# Symmetry: Gamma = column perms fixing e, and row perms. Every solution is Gamma-equivalent to one containing a
# row that is sorted (non-increasing inside each e-class). For each sorted row r0 list all 8-cliques through r0.
import itertools, sys, numpy as np
from collections import defaultdict
sys.setrecursionlimit(10000)
def inv_rows():
    out=[]
    for d in (1,4,7,10,13,16,19,22):
        if (22-d)%3: continue
        S=(22-d)//3; Q=52-d*d
        if Q<0 or Q%3: continue
        Q//=3
        def rec(k,mx,s,qq,cur):
            if k==8:
                if s==0 and qq==0: out.append((d,tuple(cur)))
                return
            for v in range(min(mx,s),-1,-1):
                if v*v>qq: continue
                rec(k+1,v,s-v,qq-v*v,cur+[v])
        rec(0,S,S,Q,[])
    return out
def cyc_rows(d,e):
    out=[]
    for a in range(0,6):
        S=22-a; Q=88-3*a*a; T=18-d*a
        if Q<0 or T<0: continue
        def rec(k,s,qq,t,cur):
            if k==8:
                if s==0 and qq==0 and t==0: out.append((a,)+tuple(cur))
                return
            for v in range(min(s,int(qq**0.5)+1),-1,-1):
                if v*v>qq or e[k]*v>t: continue
                rec(k+1,s-v,qq-v*v,t-e[k]*v,cur+[v])
        rec(0,S,Q,T,[])
    return out
allM=set(); stats=[]
for d,e in inv_rows():
    rows=cyc_rows(d,e); n=len(rows)
    R=np.array(rows,dtype=np.int32); W=R.copy(); W[:,0]*=3
    classes=defaultdict(list)
    for k,v in enumerate(e): classes[v].append(k)
    cl=[c for c in classes.values()]
    def is_sorted(r):
        return all(r[1+c[i]]>=r[1+c[i+1]] for c in cl for i in range(len(c)-1))
    perms=[]
    for combo in itertools.product(*[itertools.permutations(c) for c in cl]):
        p=list(range(8))
        for c,pc in zip(cl,combo):
            for x,y in zip(c,pc): p[x]=y
        perms.append(p)
    found=set(); ncl=0
    for i0 in range(n):
        if not is_sorted(rows[i0]): continue
        nb=np.nonzero(W@R[i0]==54)[0]
        if len(nb)<7: continue
        G=(W[nb]@R[nb].T==54)
        idx=list(range(len(nb)))
        def rec(chosen,cand):
            if len(chosen)==7:
                found.add(frozenset([i0]+[int(nb[c]) for c in chosen])); return
            if len(chosen)+len(cand)<7: return
            for t,cix in enumerate(cand):
                nc=[x for x in cand[t+1:] if G[cix,x]]
                rec(chosen+[cix],nc)
        rec([],idx)
    # canonical forms
    canon=set()
    for f in found:
        rs=[rows[i] for i in f]
        best=None
        for p in perms:
            m=tuple(sorted((r[0],)+tuple(r[1+p[k]] for k in range(8)) for r in rs))
            if best is None or m<best: best=m
        canon.add(((d,)+e,best))
    stats.append((d,e,n,len(found),len(canon)))
    print(d,e,'rows',n,'cliques',len(found),'classes',len(canon),flush=True)
    allM|=canon
import pickle; pickle.dump(allM,open(sys.argv[1] if len(sys.argv)>1 else 'rational-c1-classes.pkl','wb'))
print('total classes',len(allM))
