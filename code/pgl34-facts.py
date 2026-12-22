# Facts used in Section 8: which d have -1 in <2> or <17> mod d (Lemma 8.1),
# and the elements of PGL(3,4) of order 3, 5, 7, 9 and the Sylow 3-subgroup D:<pi>, by enumeration.
# Standard library only. About 5 seconds.
import itertools, math
from collections import Counter
def gen(q,d):
    s=set();x=1
    while True:
        x=x*q%d
        s.add(x)
        if x==1:break
    return s
print("d : -1 in <2>, -1 in <17>")
for d in [3,9,27,5,11,33,7,21,63,15,35,55,45,105,165,99,77]:
    print(d, (d-1) in gen(2,d), (d-1) in gen(17,d) if d%17 else None)
# F4: 0,1,2=w,3=w^2
MUL=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
def mv(A,v): 
    return tuple(MUL[A[3*i]][v[0]]^MUL[A[3*i+1]][v[1]]^MUL[A[3*i+2]][v[2]] for i in range(3))
INV=[0,1,3,2]
def norm(v):
    for x in v:
        if x: 
            c=INV[x]; return tuple(MUL[c][y] for y in v)
pts=[v for v in itertools.product(range(4),repeat=3) if any(v) and norm(v)==v]
idx={p:i for i,p in enumerate(pts)}
assert len(pts)==21
def perm(A):
    try: return tuple(idx[norm(mv(A,p))] for p in pts)
    except (TypeError, KeyError): return None
def mm(A,B): return tuple( MUL[A[3*i]][B[j]]^MUL[A[3*i+1]][B[3+j]]^MUL[A[3*i+2]][B[6+j]] for i in range(3) for j in range(3))
seen={}
for A in itertools.product(range(4),repeat=9):
    nz=[x for x in A if x]
    if not nz or nz[0]!=1: continue
    p=perm(A)
    if p is None or len(set(p))!=21: continue
    seen[p]=A
print("|PGL(3,4)| =",len(seen))
def cyc(p):
    s=set();c=[]
    for i in range(21):
        if i in s: continue
        l=0;j=i
        while j not in s: s.add(j); j=p[j]; l+=1
        c.append(l)
    return c
tab=Counter()
for p in seen:
    c=cyc(p); o=math.lcm(*c); tab[(o,c.count(1), tuple(sorted(Counter(c).items())))]+=1
for k in sorted(tab): 
    if k[0] in (1,3,5,7,9): print("order",k[0],"fixed pts",k[1],"cycles",k[2],"count",tab[k])
print("orders present:",sorted({k[0] for k in tab}))
# Sylow 3: D:<pi>
w=2
def diag(a,b,c): return (a,0,0,0,b,0,0,0,c)
PI=(0,1,0,0,0,1,1,0,0)
D=[diag(1,b,c) for b in (1,2,3) for c in (1,2,3)]
U=set()
P=[diag(1,1,1),PI,mm(PI,PI)]
for x in P:
    for dd in D: U.add(perm(mm(x,dd)))
# closure check
assert all(tuple(a[b[i]] for i in range(21)) in U for a in U for b in U)
print("|U| =",len(U), "exponent 3:",all(math.lcm(*cyc(p)) in (1,3) for p in U))
def det(A):
    a,b,c,d,e,f,g,h,i=A
    M=MUL
    return M[a][M[e][i]^M[f][h]]^M[b][M[d][i]^M[f][g]]^M[c][M[d][h]^M[e][g]]
d0=diag(1,2,3)
for delta in [diag(1,1,1),diag(2,1,1),diag(3,1,1)]:
    res=[]
    for i in range(3):
        X=mm(PI,delta)
        for _ in range(i): X=mm(X,d0)
        res.append(cyc(perm(X)).count(1))
    # whole group <d0, pi delta> fixed points
    print("det delta =",det(delta),"fixed pts of pi*delta*d^i:",res, " d fixes",cyc(perm(d0)).count(1))
# order-5: fixed line & regular on it
lines=pts
def online(l,p): return (MUL[l[0]][p[0]]^MUL[l[1]][p[1]]^MUL[l[2]][p[2]])==0
ok=True
for p,A in seen.items():
    c=cyc(p)
    if math.lcm(*c)==5:
        fl=[l for l in lines if {p[idx[x]] for x in pts if online(l,x)}=={idx[x] for x in pts if online(l,x)}]
        fp=[i for i in range(21) if p[i]==i]
        if len(fl)!=1 or len(fp)!=1 or online(fl[0],pts[fp[0]]) or any(p[idx[x]]==idx[x] for x in pts if online(fl[0],x)): ok=False
print("order 5: one fixed pt, one fixed line, non-incident, regular on line:",ok)
