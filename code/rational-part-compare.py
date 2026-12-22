# usage: python rational-part-compare.py classes.pkl list.txt out.txt
# Compares the classes found by rational-part-enum.py with the list of rational-part-list (method B) and writes
# canonical representatives of the classes (input of omega-solver-independent).
import sys
import pickle, itertools
from collections import defaultdict, Counter
mine=pickle.load(open(sys.argv[1],'rb'))
Ms=[]
for l in open(sys.argv[2]):
    if l.startswith('M '):
        v=list(map(int,l.split()[1:])); Ms.append([v[9*i:9*i+9] for i in range(9)])
def canon(M):
    d=M[0][0]; e0=M[0][1:]
    # sort columns so e is non-increasing
    order=sorted(range(8),key=lambda k:-e0[k]); e=tuple(e0[k] for k in order)
    rs=[(r[0],)+tuple(r[1+k] for k in order) for r in M[1:]]
    classes=defaultdict(list)
    for k,v in enumerate(e): classes[v].append(k)
    cl=list(classes.values()); best=None
    for combo in itertools.product(*[itertools.permutations(c) for c in cl]):
        p=list(range(8))
        for c,pc in zip(cl,combo):
            for x,y in zip(c,pc): p[x]=y
        m=tuple(sorted((r[0],)+tuple(r[1+p[k]] for k in range(8)) for r in rs))
        if best is None or m<best: best=m
    return ((d,)+e,best)
theirs=Counter(canon(M) for M in Ms)
print('mlist matrices',len(Ms),'classes',len(theirs),'mine',len(mine))
print('theirs subset of mine:',set(theirs)<=mine,' mine minus theirs:',len(mine-set(theirs)))
# transposition closure: class of the transpose
def tr(M): return [list(x) for x in zip(*M)]
tc=set(canon(tr(M)) for M in Ms)
print('transpose-closed:',tc==set(theirs))
# write canonical representatives of MY classes
with open(sys.argv[3],'w') as f:
    for (inv,rows) in sorted(mine):
        f.write('M '+' '.join(map(str,inv))+' '+' '.join(str(x) for r in rows for x in r)+'\n')
