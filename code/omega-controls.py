# Builds control inputs (M + known triples) from cyclic designs with a multiplier of order 3,
# and an independent brute force (direct integer row products, numpy) for cross-checking counts.
import sys, itertools, json
import numpy as np

def build(p, D, m, N, lam):
    A = [[1 if (j - i) % p in D else 0 for j in range(p)] for i in range(p)]
    A = np.array(A)
    assert (A @ A.T == N*np.eye(p, dtype=int) + lam).all()
    seen = {0}; reps = []
    for r in range(1, p):
        if r not in seen:
            reps.append(r); c = [r, r*m % p, r*m*m % p]; assert len(set(c)) == 3 and c[2]*m % p == r
            seen.update(c)
    q = len(reps); assert 3*q + 1 == p
    order = [0] + [r*pow(m, k, p) % p for r in reps for k in range(3)]
    P = A[np.ix_(order, order)]          # permuted matrix, index 0 fixed, cycles of 3
    M = np.zeros((q+1, q+1), dtype=int); T = {}
    M[0, 0] = P[0, 0]
    for C in range(1, q+1):
        blk = P[0, 1+3*(C-1):4+3*(C-1)]; assert len(set(blk)) == 1; M[0, C] = blk[0]
        blk = P[1+3*(C-1):4+3*(C-1), 0]; assert len(set(blk)) == 1; M[C, 0] = blk[0]
    for R in range(1, q+1):
        for C in range(1, q+1):
            t = tuple(int(P[1+3*(R-1), 1+3*(C-1)+k]) for k in range(3))
            for j in range(3):
                for k in range(3):
                    assert P[1+3*(R-1)+j, 1+3*(C-1)+k] == t[(k-j) % 3]   # circulant in the required sense
            T[(R, C)] = t; M[R, C] = sum(t)
    return q, M, T, P

def rot(t): return (t[2], t[0], t[1])
def canon(t): return max(t, rot(t), rot(rot(t)))
def normalize(q, T, first):
    T = dict(T)
    for C in range(1, q+1):
        while T[(first, C)] != canon(T[(first, C)]):
            for R in range(1, q+1): T[(R, C)] = rot(T[(R, C)])
    for R in range(1, q+1):
        if R == first: continue
        fn = [C for C in range(1, q+1) if len(set(T[(R, C)])) > 1][0]
        while T[(R, fn)] != canon(T[(R, fn)]):
            for C in range(1, q+1): T[(R, C)] = rot(T[(R, C)])
    return T
def is_normal(q, T, first):
    return normalize(q, T, first) == T
def tstr(q, T): return ' '.join('%d%d%d' % T[(R, C)] for R in range(1, q+1) for C in range(1, q+1))

def brute(q, M, N, lam, first):
    """all normalized solutions, by direct integer conditions on rows of A (no Z[w])."""
    opts = lambda s: [(x, y, s-x-y) for x in range(s+1) for y in range(s+1-x)]
    cands = {}
    for R in range(1, q+1):
        a = M[R, 0]; L = []
        def rec(C, cur, sq, cr):
            if sq > N + lam - a*a or cr > lam - a*a: return
            if C > q:
                if sq == N + lam - a*a and cr == lam - a*a: L.append(list(cur))
                return
            for t in opts(M[R, C]):
                rec(C+1, cur+[t], sq + t[0]**2+t[1]**2+t[2]**2, cr + t[0]*t[1]+t[1]*t[2]+t[2]*t[0])
        rec(1, [], 0, 0)
        keep = []
        for row in L:
            if R == first: ok = all(t == canon(t) for t in row)
            else:
                fn = [t for t in row if len(set(t)) > 1]
                ok = bool(fn) and fn[0] == canon(fn[0])
            if ok: keep.append(row)
        cands[R] = keep
    vec = {R: np.array([[v for t in row for v in t] for row in cands[R]], dtype=np.int64).reshape(len(cands[R]), 3*q) for R in cands}
    def shifts(v):  # rows j=0,1,2 of the cycle whose j=0 row is v
        w = v.reshape(q, 3); return [np.roll(w, j, axis=1).reshape(-1) for j in range(3)]
    sols = []
    def dfs(rem, lists, chosen):
        if not rem: sols.append(dict(chosen)); return
        R = min(rem, key=lambda r: len(lists[r])); rem2 = [r for r in rem if r != R]
        for i in lists[R]:
            v = vec[R][i]; sh = shifts(v); nl = {}; dead = False
            for R2 in rem2:
                X = vec[R2][lists[R2]]; t = lam - M[R, 0]*M[R2, 0]
                ok = (X @ sh[0] == t) & (X @ sh[1] == t) & (X @ sh[2] == t)
                nl[R2] = [lists[R2][k] for k in np.nonzero(ok)[0]]
                if not nl[R2]: dead = True; break
            if not dead: chosen[R] = i; dfs(rem2, nl, chosen); del chosen[R]
    rem = [first] + [r for r in range(1, q+1) if r != first]
    # force 'first' to be chosen first
    lists = {R: list(range(len(cands[R]))) for R in cands}
    for i in lists[first]:
        v = vec[first][i]; sh = shifts(v); nl = {}; dead = False
        for R2 in rem[1:]:
            X = vec[R2]; t = lam - M[first, 0]*M[R2, 0]
            ok = (X @ sh[0] == t) & (X @ sh[1] == t) & (X @ sh[2] == t)
            nl[R2] = list(np.nonzero(ok)[0])
            if not nl[R2]: dead = True; break
        if not dead: dfs(rem[1:], nl, {first: i})
    out = set()
    for s in sols:
        T = {(R, C): tuple(cands[R][s[R]][C-1]) for R in range(1, q+1) for C in range(1, q+1)}
        out.add(tstr(q, T))
    return out

CTRL = {
 'fano':  (7,  {1, 2, 4}, 2, 2, 1),
 'pg23':  (13, {0, 1, 3, 9}, 3, 3, 1),
 'paley': (19, None, 7, 35, 10),
 'pg25':  (31, {1, 5, 25, 11, 24, 27}, 5, 5, 1),
}
def get(name):
    p, D, m, N, lam = CTRL[name]
    if name == 'paley':
        Qs = {(x*x) % 19 for x in range(1, 19)}
        A = 6*np.eye(19, dtype=int) + np.array([[1 if (j-i) % 19 in Qs else 0 for j in range(19)] for i in range(19)])
        assert (A @ A.T == 35*np.eye(19, dtype=int) + 10).all()
        # reuse build() with a weighted "difference function"
        class W(dict): pass
        seen = {0}; reps = []
        for r in range(1, p):
            if r not in seen: reps.append(r); seen.update([r, r*m % p, r*m*m % p])
        q = len(reps); order = [0] + [r*pow(m, k, p) % p for r in reps for k in range(3)]
        P = A[np.ix_(order, order)]
        M = np.zeros((q+1, q+1), dtype=int); T = {}
        M[0, 0] = P[0, 0]
        for C in range(1, q+1):
            assert len(set(P[0, 1+3*(C-1):4+3*(C-1)])) == 1 and len(set(P[1+3*(C-1):4+3*(C-1), 0])) == 1
            M[0, C] = P[0, 1+3*(C-1)]; M[C, 0] = P[1+3*(C-1), 0]
        for R in range(1, q+1):
            for C in range(1, q+1):
                t = tuple(int(P[1+3*(R-1), 1+3*(C-1)+k]) for k in range(3))
                for j in range(3):
                    for k in range(3): assert P[1+3*(R-1)+j, 1+3*(C-1)+k] == t[(k-j) % 3]
                T[(R, C)] = t; M[R, C] = sum(t)
        return q, M, T, N, lam
    q, M, T, P = build(p, D, m, N, lam)
    return q, M, T, N, lam

if __name__ == '__main__':
    cmd = sys.argv[1]; name = sys.argv[2]
    q, M, T, N, lam = get(name)
    if cmd == 'gen':
        open(name + '.txt', 'w').write('M ' + ' '.join(str(int(v)) for v in M.reshape(-1)) + '\n')
        print(name, 'q', q, 'N', N, 'lam', lam); print(M)
    elif cmd == 'check':   # check <name> <solver output file> [brute]
        sols = []; first = None
        for line in open(sys.argv[3]):
            if line.startswith('SOL'):
                first = int(line.split('first=')[1].split()[0]); assert 'fullcheck=OK' in line
                sols.append(line.split('T: ')[1].strip())
            if line.startswith('M#'): first = int(line.split('first=')[1])
        print(name, 'solver solutions:', len(sols), 'distinct:', len(set(sols)), 'first row', first)
        known = tstr(q, normalize(q, T, first))
        print('known solution (normalized) found by solver:', known in set(sols))
        if len(sys.argv) > 4:
            b = brute(q, M, N, lam, first)
            print('brute force normalized solutions:', len(b), ' equal to solver set:', b == set(sols))
