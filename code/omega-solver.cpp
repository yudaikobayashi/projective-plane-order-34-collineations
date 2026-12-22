// bsolve.cpp (fable_c1, 2026-12-22) -- omega-part solver for a given rational part M.
// Input lines: "M" followed by (1+q)^2 integers (row-major): M[0][0]=d, M[0][1..q]=e, M[1+R][0]=a_R, M[1+R][1+C]=s_RC.
// Unknown: triples T[R][C]=(x,y,z) >=0, x+y+z=s_RC, entries <= VMX.  beta = (x-z) + (y-z) w.
// Condition: B B^* = N I  (q x q over Z[w]).   (Rows of M are assumed to satisfy the rational conditions.)
// Method: pivot row p (fewest candidates after column-rotation normalisation). For each pivot candidate r0,
//   every other row list is filtered by <r, r0> = 0 with a meet-in-the-middle join over two column halves,
//   then a DFS over the remaining rows on the filtered lists (pairwise orthogonality checked directly).
// Normalisation (valid for every solution, see LOG): pivot row: each triple is lex-max among its 3 rotations
//   (column rotations); every other row: its triple in column c0=0 is lex-max among its rotations (row rotations).
// Every solution is rebuilt as the full V x V matrix and verified (row sums, A A^T = N I + L J, tau-invariance).
// Usage: bsolve mfile q N VMX norm(0/1) T t [RS L d-check]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
typedef signed char i8;
int q, N, VMX, NORM, RS = -1, LAM = -1;
int Mx[16][16];
struct Opt { i8 x, y, z, u, v; int n; bool rotmax; };
static vector<Opt> options(int s) {
  vector<Opt> o;
  for (int x = 0; x <= VMX && x <= s; x++) for (int y = 0; y <= VMX && x + y <= s; y++) {
    int z = s - x - y; if (z > VMX) continue;
    Opt t; t.x = x; t.y = y; t.z = z; t.u = x - z; t.v = y - z; t.n = t.u * t.u - t.u * t.v + t.v * t.v;
    // rotations of (x,y,z): (z,x,y), (y,z,x)
    auto ge = [](int a, int b, int c, int d, int e, int f) { if (a != d) return a > d; if (b != e) return b > e; return c >= f; };
    t.rotmax = ge(x, y, z, z, x, y) && ge(x, y, z, y, z, x);
    o.push_back(t);
  }
  return o;
}
struct Cand { i8 u[12], v[12]; };
struct HalfList { int len; vector<Cand> c; vector<int> n; };
static void genhalf(int R, int c0, int c1, int normcol, HalfList &H) {
  H.len = c1 - c0; H.c.clear(); H.n.clear();
  vector<vector<Opt>> op;
  for (int C = c0; C < c1; C++) { auto o = options(Mx[1 + R][1 + C]); if (C == normcol) { vector<Opt> f; for (auto &t : o) if (t.rotmax) f.push_back(t); o = f; } op.push_back(o); }
  Cand cur; memset(&cur, 0, sizeof(cur));
  // iterative DFS
  int L = c1 - c0; vector<int> idx(L, 0); vector<int> pn(L + 1, 0);
  int d = 0; if (L == 0) { H.c.push_back(cur); H.n.push_back(0); return; }
  idx[0] = 0;
  while (d >= 0) {
    if (idx[d] >= (int)op[d].size()) { d--; if (d >= 0) idx[d]++; continue; }
    const Opt &t = op[d][idx[d]];
    if (pn[d] + t.n > N) { idx[d]++; continue; }
    cur.u[d] = t.u; cur.v[d] = t.v; pn[d + 1] = pn[d] + t.n;
    if (d == L - 1) { H.c.push_back(cur); H.n.push_back(pn[d + 1]); idx[d]++; }
    else { d++; idx[d] = 0; }
  }
}
struct Row { i8 u[12], v[12]; };
static inline void ip(const Row &a, const Row &b, int &re, int &im) {
  int r = 0, i = 0; for (int C = 0; C < q; C++) { int u = a.u[C], v = a.v[C], u2 = b.u[C], v2 = b.v[C]; r += u * u2 + v * v2 - u * v2; i += v * u2 - u * v2; }
  re = r; im = i;
}
// join table
const int KR = 256; // re, im offset 128
static vector<int> headv, stampv, nxt; static int curstamp = 0;
static inline int keyof(int n, int re, int im) { return (n * KR + (re + 128)) * KR + (im + 128); }
static void filter(const HalfList &A, const HalfList &B, int h, const Row &r0, vector<Row> &out) {
  out.clear(); curstamp++;
  if ((int)nxt.size() < (int)B.c.size()) nxt.resize(B.c.size());
  for (size_t j = 0; j < B.c.size(); j++) {
    int re = 0, im = 0; const Cand &c = B.c[j];
    for (int k = 0; k < B.len; k++) { int u = c.u[k], v = c.v[k], u2 = r0.u[h + k], v2 = r0.v[h + k]; re += u * u2 + v * v2 - u * v2; im += v * u2 - u * v2; }
    if (re < -127 || re > 127 || im < -127 || im > 127) { fprintf(stderr, "range\n"); exit(3); }
    int key = keyof(B.n[j], re, im);
    if (stampv[key] != curstamp) { stampv[key] = curstamp; headv[key] = -1; }
    nxt[j] = headv[key]; headv[key] = (int)j;
  }
  for (size_t i = 0; i < A.c.size(); i++) {
    int re = 0, im = 0; const Cand &c = A.c[i];
    for (int k = 0; k < A.len; k++) { int u = c.u[k], v = c.v[k], u2 = r0.u[k], v2 = r0.v[k]; re += u * u2 + v * v2 - u * v2; im += v * u2 - u * v2; }
    if (re < -127 || re > 127 || im < -127 || im > 127) { fprintf(stderr, "range\n"); exit(3); }
    int key = keyof(N - A.n[i], -re, -im);
    if (stampv[key] != curstamp) continue;
    for (int j = headv[key]; j >= 0; j = nxt[j]) {
      Row r; memset(&r, 0, sizeof(r));
      for (int k = 0; k < A.len; k++) { r.u[k] = c.u[k]; r.v[k] = c.v[k]; }
      for (int k = 0; k < B.len; k++) { r.u[h + k] = B.c[j].u[k]; r.v[h + k] = B.c[j].v[k]; }
      out.push_back(r);
    }
  }
}
long long nsolM, nodes, sumfilt, nfilt; FILE *fo;
Row sol[12]; int pivotrow;
static bool verify_full() {
  int c = 1, V = c + 3 * q; static int A[40][40]; memset(A, 0, sizeof(A));
  A[0][0] = Mx[0][0];
  for (int C = 0; C < q; C++) for (int m = 0; m < 3; m++) { A[0][1 + 3 * C + m] = Mx[0][1 + C]; }
  for (int R = 0; R < q; R++) {
    int t[12][3];
    for (int C = 0; C < q; C++) { int s = Mx[1 + R][1 + C], u = sol[R].u[C], v = sol[R].v[C]; int z3 = s - u - v; if (z3 % 3 || z3 < 0) return false; int z = z3 / 3; t[C][0] = u + z; t[C][1] = v + z; t[C][2] = z; if (t[C][0] < 0 || t[C][1] < 0) return false; }
    for (int j = 0; j < 3; j++) { int r = 1 + 3 * R + j; A[r][0] = Mx[1 + R][0]; for (int C = 0; C < q; C++) for (int k = 0; k < 3; k++) A[r][1 + 3 * C + k] = t[C][((k - j) % 3 + 3) % 3]; }
  }
  if (RS < 0) return true;
  for (int i = 0; i < V; i++) { int s = 0, t = 0; for (int j = 0; j < V; j++) { s += A[i][j]; t += A[j][i]; } if (s != RS || t != RS) return false; }
  for (int i = 0; i < V; i++) for (int k = 0; k < V; k++) { int s = 0, t = 0; for (int j = 0; j < V; j++) { s += A[i][j] * A[k][j]; t += A[j][i] * A[j][k]; } int tg = (i == k) ? N + LAM : LAM; if (s != tg || t != tg) return false; }
  fprintf(fo, "SOL\n"); for (int i = 0; i < V; i++) { for (int j = 0; j < V; j++) fprintf(fo, "%d ", A[i][j]); fprintf(fo, "\n"); } fflush(fo);
  return true;
}
static void dfs(vector<int> rows, vector<vector<Row>> lists) {
  nodes++;
  if (rows.empty()) { if (verify_full()) nsolM++; else { fprintf(fo, "VERIFY-FAIL\n"); fflush(fo); } return; }
  int b = 0; for (size_t i = 1; i < rows.size(); i++) if (lists[i].size() < lists[b].size()) b = (int)i;
  if (lists[b].empty()) return;
  int R = rows[b]; vector<Row> cand; cand.swap(lists[b]);
  rows.erase(rows.begin() + b); lists.erase(lists.begin() + b);
  for (auto &r : cand) {
    sol[R] = r; vector<vector<Row>> nl(lists.size()); bool ok = true;
    for (size_t i = 0; i < lists.size() && ok; i++) { for (auto &x : lists[i]) { int re, im; ip(x, r, re, im); if (re == 0 && im == 0) nl[i].push_back(x); } if (nl[i].empty()) ok = false; }
    if (ok) dfs(rows, nl);
  }
}
int main(int argc, char **argv) {
  if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
  FILE *fm = fopen(argv[1], "r"); q = atoi(argv[2]); N = atoi(argv[3]); VMX = atoi(argv[4]); NORM = atoi(argv[5]); int T = atoi(argv[6]), tt = atoi(argv[7]);
  if (argc > 9) { RS = atoi(argv[8]); LAM = atoi(argv[9]); }
  fo = stdout; headv.assign((N + 1) * KR * KR, -1); stampv.assign((N + 1) * KR * KR, 0);
  char buf[8192]; int mi = -1; long long total = 0; int h = q / 2;
  while (fgets(buf, sizeof(buf), fm)) {
    if (buf[0] != 'M') continue; mi++; if (mi % T != tt) continue;
    char *p = buf + 1; for (int i = 0; i <= q; i++) for (int j = 0; j <= q; j++) Mx[i][j] = strtol(p, &p, 10);
    // normalised full candidate counts per row -> choose pivot
    long long best = -1; int pr = 0; vector<Row> plist;
    for (int R = 0; R < q; R++) {
      // enumerate normalised (or all, if NORM=0) full rows of norm N
      vector<Row> lst; vector<vector<Opt>> op;
      for (int C = 0; C < q; C++) { auto o = options(Mx[1 + R][1 + C]); if (NORM) { vector<Opt> f; for (auto &t : o) if (t.rotmax) f.push_back(t); o = f; } op.push_back(o); }
      Row cur; memset(&cur, 0, sizeof(cur)); vector<int> idx(q, 0), pn(q + 1, 0); int d = 0; bool over = false;
      while (d >= 0) {
        if (idx[d] >= (int)op[d].size()) { d--; if (d >= 0) idx[d]++; continue; }
        const Opt &t = op[d][idx[d]];
        if (pn[d] + t.n > N) { idx[d]++; continue; }
        cur.u[d] = t.u; cur.v[d] = t.v; pn[d + 1] = pn[d] + t.n;
        if (d == q - 1) { if (pn[q] == N) { lst.push_back(cur); if (best >= 0 && (long long)lst.size() > best) { over = true; break; } } idx[d]++; }
        else { d++; idx[d] = 0; }
      }
      if (over) continue;
      if (best < 0 || (long long)lst.size() < best) { best = lst.size(); pr = R; plist = lst; }
    }
    pivotrow = pr; nsolM = 0; nodes = 0; sumfilt = 0; nfilt = 0;
    vector<HalfList> HA(q), HB(q); long long hsz = 0;
    for (int R = 0; R < q; R++) if (R != pr) { genhalf(R, 0, h, NORM ? 0 : -1, HA[R]); genhalf(R, h, q, -1, HB[R]); hsz += HA[R].c.size() + HB[R].c.size(); }
    for (auto &r0 : plist) {
      sol[pr] = r0; vector<int> rows; vector<vector<Row>> lists; bool ok = true;
      for (int R = 0; R < q && ok; R++) if (R != pr) { vector<Row> out; filter(HA[R], HB[R], h, r0, out); sumfilt += out.size(); nfilt++; if (out.empty()) ok = false; rows.push_back(R); lists.push_back(out); }
      if (ok) dfs(rows, lists);
    }
    total += nsolM;
    printf("M#%d pivot=%d npivot=%lld halves=%lld avgfilt=%.1f nodes=%lld nsol=%lld\n", mi, pr, best, hsz, nfilt ? (double)sumfilt / nfilt : 0.0, nodes, nsolM); fflush(stdout);
  }
  printf("END total=%lld\n", total); return 0;
}
