#!/bin/bash
# Reproduce the computations of the paper (Section 6: the group Z31 x| Z3; Section 8: facts on PGL(3,4)).
#   bash run.sh          quick part: arithmetic, all positive controls, c = 25, 19, 13, 7 (three methods),
#                        the list of rational parts for c = 1 (two methods), and the omega-part solvers
#                        on the first three rational parts.          About 15 minutes on one core.
#   bash run.sh full     in addition: both omega-part solvers on all rational parts for c = 1.
#                        About 1.5 hours on one core per solver.
# Outputs go to out/*.out; compare with expected/*.out (timings and heartbeat lines differ).
# Needs a C/C++ compiler (gcc/g++), Python 3 with numpy (rational-part-enum.py, omega-controls.py,
# decomposition-identity-check.py).
set -e
cd "$(dirname "$0")"
mkdir -p out/bin
CC=${CC:-gcc}; CXX=${CXX:-g++}; PY=${PY:-python}
for f in orbit-search omega-solver omega-solver-independent; do $CXX -O2 -o out/bin/$f $f.cpp; done
for f in extension-check full-matrix-search rational-part-list; do $CC -O2 -o out/bin/$f $f.c; done
B=../out/bin
cd out

echo "== arithmetic of the hand proofs"
$PY ../arithmetic-checks.py > arithmetic-checks.out

echo "== facts on PGL(3,4) and orders mod d (Section 8)"
$PY ../pgl34-facts.py > pgl34-facts.out

echo "== decomposition identity (rational part / omega part), 300 random tau-invariant matrices"
$PY ../decomposition-identity-check.py > decomposition-identity-check.out

echo "== method A (orbit-search): positive controls"
{ $B/orbit-search 13 4 3 1 1 -nosb -print 0
  $B/orbit-search 13 4 3 1 1 -clos -print 0
  $B/orbit-search 7 10 16 12 4 -nosb -print 0
  $B/orbit-search 7 10 16 12 4 -clos -print 0
  $B/orbit-search 7 10 16 12 7 -nosb -print 0
  $B/orbit-search 7 10 16 12 7 -clos -print 0; } > orbit-search-controls.out
echo "== method A (orbit-search): n = 34, c = 25, 19, 13, 7"
for c in 25 19 13 7; do $B/orbit-search 25 22 34 18 $c > orbit-search-c$c.out; done
echo "== method A, c = 7: plain extension check of the 480 partial orbit matrices with 10 rows"
$B/orbit-search 25 22 34 18 7 -dump 9 partial-c7-rows10.txt > /dev/null
$B/extension-check partial-c7-rows10.txt > extension-check-c7.out

echo "== method B (rational-part-list): positive controls"
$B/rational-part-list 13 4 3 1 1 1 1 1 -1 1 0 rational-pg23.txt      > /dev/null
$B/rational-part-list 13 4 3 1 1 1 1 0 -1 1 0 rational-pg23-nosb.txt > /dev/null
$B/rational-part-list 19 15 35 10 1 0 6 1 -1 1 0 rational-paley19.txt > /dev/null
$B/rational-part-list 31 6 5 1 1 0 1 1 -1 1 0 rational-pg25.txt      > /dev/null
grep -h END rational-pg23.txt rational-pg23-nosb.txt rational-paley19.txt rational-pg25.txt > rational-part-list-controls.out
echo "== method B (rational-part-list): n = 34, c = 25, 19, 13, 7, 1"
for c in 25 19 13 7 1; do $B/rational-part-list 25 22 34 18 $c 1 6 1 -1 1 0 rational-c$c.txt > /dev/null; grep -v '^H' rational-c$c.txt | grep -v '^M' > rational-part-list-c$c.out; done
grep '^M' rational-c1.txt > rational-c1-list.txt

echo "== method C (full-matrix-search): positive controls and c = 25, 19, 13"
{ $B/full-matrix-search 13 4 3 1 1 1 1 0 -1 1 0 - 2
  $B/full-matrix-search 13 4 3 1 1 1 1 1 -1 1 0 - 2
  $B/full-matrix-search 7 10 16 12 4 1 6 0 -1 1 0 - 2
  $B/full-matrix-search 7 10 16 12 7 1 6 0 -1 1 0 - 2; } | grep END > full-matrix-search-controls.out
for c in 25 19 13; do $B/full-matrix-search 25 22 34 18 $c 1 6 1 -1 1 0 - | grep -v '^H' > full-matrix-search-c$c.out; done

echo "== c = 1: independent enumeration of the rational parts and comparison"
$PY ../rational-part-enum.py rational-c1-classes.pkl > rational-part-enum.out
$PY ../rational-part-compare.py rational-c1-classes.pkl rational-c1-list.txt rational-c1-classes.txt > rational-part-compare.out

echo "== omega-part solver: positive controls"
{ echo "PG(2,3), normalisation off"; $B/omega-solver rational-pg23-nosb.txt 4 3 1 0 1 0 4 1 | grep -v -e '^SOL' -e '^[0-9]'
  echo "PG(2,3), normalisation on";  $B/omega-solver rational-pg23.txt 4 3 1 1 1 0 4 1 | grep -v -e '^SOL' -e '^[0-9]'
  echo "Paley 19";                   $B/omega-solver rational-paley19.txt 6 35 6 1 1 0 15 10 | grep -v -e '^SOL' -e '^[0-9]'
  echo "PG(2,5)";                    $B/omega-solver rational-pg25.txt 10 5 1 1 1 0 6 1 | grep -v -e '^SOL' -e '^[0-9]'; } > omega-solver-controls.out
echo "== independent omega-part solver: positive controls (with a brute force in numpy)"
: > omega-solver-independent-controls.out
for name in fano pg23 paley pg25; do
  $PY ../omega-controls.py gen $name > /dev/null
  case $name in fano) a="2 2 1";; pg23) a="4 3 1";; paley) a="6 35 10";; pg25) a="10 5 1";; esac
  $B/omega-solver-independent $a $name.txt > $name-vsolve.txt
  { echo "== $name"; grep -e RESULT -e SUMMARY $name-vsolve.txt; $PY ../omega-controls.py check $name $name-vsolve.txt brute; } >> omega-solver-independent-controls.out
done

echo "== c = 1: both omega-part solvers on the first three rational parts"
head -3 rational-c1-list.txt > rational-c1-first3.txt
head -3 rational-c1-classes.txt > rational-c1-classes-first3.txt
$B/omega-solver rational-c1-first3.txt 8 34 6 1 1 0 22 18 > omega-solver-c1-first3.out
$B/omega-solver-independent 8 34 18 rational-c1-classes-first3.txt | grep -e RESULT -e SUMMARY > omega-solver-independent-c1-first3.out

if [ "$1" = full ]; then
  echo "== c = 1: omega-solver on all rational parts of the list (method B)"
  $B/omega-solver rational-c1-list.txt 8 34 6 1 1 0 22 18 > omega-solver-c1-all.out
  echo "== c = 1: independent omega-part solver on all classes (independent enumeration)"
  $B/omega-solver-independent 8 34 18 rational-c1-classes.txt | grep -e RESULT -e SUMMARY > omega-solver-independent-c1-all.out
fi
echo done
