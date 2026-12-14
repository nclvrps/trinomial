#!/bin/bash
# probdist_test.sh -- coarse_sieve 1.1's --probdist and --cert-order poly,
# with the emulated build from src/Makefile (make emul-coarse_sieve) or a
# GPU build:
#   bash tests/probdist_test.sh [COARSE_SIEVE]
# For r = 9689 and 44497, degrees 2-16:
#   - the poly-ordered cert is the s-ordered one put through
#     LC_ALL=C sort -t' ' -k2,2n -k3,3 -k1,1n, also when every degree of
#     more than 50 lines goes by its polynomials (COARSE_TEST_CERT_BIG=50:
#     those of more than 50 lines streamed alone, the rest gathered);
#   - the probdist is the cert's histogram ("0 0" first), and floor(r/2)
#     minus its sum is the number of survivors;
#   - runs 2-9 and 10-16 (from the first's survivors): their poly-ordered
#     certs and their probdists concatenate to the 2-16 run's.
CS=${1:-$(cd "$(dirname "$0")/.." && pwd)/src/build_emul/coarse_sieve}
[ -x "$CS" ] || { echo "no coarse_sieve at $CS (make emul-coarse_sieve in src/)"; exit 2; }
W=$(mktemp -d); cd "$W" || exit 2
fail=0
ck() { if eval "$1"; then echo "PASS  $2"; else echo "FAIL  $2"; fail=1; fi; }
for r in 9689 44497; do
  "$CS" $r 2-16 a --no-checkpoint 2>/dev/null
  "$CS" $r 2-16 b --no-checkpoint --cert-order poly --probdist --no-survivors 2>/dev/null
  COARSE_TEST_CERT_BIG=50 "$CS" $r 2-16 c --no-checkpoint --cert-order poly --no-survivors 2>/dev/null
  LC_ALL=C sort -t ' ' -k2,2n -k3,3 -k1,1n a.found.cert > a.sorted
  ck "cmp -s a.sorted b.found.cert" "r=$r: --cert-order poly == sort -k2,2n -k3,3 -k1,1n ($(wc -l < a.sorted) lines)"
  ck "cmp -s a.sorted c.found.cert" "r=$r: ... also by polynomials, 50 lines a pass (COARSE_TEST_CERT_BIG=50)"
  awk '{c[$2]++} END {print "0 0"; for (d = 2; d <= 16; d++) print d, c[d] + 0}' a.found.cert > a.pd
  ck "cmp -s a.pd b.probdist" "r=$r: --probdist == the cert's histogram"
  ns=$(( r / 2 - $(awk '{t += $2} END {print t}' b.probdist) ))
  ck "[ $ns = $(wc -l < a.survivors.txt) ]" "r=$r: floor(r/2) - sum = the survivors ($ns)"
  "$CS" $r 2-9 p1 --no-checkpoint --cert-order poly --probdist 2>/dev/null
  "$CS" $r 10-16 p2 --no-checkpoint --cert-order poly --probdist --load p1.survivors.txt 2>/dev/null
  ck "cat p1.found.cert p2.found.cert | cmp -s - b.found.cert" "r=$r: certs of 2-9 and 10-16 concatenate to 2-16's"
  ck "cat p1.probdist p2.probdist | cmp -s - b.probdist" "r=$r: their probdists concatenate to 2-16's"
  rm -f a.* b.* c.* p1.* p2.*
done
"$CS" 9689 2-5 x --no-checkpoint --cert-order bogus > /dev/null 2>&1
ck "[ $? = 1 ]" "--cert-order bogus refused"
rm -rf "$W"
[ $fail = 0 ] && echo "probdist_test: all PASS" || echo "probdist_test: FAIL"
exit $fail
