#!/usr/bin/env python3
"""exact_shares.py -- the exact share S(k) of trinomials x^r + x^s + 1 over GF(2)
with no irreducible factor of degree <= k (round 18; REPORT_round18.md).

S(k) is the share over a full period of s.  It is the same for every prime r
that divides no 2^d - 1 with d <= k: an irreducible P of degree d whose root c
has order e divides the trinomial exactly when s = r Z (mod e), c^Z = 1 + c (if
1 + c is a power of c; otherwise P divides none), and s -> s/r permutes the
residues.  So S(k) is the density of the s that avoid one residue class per
irreducible of degree <= k: a Chinese-remainder problem over the prime powers
of the 2^d - 1.

  1. A small C program lists, for each degree d, the classes (e, Z) of the
     irreducibles that can divide (one per conjugacy class of roots).
  2. Degree d's classes are marked on Z/(2^d - 1) and summed onto the primes
     q of 2^d - 1 with ord_q(2) <= KMAX/2; the others occur in this degree
     alone (for every k <= KMAX), so summing them out is exact.
  3. For each k, the remaining primes are eliminated one at a time, the one
     whose tables merge into the smallest first (variable elimination).

Output: k, S(k), R(k) = S(k)/S_rand(k), C(k) = R(k) e^-gamma, with
S_rand(k) = prod_{d<=k} (1 - 2^-d)^I(d) the share for random polynomials;
exact fractions too up to --exact-to (Python integers; slow past 24).

Memory and time: degree d needs 2^d bytes for its marks plus 8 2^d bytes of
field tables in the C program; k = 28 takes ~40 s and ~3 GB.  k = 30 needs
~10 GB, and each degree past that doubles both.

Usage: python3 exact_shares.py [--kmax 28] [--exact-to 12] [--csv out.csv]
Needs numpy and a C compiler (cc).  GPL, as the rest of the repository.
"""
import argparse, math, os, subprocess, sys, tempfile
from fractions import Fraction

import numpy as np

C_SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
/* conds d P out: for each irreducible of degree d (root c = a^j, j the least
   rotation of its class, a a root of the primitive P), with e = ord(c): if
   1 + c is a power of c, write (e, Z), c^Z = 1 + c, Z mod e, as two u32. */
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }
static int64_t inv64(int64_t a, int64_t m) {
  int64_t g = m, x = 0, x1 = 1, a1 = a % m;
  if (m == 1) return 0;
  while (a1) { int64_t q = g / a1, t = g - q * a1; g = a1; a1 = t; t = x - q * x1; x = x1; x1 = t; }
  return g == 1 ? (x % m + m) % m : -1;
}
int main(int argc, char **argv) {
  if (argc != 4) return 2;
  int d = atoi(argv[1]); uint64_t P = strtoull(argv[2], 0, 10);
  uint64_t M = (1ull << d) - 1;
  uint32_t *ex = malloc(sizeof(uint32_t) * M), *lg = malloc(sizeof(uint32_t) * (M + 1));
  if (!ex || !lg) { fprintf(stderr, "out of memory at d=%d\n", d); return 1; }
  uint64_t v = 1;
  for (uint64_t i = 0; i < M; i++) { ex[i] = (uint32_t)v; lg[v] = (uint32_t)i; v <<= 1; if (v >> d) v ^= P; }
  FILE *f = fopen(argv[3], "wb");
  if (!f) return 1;
  int divs[64], nd = 0;
  for (int i = 1; i < d; i++) if (d % i == 0) divs[nd++] = i;
  for (uint64_t j = 1; j < M; j++) {
    uint64_t y = j; int least = 1;
    for (int i = 1; i < d; i++) { y = ((y << 1) | (y >> (d - 1))) & M; if (y < j) { least = 0; break; } }
    if (!least) continue;
    int full = 1;                      /* degree exactly d */
    for (int k = 0; k < nd; k++) if ((unsigned __int128)j * ((1ull << divs[k]) - 1) % M == 0) { full = 0; break; }
    if (!full) continue;
    uint64_t g = gcd64(j, M), e = M / g, L = lg[ex[j] ^ 1];
    if (L % g) continue;               /* 1 + c is not a power of c */
    int64_t iv = inv64((int64_t)((j / g) % e), (int64_t)e);
    uint64_t Z = (uint64_t)((unsigned __int128)(L / g % e) * (uint64_t)iv % e);
    uint32_t rec[2] = {(uint32_t)e, (uint32_t)Z};
    fwrite(rec, sizeof rec, 1, f);
  }
  return fclose(f) ? 1 : 0;
}
'''

GAMMA = 0.5772156649015329


def factorize(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def mobius(n):
    f = factorize(n)
    return 0 if any(v > 1 for v in f.values()) else (-1) ** len(f)


def clmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pmod(a, P):
    dp = P.bit_length() - 1
    while a.bit_length() - 1 >= dp:
        a ^= P << (a.bit_length() - 1 - dp)
    return a


def powmod(x, e, P):
    r, b = 1, x
    while e:
        if e & 1:
            r = pmod(clmul(r, b), P)
        b = pmod(clmul(b, b), P)
        e >>= 1
    return r


def primitive_poly(d, fac):
    M = 2 ** d - 1
    for low in range(1, 2 ** d, 2):
        P = (1 << d) | low
        if powmod(2, M, P) == 1 and all(powmod(2, M // q, P) != 1 for q in fac):
            return P
    raise ValueError(d)


def tables(kmax, workdir, verbose):
    """Per degree d <= kmax: (axes [(q, q^v)], integer counts of the allowed
    s per residue on those axes, the number of residues summed per entry)."""
    exe = os.path.join(workdir, "conds")
    src = exe + ".c"
    with open(src, "w") as fh:
        fh.write(C_SRC)
    subprocess.run(["cc", "-O3", "-o", exe, src], check=True)
    fac = {d: factorize(2 ** d - 1) for d in range(1, kmax + 1)}
    ordq = {}
    for d in range(2, kmax + 1):
        for q in fac[d]:
            ordq.setdefault(q, d)
    stored = {}
    for d in range(2, kmax + 1):
        M = 2 ** d - 1
        out = os.path.join(workdir, f"c{d}.bin")
        subprocess.run([exe, str(d), str(primitive_poly(d, fac[d])), out], check=True)
        rec = np.fromfile(out, dtype=np.uint32).reshape(-1, 2).astype(np.int64)
        os.remove(out)
        f = np.ones(M, dtype=bool)
        for e in np.unique(rec[:, 0]):
            f.reshape(M // int(e), int(e))[:, rec[rec[:, 0] == e, 1]] = False
        axes = [(q, q ** v) for q, v in sorted(fac[d].items()) if ordq[q] <= kmax // 2]
        size = math.prod(m for _, m in axes) if axes else 1
        acc = np.zeros(size, dtype=np.int64)
        CH = 1 << 24
        for x0 in range(0, M, CH):
            x = np.arange(x0, min(M, x0 + CH), dtype=np.int64)
            idx = np.zeros(len(x), dtype=np.int64)
            st = 1
            for q, m in reversed(axes):
                idx += (x % m) * st
                st *= m
            acc += np.bincount(idx, weights=f[x0:x0 + len(x)], minlength=size).astype(np.int64)
        stored[d] = (axes, acc.reshape([m for _, m in axes]) if axes else acc, M // size)
        if verbose:
            print(f"# d={d}: {len(rec)} classes", file=sys.stderr, flush=True)
    return stored


def share(stored, k, exact):
    G = {}
    for d in range(2, k + 1):
        for q, m in stored[d][0]:
            G[q] = max(G.get(q, 1), m)
    num, den, scal = 1, 1, 1.0
    factors = []
    for d in range(2, k + 1):
        axes, A, D = stored[d]
        if not axes:
            if exact:
                num *= int(A[0])
                den *= D
            else:
                scal *= A[0] / D
            continue
        B = A if exact else A / D
        if exact:
            den *= D
        for i, (q, m) in enumerate(axes):      # tile up to the largest power of q
            if m != G[q]:
                B = np.take(B, np.arange(G[q]) % m, axis=i)
        factors.append(([q for q, _ in axes], B))
    while factors:
        def merged(q):
            return sorted(set().union(*[set(f[0]) for f in factors if q in f[0]]))
        q = min(sorted({q for f in factors for q in f[0]}),
                key=lambda p: math.prod(G[x] for x in merged(p)))
        mine = [f for f in factors if q in f[0]]
        rest = [f for f in factors if q not in f[0]]
        scope = merged(q)
        big = exact and math.prod(int(np.max(A)) for _, A in mine) * G[q] >= 2 ** 62
        prod = None
        for qs, A in mine:
            shape = [G[p] if p in qs else 1 for p in scope]
            order = [qs.index(p) for p in scope if p in qs]
            Ab = np.transpose(A, order).reshape(shape)
            if big and Ab.dtype != object:
                Ab = Ab.astype(object)
            prod = Ab if prod is None else prod * Ab
        if exact:
            newA = prod.sum(axis=scope.index(q))
            den *= G[q]
        else:
            newA = prod.mean(axis=scope.index(q))
        rest_q = [p for p in scope if p != q]
        if rest_q:
            factors = rest + [(rest_q, newA)]
        else:
            factors = rest
            if exact:
                num *= int(newA)
            else:
                scal *= float(newA)
    return Fraction(num, den) if exact else scal


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--kmax", type=int, default=28)
    ap.add_argument("--exact-to", type=int, default=12)
    ap.add_argument("--csv", default=None)
    ap.add_argument("-v", action="store_true", help="progress on stderr")
    a = ap.parse_args()
    if not 2 <= a.kmax <= 32:
        sys.exit("--kmax: 2..32")
    I = {d: sum(mobius(j) * 2 ** (d // j) for j in range(1, d + 1) if d % j == 0) // d
         for d in range(1, a.kmax + 1)}
    lnSr = np.cumsum([0.0] + [I[d] * math.log1p(-2.0 ** -d) for d in range(1, a.kmax + 1)])
    with tempfile.TemporaryDirectory() as w:
        stored = tables(a.kmax, w, a.v)
    rows = ["k,S,R,C,S_exact"]
    print(f"{'k':>3} {'S(k)':>18} {'R(k)':>10} {'C(k)':>10}  exact")
    for k in range(1, a.kmax + 1):
        s = 1.0 if k == 1 else share(stored, k, False)
        ex = Fraction(1) if k == 1 else (share(stored, k, True) if k <= a.exact_to else None)
        R = s / math.exp(lnSr[k])
        exs = f"{ex.numerator}/{ex.denominator}" if ex is not None else ""
        print(f"{k:>3} {s:18.15f} {R:10.7f} {R * math.exp(-GAMMA):10.7f}  {exs}", flush=True)
        rows.append(f"{k},{s!r},{R!r},{R * math.exp(-GAMMA)!r},{exs}")
    if a.csv:
        with open(a.csv, "w") as fh:
            fh.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
