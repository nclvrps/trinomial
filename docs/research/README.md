# Research notes on the trinomials' statistics

Side studies made along the way, from Gord's probdist files (the least
factor's degree of every s, per exponent). They don't change how the
programs run. The interval schedule of round 16 is the one tsfactor uses.

| report | what |
|---|---|
| [REPORT_round16.md](REPORT_round16.md) | The survival law S(k) ≈ C/(k + ½) and the interval schedule. |
| [REPORT_round17.md](REPORT_round17.md) | Where C comes from: Mertens' theorem for polynomials times R = C·e^γ, set by residue classes of small degree. |
| [REPORT_round18.md](REPORT_round18.md) | The exact shares to k = 28; r ≡ ±3 (mod 8) and r = 999999937; **C = 1.7805 ± 0.0002, not 16/9**; R ≈ 3.17 as the expected number of primitive trinomials. |

Rounds 16 and 17's figure for C, 1.7784 ± 0.0005, is superseded by round 18.

**Code:**
- `exact_shares.py` computes the exact shares: `python3 exact_shares.py
  --kmax 28 --exact-to 12`. It needs numpy and a C compiler, and takes ~40 s
  and ~3 GB at k = 28.
- `coarse_sieve --probdist` (coarse_sieve 1.1) writes the counts that the
  reports use.

**Tables:**
- `exact_shares_k28.csv`: S(k), R(k) and C(k) for k ≤ 28.
- `R_anchored.csv`: the data's R(k) by set of exponents.
- The round-16 and round-17 tables, named in those reports.
