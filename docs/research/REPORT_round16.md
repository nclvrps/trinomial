# The survival law and the interval schedule (round 16)

> **Note (round 18):** the estimate C = 1.7784 ± 0.0005 below assumed the law exact from k = 24.
> With the exact shares to k = 28 and the data of 16 exponents, C = 1.7805 ± 0.0002, so C is not
> 16/9 ([REPORT_round18.md](REPORT_round18.md), §3).  The interval schedule below is unaffected.

## 1. One formula for the mid-range and the tail

Data: Gord's probdist files, the smallest-factor degree of every s for the ten Mersenne
exponents r >= 3,021,377 (r = +-1 mod 8), pooled: 170,414,730 trinomials (`survival_pooled.csv`).

![Survival scaled by k](survival_law.png)

S(k), the fraction with no factor of degree <= k, times (k + 1/2) is flat from k ~ 24 on
(1.7791 at k = 24, 1.7797 at 128, 1.7789 at 4096), while
k S(k) still climbs (1.7428, 1.7728, 1.7787).  So

    S(k) = C / (k + 1/2),     p(d) = S(d-1) - S(d) = C / (d^2 - 1/4),     hazard p(d)/S(d-1) = 1/(d + 1/2)

with C = 1.7784 +- 0.0005 (maximum likelihood over d = 24..4096, 12,822,336 factors;
`C_fits.csv`).  16/9 = 1.7778 lies within about one standard error.  The hazard 1/(d + 1/2) equals
1 - e^(-1/d) to O(1/d^3), so the coarse sieve's mid-range shape and the (16/9)/d^2 tail are one law.
Binned over d = 32..65535 every model above fits within noise (`formula_gof.csv`).

Below d ~ 24 no smooth formula fits: the hazard swings with the arithmetic of GF(2^d)
(`small_degree_hazard.csv`: h(d)(d + 1/2) = 0.750 at d = 8,
1.181 at d = 9, 0.847 at d = 12).
Exact: p(2) = 1/3, p(3) = 4/21, p(4) = 2/21.

## 2. The interval widths

![Interval widths in the two logs](schedule_widths.png)

The caption: each point is one gcd interval of the production run named; dashed lines are
sqrt(2 G k) with each run's G (gcd seconds / seconds per degree).

* s = 16649250 (round-14 binary, --sched opt): 91 intervals; after the first, width /
  sqrt(2 G k) has median 0.993 (range 0.928-1.049); q rose by
  a median 49 per interval, = G/m.  This is Young's optimal checkpoint interval
  with hazard 1/k: q linear in the interval count, widths like sqrt(k).
* s = 12338357 (an older binary): its interval starts satisfy the round-6 recurrence
  k_(j+1) = k_j^2 / k_(j-1) - G with G ~ 4285 throughout; widths grow geometrically (width/k -> 0.445).
* Expected scanning per survivor from k = 262 (`schedule_costs.csv`): the old intervals cost
  2.1% more than the DP at
  the same G; a DP solved with G off by 2x either way, 1.6-1.7% more.

Files: survival_law.png, schedule_widths.png, and the CSV tables named above.
