# Where the survival constant C comes from (round 17)

> **Note (round 18):** R does not settle at k ~ 24: it rises to 3.1712 ± 0.0003 by k = 40 and stays
> there, so C = 1.7805 ± 0.0002, not 16/9; and the exact local product to d ~ 30 would not have
> settled it alone ([REPORT_round18.md](REPORT_round18.md), §§2-3).

Data: Gord's probdist files (ten Mersenne exponents r = 3,021,377 .. 74,207,281, every s < r/2,
170,414,730 trinomials), as in round 16.  Tables: `survival_vs_random.csv`, `expected_factors_per_degree.csv`.

![Trinomials against random polynomials](survival_vs_random.png)

(a) The share of trinomials with no factor of degree <= k, divided by the same share for random polynomials
over GF(2); orange points are exact (all s), the line is the data with its 95% band, the dashed level is
C e^gamma from round 16's fit.  (b) The expected number of irreducible factors of degree d of a trinomial,
divided by the same for a random polynomial, for d = 2..20; orange where every root is primitive
(2^d - 1 prime).

## 1. The (k + 1/2) is the law of random polynomials

For a random polynomial of large degree, S_rand(k) = prod over d <= k of (1 - 2^-d)^(I_d), I_d the number of
irreducibles of degree d.  From prod_P (1 - u^deg P)^-1 = 1/(1 - 2u), -log S_rand(k) = H_k + O(k 2^(-k/2)),
H_k the harmonic number, so

    S_rand(k) = e^-gamma / (k + 1/2) * (1 - 1/(24 (k + 1/2)^2) + ...)

-- Mertens' theorem for polynomials.  Computed exactly, (k + 1/2) S_rand(k) agrees with that to seven digits
from k = 32 on (0.5614371 at k = 32, against 0.5614373 from the formula; e^-gamma = 0.5614595).  Its hazard, 1 - (1 - 2^-d)^(I_d),
is 1 - e^(-1/d) up to O(2^(-d/2)): round 16's mid-range shape and 1/(d + 1/2) asymptote are this law.

## 2. Trinomials: the same law, times a constant

R(k) = S_tri(k) / S_rand(k) settles from k ~ 24 at **R = C e^gamma = 3.1674 +- 0.0009**, so

    C = e^-gamma R,    S_tri(k) = C / (k + 1/2)  for k >~ 24.

R is set by the small degrees.  An irreducible P whose root b has order e divides x^r + x^s + 1 exactly
when s = t_P (mod e), where b^t_P = 1 + b^r -- provided 1 + b^r is a power of b; otherwise P never divides
any of them.

* From these residue classes the exact share over all s, for k = 1..8, is 1, 2/3, 10/21, 8/21, 200/651, 520/1953, 56680/248031, 28340/136017 --
  the same for all ten r.  R(k) = 4.0000, 3.5556, 3.3171, 3.2206, 3.1423, 3.1380, 3.1016, 3.1803.  Trinomials are never
  divisible by x or x + 1 (R(1) = 4), x^2 + x + 1 divides a third of them instead of a quarter (32/9), and so on.
* When 2^d - 1 is prime every root is primitive, and degree d gives slightly more factors than for random
  polynomials.  When it is composite, many irreducibles can never divide: x^4 + x^3 + x^2 + x + 1, 12 of the
  30 of degree 8, 22,885 of the 52,377 of degree 20; degree d then mostly gives fewer
  factors (panel b), less so as d grows (-4% at d = 20).
* Sieving every s < r/2 with these classes for its smallest factor of degree <= 20 reproduces the probdist counts
  of all ten exponents exactly (170 million trinomials, no difference): the local picture is complete, and the
  probdist files agree with it.
* The expected number of factors of each degree d <= 20 is the same for all ten r (r only permutes the roots of
  each order), and the survival from k = 8 to K = 24, 64, 256, 4096 is consistent across r (chi-squared
  p = 0.16-0.93).  Nothing suggests that C depends on r.

## 3. Is C = 16/9?

16/9 would mean R = 16 e^gamma / 9 = 3.1664, 1.2 standard errors from the estimate.  Nothing in
the structure points to it: C is e^-gamma times a product of local factors, and e^-gamma does not cancel.  If the
estimate stayed where it is, telling 1.7784 from 1.7778 at three standard errors would take about 6 times
the data; an exact evaluation of the local product up to d ~ 30 would settle it too.

For the search itself nothing changes: the schedule assumes a hazard of 1/k, and that is right.
