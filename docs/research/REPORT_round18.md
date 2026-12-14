# The exact shares to degree 28, your new data, and C (round 18)

Data:
- Your probdist files, 786,135,918 trinomials in all:
  - the ten r ≡ ±1 (mod 8) exponents of round 16 (170.4 million);
  - the five r ≡ ±3 (mod 8) exponents of this round (115.7 million, degrees to 44-48);
  - r = 999999937 (500.0 million, degrees to 40).
- The exact shares are computed here.

Tables:
- `exact_shares_k28.csv` (the sequence);
- `R_anchored.csv` (the data's R(k), by set of exponents).

## 1. The sequence extended: k = 1 to 28

S(k) is the share of s for which x^r + x^s + 1 has no factor of degree ≤ k. The share is taken over a full period of s, and it is the same for every prime r that divides no 2^d − 1 with d ≤ k. This holds for any large prime r, Mersenne exponent or not.

**Why one sequence serves every r.** An irreducible P of degree d, with a root c of order e, divides the trinomial exactly when s ≡ r·Z (mod e), where c^Z = 1 + c (if 1 + c is a power of c at all; otherwise P divides none). Replacing s by s/r (mod e) permutes the residues and gives the same density for every r. Round 17 had the first eight values.

**How it is computed.** S(k) is the density of the s that avoid one residue class per irreducible of degree ≤ k: a Chinese-remainder problem over the prime powers of the 2^d − 1.
- Degree d's classes involve only the primes of 2^d − 1.
- A prime whose order of 2 exceeds k/2 occurs in one degree only, so it is summed out within that degree.
- The other primes are eliminated one at a time, cheapest first: 3, 5, 7, 11, 13, 17, 23, 31, 73, 89 and 127 at k = 24, plus 43 and 8191 at k = 28.
- The largest table along the way has 7.3 million entries (27·25·49·13·17 at k = 24).
- A C program lists the classes of each degree (5.8 million at d = 28). Everything to k = 28 takes 40 s on two cores.
- Exact fractions to k = 24 agree with the floating-point values to 12 digits.

**The sequence:**

| k | S(k) | R(k) = S(k)/S_rand(k) |
|---|---|---|
| 1 | 1 | 4.0000 |
| 2 | 2/3 | 3.5556 |
| 3 | 10/21 | 3.3171 |
| 4 | 8/21 | 3.2206 |
| 5 | 200/651 | 3.1423 |
| 6 | 520/1953 | 3.1380 |
| 7 | 56680/248031 | 3.1016 |
| 8 | 28340/136017 | 3.1803 |
| 9 | 603860/3309747 | 3.1070 |
| 10 | 10024076/60678695 | 3.0990 |
| 11 | 18755046196/124209288665 | 3.1019 |
| 12 | 1006611089516/7150906190285 | 3.1383 |
| 16 | 0.106933012926 | 3.1437 |
| 20 | 0.086703498818 | 3.1662 |
| 24 | 0.072595607196 | 3.1681 |
| 25 | 0.069757578486 | 3.1684 |
| 26 | 0.067126531106 | 3.1685 |
| 27 | 0.064691735236 | 3.1688 |
| 28 | 0.062443192534 | 3.1698 |

- Every k is in the CSV.
- The fractions grow fast: S(24)'s numerator has 50 digits and its denominator 51.
- S_rand(k) = ∏_{d≤k} (1 − 2^−d)^I(d) is the share for random polynomials.

**Checks against your counts.**
- The same classes, applied to each exponent's own range 1 ≤ s ≤ floor(r/2), reproduce every count in all 16 probdist files for every degree ≤ 24. That includes the five new exponents and r = 999999937.
- The counts also agree with the exact shares, |z| ≤ 1.2 at every k ≤ 24.

## 2. "Exact to d ~ 30 would settle it": what that meant, and what happened

Round 16's law, S(k) ≈ C/(k + ½), is Mertens' theorem for random polynomials, S_rand(k) ≈ e^−γ/(k + ½), times R = C·e^γ. So C = e^−γ · lim R(k).

R(k) is a product of one factor per degree: R(k) = ∏_{d≤k} f(d). Here f(d) is the chance that a trinomial with no factor below d also has none of degree d, divided by the same chance for a random polynomial. This product is "the local product".
- It is exactly computable degree by degree, as above.
- If the factors beyond some degree were all within ~10^−5 of 1, the exact product up to that degree would give C to 4 digits. That is what I meant in round 17.

It does not settle quickly, because each degree moves R by an amount that shrinks only like 2^(−d/2) (figure, b). The moves are largest where 2^d − 1 has many divisors (d = 12, 16, 18, 20, 24, 28): the subgroups of GF(2^d)* of large index are where trinomials depart from random polynomials. And from d = 14 on, the moves are mostly upward: trinomials have slightly fewer factors of those degrees than random polynomials.

So R still rises after k = 24: by 0.12% from k = 20 to 28 (exact), and by another 0.042% from 28 to 40 (data). That is ten times the 0.03% that separated 16/9 from round 16's estimate. Exact values to 30 would not have settled it alone. Exact values to 28 plus your data from 28 to 55 do.

![R(k) for trinomials, exact to k = 28 and from the data to 55](survival_ratio_exact.png)

*(a) R(k), the share of trinomials with no factor of degree ≤ k divided by the share of random polynomials. Exact to k = 28. From k = 28 to 55 it comes from the data: the exact S(28) times the pooled share of the survivors at 28 that survive to k, over the exponents whose files reach k (16 to k = 40, 15 at 44, 11 at 48, 10 at 55), ±1 binomial standard error. The dashed line is R for C = 16/9. (b) The change of R at each degree d (exact), filled where trinomials have fewer degree-d factors than random polynomials. The dotted line is the heuristic scale sqrt(6τ(2^d − 1)/d)·2^(−d/2), τ the number of divisors.*

## 3. Where C stands: 1.7805, not 16/9

The data's R(k), anchored on the exact S(28), pooled over the exponents that reach k:

| k | R(k) | exponents |
|---|---|---|
| 30 | 3.17012 ± 0.00012 | 16 |
| 32 | 3.17059 ± 0.00017 | 16 |
| 36 | 3.17083 ± 0.00024 | 16 |
| 40 | 3.17116 ± 0.00029 | 16 |
| 44 | 3.17147 ± 0.00056 | 15 |
| 48 | 3.17057 ± 0.00073 | 11 |
| 52 | 3.17095 ± 0.00089 | 10 |
| 55 | 3.17083 ± 0.00095 | 10 |

**The anchoring holds up.**
- Anchored at the exact S(24) instead, the data give R(25)-R(28) within one standard error of the exact values (R(28): 3.1696 ± 0.0002 against 3.16982).
- The 16 exponents agree with each other: χ² = 9.4 on 15 degrees of freedom (p = 0.85) for the survival from 24 to 40, and 12.4 on 14 (p = 0.57) from 24 to 44.

**R is flat from about k = 36 on, at 3.171.**
- The heuristic scale of the moves beyond 40 sums to 0.0006% over d = 41-55.
- The data from 40 to 55 change R by −0.01% ± 0.03%.

So C = e^−γ · R(40) = **1.7805 ± 0.0002**.

**16/9 = 1.7778 (R = 3.16635) lies 16 standard errors below R(40)**, and R would have to fall by 0.15% beyond k = 40 to reach it, where it moves by thousandths of a percent.

Round 16's 1.7784 ± 0.0005 came from fitting one C to degrees 24-4096 as if the law held exactly from k = 24. In fact R still rises by 0.1% between 24 and 40, and the fit's error bar did not include that.

## 4. Your new exponents: r ≡ ±3 (mod 8), and r = 999999937

**r ≡ ±3 (mod 8): the same statistics.**
- For these r, Swan's theorem gives every trinomial with 2 < s < r − 2 an even number of irreducible factors, so none is irreducible.
- That does not touch the small factors:
  - degree by degree they depend on r only through the permutation s → s/r;
  - in the random model, the parity of the number of large factors is independent of the small ones (the bias is exponentially small in r).
- The data agree:
  - against the exact shares, the five pooled have |z| ≤ 0.6 at every k from 9 to 24;
  - against the other exponents, they have z = +1.5 for the survival from 24 to 40 and +0.6 from 24 to 44.

**r = 999999937** gives R(40) = 3.1705 ± 0.0004 on its own (anchored at 24), z = −0.8 against the rest. Half a billion trinomials make it the largest single contributor.

## 5. A check: C predicts the number of primitive trinomials

This is the estimate of coarse_sieve's handoff, §4 (≈ 3.2 for r = 136279841), now with the settled R.

For r ≡ ±1 (mod 8), Swan's theorem gives every trinomial with 2 < s < r − 2 an odd number of irreducible factors.
- **The heuristic:** beyond the coarse sieve's depth, factor degrees behave as for a random polynomial with no small factor, conditioned on that parity.
- **The step:** conditioning on an odd number of factors doubles the chance of being irreducible.
- **The result:** P(irreducible) ≈ 2R/r, so the expected number of irreducible (for a Mersenne exponent, primitive) trinomials with s ≤ r/2 is R ≈ 3.17 per exponent.

The comparison:
- Brent's CNT 2016 talk reports a "heuristic Poisson distribution... with mean µ ≈ 3" for prime r ≡ ±1 (mod 8) up to 1000.
- Your ten files (the "0 N" lines) hold 25 primitive trinomials, the counts in Brent's table, against 31.7 expected: P(X ≤ 25) = 0.13.
- So the constant also explains Brent's empirical mean.

## 6. What a GPU could add (plan, not run)

**Statistics: coarse_sieve 1.1 `--probdist --no-cert --no-survivors`.**
- Any large prime r works; the work per degree does not depend on r, so the largest r that fits gives the most trinomials. On an 8 GB card that is r ≈ 10^9: 5 × 10^8 trinomials per run.
- The estimates below scale from round 16's table of time per degree on your card: degrees ≤ 45 take ~15 min in all, 46-48 another ~75 min.
- One run to degree 45 measures R(45) to about ±0.0004 (anchored at 28). Ten runs, about 2.5 hours, would give ±0.00014. A run to degree 48 takes ~1.5 h instead of 15 min.
- Two changes would multiply the throughput by ~8 for such runs. Neither is done.
  - Keep one byte per s (the least degree) instead of the 8-byte key when only `--probdist` is wanted. That needs a second best[] path and 64-bit s for r > 2^32.
  - Mark several exponents in one pass: the Zech log of a class does not depend on r, only the final s = r·Z/u (mod e) does.

**Exact shares to k ≈ 34.**
- The per-degree classes are exactly what coarse_sieve's class loop computes.
- A degree-d bitmap of the forbidden residues takes 2^d bits (2 GB at d = 34, 4 GB at 35), summed onto the small primes on the GPU. The CPU elimination stays small.
- This would leave only the data's part from 34 to ~45.

**Is it worth it?** The question that motivated it, 16/9, is settled above.
- What remains is the fourth digit of C, and why trinomials have fewer factors of composite degrees than random polynomials (§2).
- That second question looks more interesting than the digits. It is about the cyclotomic numbers of the large-index subgroups of GF(2^d)*, which the per-degree counts in the C program could tabulate on the CPU up to d ≈ 30.

Sources:
- [R. P. Brent, *The Great Trinomial Hunt: an Update* (CNT 2016 slides)](https://maths-people.anu.edu.au/brent/pd/trinom_CNT_16.pdf): the Poisson mean µ ≈ 3, the counts of primitive trinomials.
- [R. P. Brent and P. Zimmermann, *The Great Trinomial Hunt* (Notices AMS 2011; arXiv:1005.1967)](https://arxiv.org/abs/1005.1967): Swan's theorem as used here.
