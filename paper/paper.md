---
title: "Patterns in the Primes up to $2^{32}$: Races, Gaps, $k$-Tuples, and a Sieved Random Model for Consecutive-Prime Residues"
author: "Aarnav Ravi"
date: "November 2026"
---

## Abstract

We computed all 203,280,221 primes below $2^{32}$ ≈ 4.29 × $10^{9}$ and used them to test seven classical predictions about how primes are distributed. Six of the seven matched to high precision. The prime-pair conjecture of Hardy and Littlewood held to within 0.05% for every even shift from 2 to 120. Twin primes matched to within 0.0001% at $2^{32}$, and Goldbach representation counts matched to within about 1%. The Chebyshev bias, the gap spectrum and the record gaps all fell where established theory places them.

The seventh pattern is the bias in consecutive primes found by Lemke Oliver and Soundararajan (2016). Primes avoid repeating their last digit: a prime ending in 1 is followed by another prime ending in 1 only 18.8% of the time, against 25% for no bias. Their two-term asymptotic formula predicts the direction of the bias correctly, but it overstates the repeat rate at heights we can reach, by 0.006--0.008.

Our original contribution is an exact analysis of a *wheel random model*. Take the integers coprime to a modulus W, then keep each one independently with probability ρ = (W/φ(W))/ln x. We prove a closed-form transition law for consecutive survivors (Theorems 1--2). We show that the first-order diagonal coefficient −(φ(q)−1)/(2φ(q)) is the same for every wheel W (Theorem 2). We also show that the model reproduces truncated Hardy--Littlewood singular series exactly (Theorem 3), and we prove a reflection symmetry and a two-class balance law (Propositions 4--5).

Against the data, the model with W = 19# = 9,699,690 reproduces the full mod-3 transition matrix near 4 × $10^{9}$ to within sampling noise (largest error 4.5 × $10^{-5}$, or 0.5 standard deviations). It reproduces the mod-10 matrix to within 5 × $10^{-4}$. We state three conjectures: on the accuracy of sieved wheel models, on how the optimal sieving level grows, and on the size of the smallest prime in a Goldbach partition. All code, data and figures can be reproduced with one command.

## 1 Introduction {#1-introduction}

Primes are rigid and random at once. Every prime above 3 is 1 or 5 more than a multiple of 6, and no three consecutive odd numbers above 3, 5, 7 can all be prime. Yet the questions *which* numbers are prime and *how far apart* they are look statistically random. Much of analytic number theory is about how these two facts fit together. This project studies that fit with computation: we generate every prime below $2^{32}$ and ask where simple probabilistic models succeed, where they fail, and whether a better model can be both exactly solvable and accurate.

### 1.1 Research questions {#11-research-questions}

1.  **Counting.** How closely do Gauss\'s li(x) and Riemann\'s R(x) track π(x), the number of primes up to x, and is the error consistent with the Riemann Hypothesis?

2.  **Races and gaps.** How strong is Chebyshev\'s bias toward primes ≡ 3 (mod 4)? Do gap sizes follow the exponential law of Cramér\'s model, and where do they depart from it?

3.  **Constellations.** Do counts of prime pairs (p, p + h), Goldbach representations and prime values of quadratics match the Hardy--Littlewood and Bateman--Horn conjectures?

4.  **Consecutive residues.** How biased is the residue of the next prime, given the residue of the current one? How well does the Lemke Oliver--Soundararajan formula describe that bias at accessible heights?

5.  **Modelling.** Is there a random model simple enough to solve exactly, yet accurate enough to reproduce the consecutive-residue data?

### 1.2 Contributions {#12-contributions}

Questions 1--4 are tests of established results; our numbers are new only in that we computed them ourselves and checked them against known values. Question 5 is where we claim originality:

-   **Exact theory of the wheel model** (§9). A closed form for the transition matrix of consecutive \"model primes\" modulo q, for any wheel modulus W divisible by q (formula (2), Theorem 1). A proof that the first-order diagonal coefficient is the same for every wheel (Theorem 2). A proof that the model reproduces truncated Hardy--Littlewood singular series exactly (Theorem 3). A reflection symmetry (Proposition 4). An unconditional balance law for two-class moduli that also holds for the real primes (Proposition 5). A proof that no fixed wheel can match the Lemke Oliver--Soundararajan asymptotics (Proposition 6).

-   **A quantitative test** (§10) of the model against 2 × $10^{8}$ consecutive-prime transitions for seven moduli. As the sieving level rises, the error falls by two to three orders of magnitude. For q = 3 it reaches sampling noise.

-   **Three conjectures** (§§10--11): on the accuracy of sieved wheel models, on how the best sieving level grows, and a heuristic limit for the smallest prime in a Goldbach partition.

-   **Reproducible software** (Appendix): a documented Python package, primelab, that regenerates every number and figure in this paper with one command.

The nearest prior work is Holt\'s deterministic analysis of gap populations across the stages of Eratosthenes\' sieve, which also links the Lemke Oliver--Soundararajan bias to sieving (Holt 2016, 2024). Our model is probabilistic rather than deterministic, and our closed forms, universality theorem and fit statistics are, as far as we know, not in the sources we consulted. We make no claim beyond that.

## 2 Background: established results {#2-background-established-results}

Each experiment below is compared with one of the following results or conjectures. Throughout, p denotes a prime, p_n the n-th prime, g_n = p\_(n+1) − p_n the n-th gap, φ Euler\'s totient, and γ ≈ 0.5772 the Euler--Mascheroni constant.

**Prime Number Theorem (Hadamard; de la Vallée Poussin, 1896).** π(x) \~ li(x), where

$$
\operatorname{li}(x)=\int_0^x \frac{dt}{\ln t},\qquad R(x)=\sum_{n\ge 1}\frac{\mu(n)}{n}\operatorname{li}\!\left(x^{1/n}\right).
$$

Riemann\'s R(x) corrects li(x) for prime powers. If the Riemann Hypothesis (RH) holds, Schoenfeld (1976) showed \|π(x) − li(x)\| \< √x ln x / (8π) for x ≥ 2657.

**Explicit formula (Riemann, von Mangoldt).** For the Chebyshev function ψ(x) = Σ\_(p\^k ≤ x) ln p and x not a prime power,

$$
\psi(x)=x-\sum_{\rho}\frac{x^{\rho}}{\rho}-\ln 2\pi-\tfrac12\ln\!\left(1-x^{-2}\right),
$$

where ρ runs over the nontrivial zeros of the Riemann zeta function.

**Dirichlet\'s theorem and Chebyshev\'s bias.** Primes are equidistributed among the φ(q) reduced residues mod q. Even so, Chebyshev noticed in 1853 that primes ≡ 3 (mod 4) usually lead primes ≡ 1. Assuming the Generalized Riemann Hypothesis and a linear-independence hypothesis on zeros, Rubinstein and Sarnak (1994) proved that the set of x where π(x;4,3) \> π(x;4,1) has logarithmic density about 0.9959, and that δ(3;2,1) ≈ 0.9990.

**Cramér\'s model (1936).** Treat each n as \"prime\" independently with probability 1/ln n. Gaps are then about exponential with mean ln p, and the largest gap below x is about (ln x)$^{2}$. Granville (1995) observed that Cramér\'s model ignores divisibility by small primes. He argued that record gaps should reach at least 2e\^−γ (ln x)$^{2}$ ≈ 1.12 (ln x)$^{2}$ infinitely often.

**Hardy--Littlewood prime-pair conjecture (1923).** For even h, the number of p ≤ x with p + h also prime satisfies

$$
\pi_h(x)\sim\mathfrak S(h)\int_2^x\frac{dt}{\ln t\,\ln(t+h)},\qquad \mathfrak S(h)=2C_2\prod_{p\mid h,\;p>2}\frac{p-1}{p-2},\qquad C_2=\prod_{p>2}\Bigl(1-\frac{1}{(p-1)^2}\Bigr)\approx 0.6601618.
$$

The same singular series governs Goldbach representations: the number r(N) of ordered pairs of primes summing to an even N is conjectured to be $\mathfrak{S}$(N) ∫\_2\^(N−2) dt / (ln t · ln(N − t)). Gallagher (1976) showed that the full k-tuple conjecture implies Poisson statistics for the number of primes in short intervals.

**Bateman--Horn conjecture (1962).** For an irreducible polynomial f with no fixed prime divisor, the number of n ≤ N with f(n) prime is about C_f ∫ dt / ln f(t), where C_f = ∏\_p (1 − w_f(p)/p)/(1 − 1/p) and w_f(p) is the number of roots of f mod p.

**Lemke Oliver--Soundararajan conjecture (2016).** Let π(x; q, (a, b)) count p_n ≤ x with p_n ≡ a and p\_(n+1) ≡ b (mod q). From the Hardy--Littlewood conjectures, Lemke Oliver and Soundararajan derived a heuristic whose diagonal case reads

$$
\pi(x;q,(a,a))=\frac{\operatorname{li}(x)}{\varphi(q)^2}\left(1-\frac{\varphi(q)-1}{2}\,\frac{\ln\ln x}{\ln x}+\frac{c_2(q)}{\ln x}+O\!\left(\frac{1}{(\ln x)^{7/4}}\right)\right),
$$

with c_2(q) = ½ \[φ(q) ln(q/2π) + ln 2π − φ(q) Σ\_(p\|q) ln p/(p−1)\]. Each off-diagonal pair gains +½ · ln ln x / ln x on average. Repeats are therefore suppressed by a term that decays only like ln ln x / ln x. They also conjecture that π(x;q,(a,b)) and π(x;q,(−b,−a)) differ by O(x\^(1/2+ε)). Holt (2016, 2024) reached a compatible picture deterministically, by tracking how populations of gaps evolve as Eratosthenes\' sieve proceeds.

## 3 Data and methods {#3-data-and-methods}

The dataset is the complete list of the 203,280,221 primes below $2^{32}$ = 4,294,967,296. It was generated in about 25 seconds on a 2-core, 8 GB cloud machine, and every statistic in this paper is computed from it.

**Sieve.** We used a segmented Sieve of Eratosthenes that stores only odd numbers, $2^{24}$ per segment, written in NumPy. The 6,542 sieving primes up to $2^{16}$ cross off odd multiples starting at p\^2 in each segment. Primes are stored as 32-bit unsigned integers (813 MB). For fast membership tests, a bit-packed table holds one bit per odd integer, 256 MiB in total, and answers about $10^{8}$ vectorised queries per second.

**Verification.** The sieve agrees with an independent simple sieve on every n ≤ $10^{7}$. It reproduces the published counts π(10\^k) for k = 1, ..., 9 and π($2^{32}$) = 203,280,221. It reproduces the published list of maximal prime gaps below $2^{32}$, ending 282, 288, 292, 320, 336. It finds the known first reversal of the mod-4 race at x = 26,861. Its record minimal Goldbach primes match the published sequence.

**Statistical conventions.** Local statistics are computed in 25 logarithmically spaced windows between $10^{5}$ and $2^{32}$ (each window is about 1.8 times wider than the last). In a window with N_a primes in class a, an empirical transition frequency T has binomial standard error √(T(1 − T)/N_a). We report model-versus-data discrepancies both as absolute errors and as z-scores, meaning the error divided by that standard error. In the top window \[2.80 × $10^{9}$, $2^{32}$\] there are 6.8 × $10^{7}$ primes and the standard error is about 9 × $10^{-5}$ per entry. Error terms are compared on the natural scale √x / ln x suggested by the explicit formula.

**Model computations.** Exact wheel-model matrices (§9) are computed from formula (2). The cross-correlations M_k are computed for all k at once with fast Fourier transforms, so wheels with up to 3.6 × $10^{7}$ candidates per period are feasible. The closed form was also checked independently by Monte Carlo simulation of the model (§10).

**Reproducibility.** `python run_all.py && python figures.py` regenerates every result in about 15 minutes. Results are stored as JSON and every figure is drawn from those files (Appendix).

## 4 Prime counting and the size of the error term {#4-prime-counting-and-the-size-of-the-error-term}

Riemann\'s R(x) is the better approximation by a wide margin. At $10^{9}$ it misses π(x) by 79, where li(x) misses by 1,701 and x/ln x by 2.6 million. Both errors stay far inside the conditional Riemann-Hypothesis bound.

  x       π(x)          li(x) − π(x)   R(x) − π(x)   RH bound √x ln x/(8π)
  ------- ------------- -------------- ------------- -----------------------
  $10^{4}$   1,229         17.1           −2.1          36.6
  $10^{5}$   9,592         37.8           −4.6          144.9
  $10^{6}$   78,498        129.5          29.4          549.7
  $10^{7}$   664,579       339.4          88.4          2,028
  $10^{8}$   5,761,455     754.4          96.9          7,329
  $10^{9}$   50,847,534    1,701.0        −78.6         26,075
  $2^{32}$   203,280,221   3,861.0        476.6         57,838

**Observation 4.1 (scale of the error).** Divided by √x / ln x, the error li(x) − π(x) stays between about 0.6 and 2.7 over the whole range (Figure 1). It drifts slowly toward 1 and never changes sign. The explicit formula explains both facts. The prime squares contribute ½ li(√x) ≈ √x/ln x, a positive offset of one unit on this scale. The zeta zeros add oscillations whose amplitude, under RH, is of order 1 on the same scale. R(x) removes that offset, so its normalised error oscillates about 0 with amplitude about 0.5. That is exactly what Figure 1 shows.

**Comparison with theory.** The first sign change of li(x) − π(x) is known to occur only beyond $10^{316}$ (Skewes\' problem). Our data contains no sign change and gives no hint of one, consistent with that. The largest normalised error we observe is 2.7, about 1/7 of the RH envelope (ln x)$^{2}$/(8π) ≈ 19 at $2^{32}$ on the same scale. So the RH bound is far from tight here, as expected: it is designed to hold for all x.

![](../figures/fig01_counting.png)

*Figure 1. Normalised errors (li(x) − π(x)) and (R(x) − π(x)), each divided by √x / ln x, at 1,500 logarithmically spaced points from $10^{2}$ to $2^{32}$.*

## 5 Prime races mod 4 and mod 3 {#5-prime-races-mod-4-and-mod-3}

Chebyshev\'s bias is strong but not absolute. Primes ≡ 3 (mod 4) trail primes ≡ 1 in just four short clusters below $2^{32}$. Primes ≡ 2 (mod 3) never trail at all in our range.

Let D(x) = π(x;4,3) − π(x;4,1). D(x) is negative on exactly 310 maximal intervals below $2^{32}$, grouped into four clusters:

  Cluster   Range of x                   Intervals with D(x) \< 0
  --------- ---------------------------- --------------------------
  1         26,861 -- 26,863             1
  2         616,841 -- 633,799           52
  3         12,306,137 -- 12,382,327     75
  4         951,784,481 -- 952,223,491   182

All four clusters agree with the published history of this race. The mod-3 race D_3(x) = π(x;3,2) − π(x;3,1) stays positive throughout, consistent with the known first reversal at x = 608,981,813,029 (Bays and Hudson), far beyond our range. At $2^{32}$ the leads are D = 3,460 (mod 4) and D_3 = 4,038 (mod 3).

**Why the bias exists.** By the explicit formula for Dirichlet L-functions, (ln x/√x)·D(x) equals 1 plus an oscillating sum over the zeros of L(s, χ_4). The constant 1 comes from the squares: every odd square is ≡ 1 (mod 4), and π(√x) squares of primes \"use up\" class 1 in the prime-power count. Figure 2 shows the normalised race E(x) = (ln x/√x)·D(x) hovering around 1 and dipping below 0 only rarely.

**Measured densities.** Over the whole range \[2, $2^{32}$\], the logarithmic measure of {x : D(x) \> 0} is 0.957. That is below the Rubinstein--Sarnak limit of 0.9959 for two reasons. Ties D(x) = 0, common for small x, count against the strict lead: they occupy 4.2% of the logarithmic length, while D(x) \< 0 occupies only 0.04%. Once ties are set aside, class 3 leads on 99.96% of the range, in line with the predicted 99.59%. The density also converges only logarithmically. The log-weighted mean of E(x) over x \> $10^{3}$ is 1.18 for mod 4 and 1.19 for mod 3. Both should tend to 1. The excess is plausibly the low-lying zeros of the corresponding L-functions, whose contributions average out only logarithmically.

![](../figures/fig02_races.png)

*Figure 2. Normalised races (ln x/√x)·(π(x;4,3) − π(x;4,1)) and (ln x/√x)·(π(x;3,2) − π(x;3,1)), sampled at 4,000 primes. Triangles mark the later reversal clusters of the mod-4 race.*

## 6 Prime gaps: spectrum, jumping champions, record gaps {#6-prime-gaps-spectrum-jumping-champions-record-gaps}

Gaps are roughly exponential, as Cramér predicted, with two systematic departures. Multiples of 6 are strongly over-represented. And the tail decays about 17% faster than e\^−t, a fact the wheel model of §9 explains quantitatively.

**Gap spectrum.** Among the 98,182,655 gaps between consecutive primes in \[$2^{31}$, $2^{32}$\] (mean ln p = 21.87), the most common is 6, at 10.9% of gaps. Next come 12 (8.3%), 10 (6.3%), 4 (6.05%) and 2 (6.05%). Over the whole range, 6 is the *jumping champion* (the most frequent gap below x) at every x = 10\^k from $10^{3}$ to $10^{9}$. That fits the Odlyzko--Rubinstein--Wolf prediction that 6 remains champion until about 1.7 × $10^{35}$, when 30 takes over. Gaps divisible by 6 make up 45.0% of all gaps, against one third for a model blind to divisibility by 3 (Figure 3b). The enhancement factor for gap h is the singular series $\mathfrak{S}$(h) of §2: $\mathfrak{S}$(6)/$\mathfrak{S}$(2) = 2, $\mathfrak{S}$(30)/$\mathfrak{S}$(2) = 8/3.

**Observation 6.1 (gaps ≡ 2 and ≡ 4 mod 6 are exactly balanced).** Gaps ≡ 2 (mod 6) and ≡ 4 (mod 6) each make up 27.503689% of the window, identical to 7 significant figures. This is not a coincidence but a theorem (Proposition 5, §9). A gap ≡ 2 takes a prime from class 5 to class 1 (mod 6), a gap ≡ 4 takes it back, and the two must alternate.

**Normalised gaps.** The density of g/ln p fits a straight line on a log scale with slope −1.167 for 1 \< t \< 6, against −1 for the pure exponential e\^−t (Figure 3a). Small gaps are correspondingly over-represented, so the mean stays 1.

**Observation 6.2 (tail rate).** In the wheel model of §9 with sieving parameter ρ, a gap longer than t ln x requires about t·ln x·φ(W)/W consecutive unmarked candidates. So the tail decays like exp(−λt) with λ = −ln(1 − ρ)/ρ. For the wheel W = 19# that best fits the residue data at this height (§10), ρ = 5.847/21.87 = 0.267 and λ = 1.163. That agrees with the measured slope of 1.167 to within 0.4%. The model was not fitted to gap data at all.

![](../figures/fig03_gaps.png)

*Figure 3. (a) Density of normalised gaps g/ln p for primes in \[$2^{31}$, $2^{32}$\] on a log scale, against e\^−t. (b) Share of each even gap g ≤ 120 in the same window; multiples of 6 highlighted.*

**Record gaps.** There are 33 maximal gaps below $2^{32}$, the last being g = 336 after p = 3,842,610,773 (Figure 4). The Cramér--Shanks--Granville ratio g/(ln p)$^{2}$ never exceeds 0.74 in our range for p \> 100. The maximum is 0.7397, at g = 210 after p = 20,831,323. That is consistent with both Cramér\'s scale (ratio → 1) and Granville\'s 2e\^−γ ≈ 1.12. Record gaps grow so slowly that our range cannot tell the two apart. The largest ratio known anywhere is about 0.92, at p ≈ 1.7 × $10^{15}$.

![](../figures/fig04_records.png)

*Figure 4. Record gaps against (ln p)$^{2}$, with Cramér\'s line g = (ln p)$^{2}$ and Granville\'s g = 2e\^−γ (ln p)$^{2}$.*

## 7 Prime pairs and the Hardy--Littlewood conjecture {#7-prime-pairs-and-the-hardylittlewood-conjecture}

The Hardy--Littlewood prime-pair conjecture is the most accurate prediction we tested. For all 60 even shifts h = 2, 4, ..., 120, the count π_h(X) of primes p ≤ X with p + h also prime matches $\mathfrak{S}$(h) ∫ dt/(ln t ln(t+h)) to within 0.05%, with X = $2^{32}$ − 200.

We computed C_2 = 0.6601618162 from the product over primes below $10^{8}$. That agrees with the known value 0.6601618158 to 9 digits; the tail beyond $10^{8}$ changes it by less than $10^{-8}$. The twin-prime counts converge to the prediction steadily:

  x              π_2(x), observed   Hardy--Littlewood   ratio
  -------------- ------------------ ------------------- -----------
  $10^{4}$          205                212.8               0.9636
  $10^{5}$          1,224              1,247.2             0.9814
  $10^{6}$          8,169              8,246.6             0.9906
  $10^{7}$          58,980             58,752.3            1.0039
  $10^{8}$          440,312            440,366.3           0.99988
  $10^{9}$          3,424,506          3,425,306.7         0.99977
  4.29 × $10^{9}$   12,739,574         12,739,580.6        0.9999995

At 4.29 × $10^{9}$ the difference is 6.6 pairs out of 12.7 million. That is far smaller than the √(12.7 × $10^{6}$) ≈ 3,600 a purely random model would produce. Like π(x) − li(x), the error in π_2(x) is believed to be of order √x, and it changes sign; this point happens to sit near a crossing. At $10^{9}$ the relative error is 2.3 × $10^{-4}$.

**The singular series is visible.** The counts π_h(X)/π_2(X) for different h are not equal. They track $\mathfrak{S}$(h)/$\mathfrak{S}$(2) = ∏\_(p\|h, p\>2) (p−1)/(p−2): 2 for h = 6, 4/3 for h = 10, 8/3 for h = 30, 2.40 for h = 42, and so on (Figure 5, top). The ratio of observed to predicted lies in \[0.99957, 1.00025\] for every h (Figure 5, bottom). This is the strongest evidence in the paper that the local correlations between primes are captured exactly by the singular series. The model of §9 is built to reproduce that structure (Theorem 3).

![](../figures/fig05_pairs.png)

*Figure 5. Top: observed π_h(X)/π_2(X) (bars) against $\mathfrak{S}$(h)/$\mathfrak{S}$(2) (dots), for even h ≤ 120. Bottom: observed ÷ Hardy--Littlewood prediction for each h.*

## 8 Consecutive-prime residues: the data {#8-consecutive-prime-residues-the-data}

Consecutive primes strongly avoid repeating their residue. Below $2^{32}$, a prime\'s last digit is repeated by the next prime only 18.3% of the time, against 25% if there were no bias. The two-term Lemke Oliver--Soundararajan (LO--S) formula gets the direction right but overstates the repeat rate by 0.006--0.011.

Let T(x)\[a, b\] be the probability that a prime p_n ≡ a (mod q) is followed by p\_(n+1) ≡ b (mod q). Figure 6 shows the full mod-10 matrix below $2^{32}$. Its features are those Lemke Oliver and Soundararajan reported for the first $10^{8}$ primes:

-   **Repeats are rare.** The diagonal entries are 18.0--18.7%.

-   **Steps \"down\" are disfavoured.** After a 1, a 9 (21.9%) is much less likely than a 3 or a 7 (29.6%, 29.8%). The single most likely transition is 9 → 1 (31.8%).

-   **Reflection symmetry.** The (a, b) entry nearly equals the (−b, −a) entry: 1 → 3 occurs 15,032,385 times and 7 → 9 occurs 15,034,663 times, a difference of 0.015%. Within the model this symmetry is exact (Proposition 4).

![](../figures/fig06_lastdigit.png)

*Figure 6. Row-normalised transition frequencies between last digits of consecutive primes p_n \< $2^{32}$ (2.03 × $10^{8}$ transitions).*

**Comparison with LO--S.** The table compares the observed share of repeats among all transitions below $2^{32}$ with the LO--S formula of §2, without its O((ln x)\^−7/4) term:

  q    φ(q)   uniform   observed repeat share   LO--S two-term   observed ÷ LO--S
  ---- ------ --------- ----------------------- ---------------- ------------------
  3    2      0.5       0.4483                  0.4567           0.982
  4    2      0.5       0.4519                  0.4600           0.982
  5    4      0.25      0.1832                  0.1937           0.946
  7    6      0.1667    0.1034                  0.1105           0.936
  8    4      0.25      0.1889                  0.1978           0.955
  10   4      0.25      0.1832                  0.1937           0.946
  12   4      0.25      0.1852                  0.1945           0.952

(Moduli 5 and 10 give identical rows, because a prime\'s last digit is fixed by its residue mod 5 once 2 and 5 are excluded.) In every case the formula predicts too many repeats. The bias is real and larger than the two leading terms capture.

**A scale-free measure of the bias.** To compare moduli and heights on one axis, define the *effective sieve factor*

$$
\Lambda_{\mathrm{eff}}(x)=\Bigl(\frac{1}{\varphi(q)}-\overline{T_{aa}}(x)\Bigr)\cdot\ln x\cdot\frac{2\varphi(q)}{\varphi(q)-1},
$$

where the bar is the average over the diagonal, computed locally in each log-window. The normalisation is chosen so that LO--S predicts Λ_eff(x) ≈ ln ln x − 2c_2(q)/(φ(q)−1). In the wheel model Λ_eff = W/φ(W) to first order (Theorem 2). Figure 7 plots Λ_eff for q = 3, 7, 10. It rises steadily with ln x and runs parallel to the LO--S curve, but sits above it by a nearly constant 0.26--0.55 depending on q. A constant offset on this scale is equivalent to a correction of size 1/ln x in the relative deficit. That is exactly the order of LO--S\'s c_2 term, and it is also where their O((ln x)\^−7/4) error term is still large at ln x ≈ 22. Our data cannot tell which of the two is responsible.

![](../figures/fig07_lambda.png)

*Figure 7. Effective sieve factor Λ_eff(x) in 25 log-windows for q = 3, 7, 10 (solid), against the LO--S prediction ln ln x − 2c_2/(φ(q)−1) (dashed).*

## 9 The wheel model: theorems and proofs {#9-the-wheel-model-theorems-and-proofs}

This section is the original theoretical core of the paper. We define a random model that respects divisibility by small primes and solve its consecutive-residue statistics exactly. Results are numbered as theorems when they are proved here. Statements about real primes that rest on unproved hypotheses are labelled conjectures in §10.

### 9.1 Definition {#91-definition}

Fix a *wheel* modulus W ≥ 2, and let q be a divisor of W with q ≥ 3. Write m = φ(q) and n = φ(W). The *candidates* are the positive integers coprime to W, in increasing order c_1 \< c_2 \< .... Because they repeat with period W, c\_(i+n) = c_i + W for all i.

**Model M(W, ρ).** Each candidate is *marked* (declared a model prime) independently with probability ρ ∈ (0, 1). Candidates have density n/W among all integers. To make the marked set have density 1/ln x near x, as primes do, we set

$$
\rho=\rho_W(x)=\frac{W}{\varphi(W)}\cdot\frac{1}{\ln x}. \tag{1}
$$

Cramér\'s model is the case W = 1 (ignoring the condition q \| W). Sieving by 2 alone gives W = 2. Increasing W builds in divisibility by more small primes. When W = y# (the product of the primes up to y), M(W, ρ) is a randomised version of Eratosthenes\' sieve stopped at y.

We treat ρ as constant inside a window of length small compared with x, which is the setting of our local statistics. For reduced residues a, b mod q, let T_W(ρ)\[a, b\] be the probability that the marked candidate following a marked candidate ≡ a (mod q) is ≡ b (mod q).

**Lemma 9.1 (equidistribution on the wheel).** Each reduced residue a mod q is the residue of exactly n/m of c_1, ..., c_n.

*Proof.* Write W = q·W\'. By the Chinese remainder theorem, residues mod W coprime to W that reduce to a given a mod q correspond to choices of residues mod W\' that are compatible with a and coprime to W. The number of such choices does not depend on a, so each class gets n/m candidates. $\blacksquare$

### 9.2 Exact transition law {#92-exact-transition-law}

For k ≥ 1, let M_k\[a, b\] be the fraction of indices i ∈ {1, ..., n} with c_i ≡ a such that c\_(i+k) ≡ b (mod q). Since q \| W, M\_(k+n) = M_k.

**Theorem 1 (exact transition matrix).** For every wheel W with q \| W and every ρ ∈ (0, 1), with u = 1 − ρ,

$$
T_W(\rho)=\frac{\rho}{1-u^{n}}\sum_{k=1}^{n}u^{k-1}M_k. \tag{2}
$$

In the *cyclic wheel* W = q, write the reduced residues in increasing order r_1 \< ... \< r_m. Then for d = 1, ..., m (indices taken cyclically, d = m being the diagonal),

$$
T_q(\rho)\,[r_j,\,r_{j+d}]=\frac{\rho\,u^{d-1}}{1-u^{m}}. \tag{3}
$$

Consequently: (i) the entries of each row decrease strictly as d grows, so the diagonal is the smallest entry; (ii) the diagonal entry decreases strictly and the d = 1 entry increases strictly as ρ grows; (iii) for each d,

$$
T_q(\rho)[r_j,r_{j+d}]=\frac1m+\frac{\rho}{m}\Bigl(\frac{m+1}{2}-d\Bigr)+O(\rho^2).
$$

*Proof.* Choose a marked candidate at index i. Because the marks are independent, the number of steps K to the next marked candidate is geometric: P(K = k) = ρu\^(k−1). Under the local stationarity assumption, i is uniformly distributed over the positions in one period with c_i ≡ a. Hence T_W(ρ) = Σ\_(k≥1) ρu\^(k−1) M_k. Grouping k by its residue mod n and using M\_(k+n) = M_k gives the factor Σ\_(j≥0) u\^(jn) = 1/(1 − u\^n), which is (2).

For W = q, the candidates\' residues run cyclically through r_1, ..., r_m, so M_k is the k-th power of the cyclic shift and M_k\[r_j, r\_(j+d)\] = 1 exactly when k = d. Substituting into (2) gives (3), and (i) follows because u\^(d−1) decreases in d.

For (ii), divide numerator and denominator by 1 − u. The diagonal entry becomes u\^(m−1)/(1 + u + ... + u\^(m−1)) = 1/(1 + u\^−1 + ... + u\^−(m−1)). Each u\^−j increases as ρ increases, so the entry decreases. The d = 1 entry becomes 1/(1 + u + ... + u\^(m−1)), which increases as ρ increases.

For (iii), expand (3) to first order: ρu\^(d−1) = ρ − (d−1)ρ\^2 + O(ρ\^3) and 1 − u\^m = mρ − m(m−1)ρ\^2/2 + O(ρ\^3). Dividing gives (1/m)(1 + ρ((m+1)/2 − d)) + O(ρ\^2). $\blacksquare$

For last digits (q = W = 10, m = 4, ρ = 2.5/ln x), Theorem 1 predicts the order 1→3 \> 1→7 \> 1→9 \> 1→1. The data (§8) confirms that 1→1 is smallest and that 1→9 is suppressed. It does not confirm 1→3 \> 1→7, which are nearly equal (29.6% and 29.8%). Seeing that requires sieving by 3, which the cyclic wheel ignores.

### 9.3 Universality of the first-order diagonal {#93-universality-of-the-first-order-diagonal}

**Theorem 2 (universal diagonal coefficient).** For every wheel W with q \| W, as ρ → 0 with W fixed,

$$
T_W(\rho)=\frac{1}{m}J+\rho\,B_W+O_W(\rho^2),\qquad B_W=\frac1n\sum_{k=1}^{n}\Bigl(\frac{n+1}{2}-k\Bigr)M_k,
$$

where J is the all-ones matrix. The diagonal of B_W does not depend on W:

$$
B_W[a,a]=-\frac{\varphi(q)-1}{2\,\varphi(q)}\qquad\text{for every reduced }a\bmod q\text{ and every }W.
$$

Each row of B_W sums to 0.

*Proof.* For fixed n, expanding as in Theorem 1(iii) gives ρu\^(k−1)/(1 − u\^n) = (1/n)(1 + ρ((n+1)/2 − k)) + O(ρ\^2), which produces B_W. For the constant term, fix i. As k runs through 1, ..., n, c\_(i+k) runs once through every candidate residue mod W, so by Lemma 9.1, n/m of them are ≡ b. Hence (1/n) Σ_k M_k\[a, b\] = 1/m.

For the diagonal, let P_a = {i ∈ ℤ/nℤ : c_i ≡ a}, so \|P_a\| = n/m. Consider the set $\mathcal{P}$ of pairs (i, k) with i ∈ P_a, 1 ≤ k ≤ n, and i + k ∈ P_a. Then

$$
B_W[a,a]=\frac{1}{n}\cdot\frac{m}{n}\sum_{(i,k)\in\mathcal P}\Bigl(\frac{n+1}{2}-k\Bigr).
$$

The pairs with k = n are exactly (i, n) for i ∈ P_a, since c\_(i+n) ≡ c_i. There are n/m of them. On the remaining pairs, with 1 ≤ k ≤ n − 1, the map (i, k) ↦ (i + k, n − k) is an involution: i + k ∈ P_a, and i + k + (n − k) = i + n ≡ i lies in P_a. So the values k and n − k occur equally often, and the average of k over these pairs is n/2. There are (n/m)$^{2}$ − n/m such pairs, because each i ∈ P_a has n/m partners over a full period, one of which is k = n. Therefore

$$
\sum_{\mathcal P}\Bigl(\tfrac{n+1}{2}-k\Bigr)=\tfrac12\Bigl(\tfrac{n^2}{m^2}-\tfrac nm\Bigr)+\tfrac nm\Bigl(\tfrac{n+1}{2}-n\Bigr)=\frac{n^2}{2m}\Bigl(\frac1m-1\Bigr).
$$

Multiplying by m/n\^2 gives B_W\[a, a\] = (1/m − 1)/2 = −(m − 1)/(2m). Row sums of B_W vanish because every row of every M_k sums to 1 and Σ_k ((n+1)/2 − k) = 0. $\blacksquare$

The off-diagonal entries of B_W do depend on W. For q = 10, the row of B_W for residue 1, in the order (1, 3, 7, 9), is (−0.375, 0.375, 0.125, −0.125) for W = 10. It is (−0.375, 0.25, 0.208, −0.083) for W = 210 and (−0.375, 0.233, 0.212, −0.069) for W = 30030. Sieving by 3 and 7 moves weight from 1→3 toward 1→7, the direction the data requires. We verified the universality numerically for 16 pairs (W, q) with W up to 9,699,690.

### 9.4 The wheel model reproduces truncated Hardy--Littlewood series {#94-the-wheel-model-reproduces-truncated-hardylittlewood-series}

**Theorem 3.** Let W = y#, let ρ = ρ_W(x) as in (1), and let H = {h_1, ..., h_k} be distinct non-negative integers. Choose N uniformly from a window near x on which ρ is constant. Then the probability that N + h_1, ..., N + h_k are all marked is exactly

$$
\frac{\mathfrak S_y(H)}{(\ln x)^k},\qquad \mathfrak S_y(H)=\prod_{p\le y}\Bigl(1-\frac{\nu_H(p)}{p}\Bigr)\Bigl(1-\frac1p\Bigr)^{-k},
$$

where ν_H(p) is the number of distinct residues of H mod p. As y → ∞, $\mathfrak{S}$_y(H) converges to the Hardy--Littlewood singular series $\mathfrak{S}$(H). For H = {0, h} the limit is $\mathfrak{S}$(h) of §2.

*Proof.* By the Chinese remainder theorem, the probability that every N + hᵢ is coprime to every prime p ≤ y is the product over p ≤ y of (1 − ν_H(p)/p). Given that, the k numbers are distinct candidates, each marked independently with probability ρ. So the probability is multiplied by ρ\^k = (W/φ(W))\^k / (ln x)\^k, which equals the product over p ≤ y of (1 − 1/p)\^−k, divided by (ln x)\^k. Convergence as y → ∞ is the standard convergence of the singular-series product: once p exceeds every difference \|hᵢ − hⱼ\|, the factor at p is 1 + O(k²/p²). $\blacksquare$

Theorem 3 explains why a sieved wheel can imitate the real primes so well. Lemke Oliver and Soundararajan derive their conjecture entirely from Hardy--Littlewood k-tuple densities, and the wheel model has the same densities, cut off at y. Real primes also obey Hardy--Littlewood to within 0.05% for pairs (§7).

### 9.5 Two symmetries {#95-two-symmetries}

**Proposition 4 (reflection symmetry in the model).** For every wheel W with q \| W and every ρ, T_W(ρ)\[a, b\] = T_W(ρ)\[−b, −a\].

*Proof.* The map c ↦ W − c permutes the candidates in one period and reverses their order. So the index map i ↦ −i (mod n) sends a pair (i, i + k) with residues (a, b) to the pair (−i − k, −i), which has the same distance k and residues (−b, −a). Hence \|P_a\|·M_k\[a, b\] = \|P\_(−b)\|·M_k\[−b, −a\]. Since \|P_a\| = \|P\_(−b)\| = n/m by Lemma 9.1, M_k\[a, b\] = M_k\[−b, −a\] for every k, and (2) gives the claim. $\blacksquare$

**Proposition 5 (two-class balance, for the real primes).** Let φ(q) = 2 (q = 3, 4 or 6), with reduced classes a and b. For every x ≥ 5, the number of consecutive pairs below x of type (a, b) and the number of type (b, a) differ by at most 1.

*Proof.* Read the classes of the primes in order as a word over {a, b}. Between two consecutive occurrences of the change a→b there must be a change b→a, and vice versa. So the two kinds of change alternate, and their counts differ by at most 1. $\blacksquare$

Below $2^{32}$, the counts are exactly equal for q = 3 (56,074,218 each) and differ by 1 for q = 4. Since p ≡ p\' (mod 6) exactly when 6 divides the gap p\' − p (for p, p\' ≥ 5), Proposition 5 also explains Observation 6.1. Gaps ≡ 2 (mod 6) move a prime from class 5 to class 1, gaps ≡ 4 move it back, and the two kinds alternate.

### 9.6 No fixed wheel can match the LO--S asymptotics {#96-no-fixed-wheel-can-match-the-los-asymptotics}

**Proposition 6.** Fix W with q \| W. Then the relative diagonal deficit of M(W, ρ_W(x)) is

$$
1-m\,T_W[a,a]=\frac{m-1}{2}\cdot\frac{W/\varphi(W)}{\ln x}+O_W\!\left(\frac{1}{(\ln x)^2}\right).
$$

Suppose the LO--S conjecture holds. Then the deficit in the real primes is (m−1)/2 · ln ln x/ln x + O(1/ln x). Every fixed wheel therefore underestimates it asymptotically, by the factor (W/φ(W))/ln ln x → 0. A sieved wheel model that matches the primes at all heights must use a sieving level y(x) that tends to infinity.

*Proof.* Substitute ρ = (W/φ(W))/ln x into Theorem 2 and multiply by m. The second statement compares this with the diagonal LO--S formula. $\blacksquare$

By Mertens\' theorem, W/φ(W) \~ e\^γ ln y for W = y#. So in the regime where Theorem 2 applies (ρn → 0), matching LO--S would require ln y ≈ e\^−γ ln ln x. At the heights we can test, ρn is large rather than small, and the exact formula (2), not its expansion, is what has to be compared with data. We do that next.

## 10 The wheel model against the data; conjectures {#10-the-wheel-model-against-the-data-conjectures}

Sieving by more small primes makes the wheel model steadily more accurate. With W = 19# = 9,699,690, the model reproduces the mod-3 and mod-4 transition matrices near 4 × $10^{9}$ to within sampling noise. It reproduces the mod-10 matrix to within 5 × $10^{-4}$. Nothing is fitted: once W is chosen, ρ is fixed by (1).

### 10.1 Validating the closed form {#101-validating-the-closed-form}

Before comparing with primes we checked formula (2) against direct simulation. We simulated M(30, ρ) on \[$10^{8}$, 1.4 × $10^{8}$\] with ρ = (30/8)/ln c varying with each candidate c, which produced 2,150,804 transitions. The largest difference between the simulated mod-10 matrix and (2), evaluated at the window\'s centre, is 8.4 × $10^{-4}$. That is 1.4 binomial standard errors, as expected from sampling alone.

### 10.2 Accuracy as the sieving level grows {#102-accuracy-as-the-sieving-level-grows}

For each modulus q and each level y ∈ {2, 3, 5, ..., 23}, we set W = lcm(q, y#). We evaluated (2) at ρ = (W/φ(W))/ln x in each window and compared it with the empirical matrix. The table gives the top window \[2.80 × $10^{9}$, $2^{32}$\]. \"max \|error\|\" is the largest absolute difference over all entries, and z is that difference in units of its binomial standard error (z $\lesssim$ 2 is consistent with noise):

  y    W (q = 3)     max error, q = 3   z, q = 3   max error, q = 10        z, q = 10
  ---- ------------- ------------------ ---------- ------------------------ -----------
  3    6             1.33 × $10^{-2}$      155        3.55 × $10^{-2}$ (W = 10)   330
  5    30            6.7 × $10^{-3}$       79         7.8 × $10^{-3}$             72
  7    210           3.0 × $10^{-3}$       35         2.3 × $10^{-3}$             20
  11   2,310         1.6 × $10^{-3}$       19         1.7 × $10^{-3}$             17
  13   30,030        6.4 × $10^{-4}$       7.6        1.8 × $10^{-3}$             18
  17   510,510       2.6 × $10^{-4}$       3.0        1.1 × $10^{-3}$             11
  19   9,699,690     **4.5 × $10^{-5}$**   **0.5**    **5.1 × $10^{-4}$**         **5.1**
  23   223,092,870   1.6 × $10^{-4}$       2.1        (not computed)           

The error falls by a factor of about 300 for q = 3 and 70 for q = 10 between the cyclic wheel and 19#. For q = 3, the 19# model\'s diagonal, 0.45010, matches the observed 0.45013. The LO--S two-term formula gives 0.45645 (§8). For q = 3 the error rises again at y = 23, the first hint of an optimum. Figure 8a shows the same trend for q = 3, 7 and 10. Figure 8b shows all 16 mod-10 entries: the cyclic wheel W = 10 misses most of them by 0.01--0.03, while the 19# model lands inside each data marker.

![](../figures/fig08_wheel.png)

*Figure 8. (a) RMS error of the model\'s transition matrix against sieving level y, top window, for q = 3, 7, 10; dotted lines show sampling noise. (b) The 16 mod-10 transition probabilities in the top window: data, cyclic wheel W = 10, and W = 19#.*

The same wheel also predicts the gap tail. Observation 6.2 showed that W = 19# gives the exponential decay rate of normalised gaps, 1.163 against the observed 1.167, with no further fitting.

### 10.3 Conjectures {#103-conjectures}

**Conjecture A (sieved-wheel accuracy).** For each fixed q there is a sieving level y = y(x) → ∞ such that the local transition matrix of consecutive primes near x satisfies

$$
\bigl\|\,T_{\text{primes}}(x)-T_{\operatorname{lcm}(q,\,y\#)}\bigl(\rho(x)\bigr)\bigr\|_\infty=O_q\!\left(\frac{1}{(\ln x)^{2}}\right).
$$

*Evidence.* At ln x ≈ 22, (ln x)\^−2 ≈ 2.1 × $10^{-3}$. The 19# errors for the seven moduli range from 3.3 × $10^{-5}$ (q = 4) to 9.0 × $10^{-4}$ (q = 12), all below that scale. By contrast, the bias itself, the gap between T and uniform, is about 0.07, on the scale (ln ln x)/ln x. Theorem 3 gives a mechanism: the model has the Hardy--Littlewood k-tuple densities truncated at y, and those densities are the only input to the LO--S heuristic.

**Conjecture B (the sieving level must grow).** For fixed y, the wheel model\'s error does not tend to 0. The least level y_min(x) at which the model is consistent with the data (all \|z\| \< 3, with the precision available from the primes near x) grows without bound.

*Evidence and partial proof.* Proposition 6 shows that if LO--S is right, every fixed wheel is eventually wrong by a relative amount of order ln ln x/ln x, so y_min(x) → ∞. Empirically, y_min rises steadily across our range:

  ln x           11.7   14.3   16.0   17.7   19.4   21.1   22.0
  -------------- ------ ------ ------ ------ ------ ------ ------
  y_min, q = 3   2      5      7      11     13     17     19
  y_min, q = 4   3      5      7      7      11     17     17

Two effects are mixed in this table. The model\'s systematic error and the data\'s precision both change with x, since a window near x contains about x/ln x primes. Separating them would need data well beyond $2^{32}$. In the range y ≤ 19, the trend fits y_min growing roughly like ln x. Proposition 6 shows that this cannot be the whole story asymptotically if the first-order regime ever takes over. We leave the true growth rate of y_min as an open question.

## 11 Goldbach partitions and the minimal Goldbach prime {#11-goldbach-partitions-and-the-minimal-goldbach-prime}

Every even number from 6 to $10^{9}$ is a sum of two odd primes, and the smallest prime ever needed is 1,789. That is no surprise, since Goldbach\'s conjecture has been verified to 4 × $10^{18}$ (Oliveira e Silva, Herzog and Pardi, 2014). But the data gives a clean test of the Hardy--Littlewood count and of a heuristic for the smallest summand.

**Representation counts.** We computed r(2n), the number of ordered pairs of primes (p, p\') with p + p\' = 2n, for all 2n ≤ 2 × $10^{6}$, using one FFT convolution of the prime indicator. Plotted raw, r(2n) forms the familiar *Goldbach comet* (Figure 9a). Its distinct bands correspond to the factor ∏\_(p\|2n, p\>2) (p−1)/(p−2) in $\mathfrak{S}$(2n). Multiples of 3 gain a factor of 2 and form the upper band. Dividing by the Hardy--Littlewood prediction $\mathfrak{S}$(2n)·∫ dt/(ln t · ln(2n − t)) collapses the comet onto a single line (Figure 9b). For 2n ≥ 1000 the ratio has mean 0.9965 and standard deviation 0.0107, and the spread shrinks as 2n grows.

![](../figures/fig09_goldbach.png)

*Figure 9. (a) The Goldbach comet, r(2n) for 2n ≤ 2 × $10^{6}$ (6,000 sampled points), with 3 \| 2n highlighted. (b) The same counts divided by the Hardy--Littlewood prediction.*

**The smallest Goldbach prime.** Let p_min(2n) be the least prime p with 2n − p also prime. For all 5 × $10^{8}$ even numbers 6 ≤ 2n ≤ $10^{9}$ we computed p_min with the bit-table. The record values (2n, p_min) run (6, 3), (12, 5), (30, 7), (98, 19), ..., (419,911,924, 1583), (721,013,438, 1789), matching the published record sequence. For 10.2% of even numbers, p_min = 3. Since 2n − 3 is prime for exactly π($10^{9}$) − 1 = 50,847,533 of them, this count is the prime-counting function in disguise.

**Heuristic.** Fix an even N and treat the events \"N − p is prime\" for odd primes p ≤ t as independent. By the singular-series reasoning of §2, each has probability about $\mathfrak{S}$(N)/ln N. Then

$$
\Pr\bigl(p_{\min}(N)>t\bigr)\approx\Bigl(1-\frac{\mathfrak S(N)}{\ln N}\Bigr)^{\pi(t)}\approx\exp\!\Bigl(-\frac{\mathfrak S(N)\,t}{\ln t\,\ln N}\Bigr).
$$

Records come from N with the smallest singular series, $\mathfrak{S}$(N) = 2C_2 (N a power of 2, or twice a large prime). A record is expected when about X even numbers below X share this probability, which gives X·exp(−2C_2 t/(ln t ln X)) ≈ 1, so t ≈ (ln X)$^{2}$ ln t/(2C_2). Since ln t ≈ 2 ln ln X at that size, we get t ≈ (1/C_2)(ln X)$^{2}$ ln ln X.

**Conjecture C (minimal Goldbach prime).**

$$
\limsup_{N\to\infty}\frac{p_{\min}(N)}{(\ln N)^2\,\ln\ln N}=\frac{1}{C_2}\approx 1.5148 .
$$

*Evidence.* The ratio p_min/((ln N)$^{2}$ ln ln N) at successive records climbs slowly toward the predicted limit and never exceeds it: 1.18 at N ≈ $10^{6}$, 1.23 at 1.9 × $10^{8}$, 1.34 at 4.2 × $10^{8}$, 1.43 at 7.2 × $10^{8}$ (Figure 10). The rough form p_min = O((ln N)$^{2}$ ln ln N) is in the spirit of earlier heuristics in the Goldbach-verification literature. As far as we know, the explicit constant 1/C_2 is our addition, and it depends on the independence assumption above.

![](../figures/fig10_pmin.png)

*Figure 10. Record minimal Goldbach primes for 2n ≤ $10^{9}$ against ln 2n, with the curves (ln 2n)$^{2}$ and (1/C_2)(ln 2n)$^{2}$ ln ln 2n.*

## 12 Prime-producing polynomials and the Ulam spiral {#12-prime-producing-polynomials-and-the-ulam-spiral}

The Bateman--Horn conjecture predicts prime values of quadratics to within 2.1% for n\^2 + 1 and 0.25% for Euler\'s n\^2 + n + 41, for n up to 65,535. That is the largest n for which these values stay below $2^{32}$ and can be tested against our table.

**Constants.** From the product over primes below 3 × $10^{6}$ we computed C = 1.37282 for n\^2 + 1, where w(p) = 1 + (−1/p) counts square roots of −1 mod p, and C = 6.64015 for n\^2 + n + 41. For the latter, w(2) = 0 (the polynomial is always odd) and w(p) = 1 + (−163/p) for odd p ≠ 163, because its discriminant is −163. Both agree with published values (1.3728 and 2 × 3.31977 = 6.6395) to the 3--4 digits that a truncated, conditionally convergent product can give.

  N        primes n\^2 + 1, n ≤ N   Bateman--Horn   primes n\^2 + n + 41, 0 ≤ n \< N   Bateman--Horn
  -------- ------------------------ --------------- ---------------------------------- ---------------
  100      19                       20.4            86                                 94.7
  1,000    112                      121.6           581                                584.4
  10,000   841                      855.0           4,149                              4,132.0
  65,535   4,615                    4,518.9         21,800                             21,853.7

Euler\'s polynomial is prime for every n from 0 to 39 and first fails at n = 40, where $40^{2}$ + 40 + 41 = $41^{2}$. Its large constant reflects a deep fact: −163 is the most negative discriminant of class number 1 (Heegner--Stark). So n\^2 + n + 41 has no roots modulo 2, 3, 5, ..., 37, and its values avoid every small prime factor. Figure 12 shows count ÷ prediction for both polynomials, settling toward 1. The n\^2 + 1 count runs 2% above its prediction at N = 65,535. That is within the range of fluctuations seen for this problem at small N, and well short of a contradiction.

![](../figures/fig11_ulam.png)

*Figure 11. The Ulam spiral: integers placed on a square spiral, primes shaded (central 201 × 201 cells).*

**The Ulam spiral.** In Figure 11, diagonal lines of primes stand out. Each diagonal is the set of values of a quadratic 4n\^2 + bn + c, and the dense ones have large Bateman--Horn constants. This is the same mechanism as Euler\'s polynomial, and the same one the wheel model of §9 uses: a sequence that avoids small prime factors is enriched in primes by the factor ∏ (1 − w(p)/p)/(1 − 1/p).

![](../figures/fig12_poly.png)

*Figure 12. Prime counts for n\^2 + 1 and n\^2 + n + 41 divided by the Bateman--Horn prediction, for N from 100 to 65,535.*

## 13 The explicit formula: primes from zeta zeros {#13-the-explicit-formula-primes-from-zeta-zeros}

The zeros of the zeta function encode the primes exactly. Two hundred zeros are enough to rebuild the staircase ψ(x) on \[2, 50\] with a mean error of 0.12.

We computed the first 200 nontrivial zeros ½ + iγ_k with mpmath (γ_1 = 14.134725, γ_2 = 21.022040, γ_3 = 25.010858). We then evaluated the truncated explicit formula of §2, pairing each zero with its conjugate, at 1,200 points in \[2, 50\]. With K = 10, 50 and 200 zeros, the mean absolute error against the true ψ(x) is 0.49, 0.25 and 0.12. It falls roughly like K\^−½, as expected for a Fourier-type series with jumps. Most of the remaining error is ringing at the jumps, where the series converges to the midpoint (Figure 13).

This experiment links the paper\'s two themes. The *smooth* part x of the formula gives the Prime Number Theorem. The *oscillating* zero terms are what produce the Chebyshev bias of §5 (through the zeros of Dirichlet L-functions) and the √x-sized errors of §4 and §7. The *arithmetic* structure from small primes, which no finite set of zeros shows directly, is what the singular series and the wheel model capture.

![](../figures/fig13_explicit.png)

*Figure 13. ψ(x) on \[2, 50\] and its reconstruction from the first 10, 50 and 200 zeta zeros.*

## 14 Conclusions and open questions {#14-conclusions-and-open-questions}

Above $10^{6}$, the established theory predicts the primes below $2^{32}$ almost perfectly wherever it makes a definite prediction: Hardy--Littlewood to within 0.05%, Bateman--Horn to within about 2%, Goldbach to within about 1%. The one place where the leading-order theory visibly falls short at these heights is the residue bias of consecutive primes. There, a simple random model with sieving can be solved exactly and does better.

**Findings.**

1.  R(x) tracks π(x) about 20 times more closely than li(x) at $10^{9}$. Both errors are of order √x/ln x and far inside the RH envelope.

2.  The mod-4 race reverses in only four clusters below $2^{32}$, and the mod-3 race never does. The normalised lead averages 1.18, slowly approaching the predicted 1.

3.  Gaps are nearly exponential, but multiples of 6 make up 45% of them, and the tail decays at rate 1.167, not 1. The 19# wheel model predicts 1.163.

4.  The Hardy--Littlewood prime-pair formula holds to within 0.05% for every even h ≤ 120. The twin count at 4.29 × $10^{9}$ is off by 6.6 out of 12.7 million.

5.  Consecutive primes repeat their residue 2--6% less often than the two-term LO--S formula predicts, uniformly across seven moduli.

6.  The wheel model has an exact transition law (Theorem 1), a universal first-order diagonal coefficient (Theorem 2), truncated Hardy--Littlewood statistics (Theorem 3) and an exact reflection symmetry (Proposition 4). Two-class transitions are exactly balanced for the real primes (Proposition 5).

7.  With W = 19#, the model reproduces the mod-3 and mod-4 transition matrices near 4 × $10^{9}$ to within sampling noise, and the mod-10 matrix to within 5 × $10^{-4}$, without any fitted parameter.

**Limitations.** Our range ends at $2^{32}$. Several effects are logarithmic or slower: the convergence of race densities, the LO--S error term and the growth of y_min. Two orders of magnitude of x change ln x by only about 20%. Conjectures A--C are supported by data and heuristics, not proved. The wheel model is a model: it reproduces local statistics but says nothing about the oscillations controlled by zeta zeros.

**Open questions.**

-   How fast must the sieving level y grow with x for Conjecture A to hold, and is there a natural choice, such as y ≈ ln x or y ≈ (ln x)\^(e\^−γ)?

-   Can Theorem 2 be extended to the regime ρφ(W) → ∞ that the data actually occupies, giving a closed-form asymptotic for the diagonal of large wheels?

-   Does the 19# wheel also reproduce triples of consecutive residues, and the dependence on k for pairs (p_n, p\_(n+k)) predicted by LO--S?

-   Extending the computation to $10^{12}$ with a segmented, out-of-core sieve would test Conjecture B where x/ln x and ln x separate more clearly.

## References

Linked items were consulted online for this paper; the others are standard references cited from the literature.

1.  P. T. Bateman and R. A. Horn, A heuristic asymptotic formula concerning the distribution of prime numbers, *Math. Comp.* 16 (1962), 363--367.

2.  C. Bays and R. H. Hudson, Details of the first region of integers x with π\_(3,2)(x) \< π\_(3,1)(x), *Math. Comp.* 32 (1978), 571--576.

3.  H. Cramér, On the order of magnitude of the difference between consecutive prime numbers, *Acta Arith.* 2 (1936), 23--46.

4.  P. X. Gallagher, On the distribution of primes in short intervals, *Mathematika* 23 (1976), 4--9.

5.  A. Granville, Harald Cramér and the distribution of prime numbers, *Scand. Actuarial J.* (1995), 12--28.

6.  G. H. Hardy and J. E. Littlewood, Some problems of \"Partitio numerorum\" III, *Acta Math.* 44 (1923), 1--70.

7.  F. B. Holt, [On the last digits of consecutive primes](https://arxiv.org/abs/1604.02443), arXiv:1604.02443 (2016).

8.  F. B. Holt, [Expected biases in the distribution of consecutive primes](https://arxiv.org/abs/2405.03540), arXiv:2405.03540 (2024).

9.  R. J. Lemke Oliver and K. Soundararajan, [Unexpected biases in the distribution of consecutive primes](https://arxiv.org/abs/1603.03720), *Proc. Natl. Acad. Sci. USA* 113 (2016), E4446--E4454.

10. R. J. Lemke Oliver and K. Soundararajan, [The distribution of consecutive prime biases and sums of sawtooth random variables](https://arxiv.org/abs/1709.06168), arXiv:1709.06168 (2017).

11. G. Martin, [Asymmetries in the Shanks--Rényi prime number race](https://arxiv.org/abs/math/0010086), arXiv:math/0010086 (2000).

12. A. Odlyzko, M. Rubinstein and M. Wolf, Jumping champions, *Experiment. Math.* 8 (1999), 107--118.

13. T. Oliveira e Silva, S. Herzog and S. Pardi, Empirical verification of the even Goldbach conjecture and computation of prime gaps up to 4·$10^{18}$, *Math. Comp.* 83 (2014), 2033--2060.

14. M. Rubinstein and P. Sarnak, Chebyshev\'s bias, *Experiment. Math.* 3 (1994), 173--197 ([summary](https://en.wikipedia.org/wiki/Chebyshev%27s_bias)).

15. L. Schoenfeld, Sharper bounds for the Chebyshev functions θ(x) and ψ(x) II, *Math. Comp.* 30 (1976), 337--360.

## Appendix: code and reproducibility

Every number and figure in this paper comes from the Python package `primelab`, about 900 lines of documented code (NumPy, SciPy, mpmath, Matplotlib). Two commands rebuild everything from scratch on a 2-core, 8 GB machine in about 15 minutes:

``` bash
python run_all.py      # sieve to 2^32, run experiments E1–E8, write results/*.json
python figures.py      # draw figures/fig01…fig13.png from the JSON
python -m pytest tests # unit tests: sieve, bit table, wheel-model theorems
```

  Module                       What it does                                                                                             Key functions
  ---------------------------- -------------------------------------------------------------------------------------------------------- -------------------------------------------------------------
  `sieve.py`                   Segmented odd-only Sieve of Eratosthenes to $2^{32}$                                                        `primes_upto`, `cached_primes`
  `bits.py`                    1-bit-per-odd primality table, chunked vectorised lookup                                                 `PrimeBits.contains`
  `numtheory.py`               li, R(x), C_2, singular series, Hardy--Littlewood and Goldbach integrals, Bateman--Horn constants        `li`, `riemann_R`, `singular_series`
  `wheel.py`                   The wheel model: kernel M_k by FFT, exact T_W(ρ) (formula (2)), first-order B_W, Monte Carlo simulator   `kernel`, `wheel_T`, `wheel_T_many`, `simulate_wheel_model`
  `experiments.py`             Experiments E1--E8 (§§4--13), each returning JSON-ready results                                          `exp_counting` ... `exp_explicit_formula`
  `run_all.py`, `figures.py`   Orchestration and plotting                                                                               ---

**Tests.** The test suite checks the sieve against a reference implementation and the published π(10\^k). It checks the bit table against trial division, the FFT kernel against a brute-force kernel, and formula (2) against a direct geometric series. It checks Theorem 1\'s closed form (3), Theorem 2\'s universal diagonal for 16 wheels, Proposition 4\'s symmetry, and Proposition 5 on real primes.

**Design notes.** Memory, not time, was the binding constraint: 203 million primes take 813 MB. Every pass over the full array therefore runs in chunks of $2^{22}$--$2^{23}$ entries, and the prime-pair scan streams through the bit table instead of building 64-bit copies. Local statistics use log-windows so that the variation of ρ with x is resolved. The wheel model is evaluated at each window\'s mean ln p.
