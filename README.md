# Cumulant separation and exact response classes for binary controls under telegraph noise

**kanami-strinova** · Ten English preprints and a research note · 17 December 2026

**[Binary autocorrelation classes at deficit one and a rank test for tensor decomposition (PDF, 9 pages)](deficit.pdf)** · [LaTeX source](deficit.tex) · [Verification](#deficit-one-checks)

**[Simultaneous reversals and three-row descent for telegraph responses (PDF, 11 pages)](stack.pdf)** · [LaTeX source](stack.tex) · [Verification](#three-row-checks)

**[Polynomial-length separation of telegraph responses and a rigidity theorem for odd lengths (PDF, 11 pages)](doubling.pdf)** · [LaTeX source](doubling.tex) · [Verification](#doubling-and-odd-stack-checks)

**[Interval constraints for telegraph response classes (PDF, 12 pages)](orientations.pdf)** · [LaTeX source](orientations.tex) · [Verification](#orientation-checks)

**[Exact separation orders for matched ternary controls (PDF, 9 pages)](depth.pdf)** · [LaTeX source](depth.tex) · [Verification](#depth-checks)

**[A uniform cumulant cutoff from large autocorrelation classes (PDF, 14 pages)](cutoff.pdf)** · [LaTeX source](cutoff.tex) · [Verification](#cutoff-checks)

**[Finite cumulant classes of binary controls under telegraph noise (PDF, 15 pages)](finite.pdf)** · [LaTeX source](finite.tex) · [Verification](#finite-cumulant-checks)

**[Large classes of binary words with identical autocorrelation or telegraph response (PDF, 24 pages)](extremal.pdf)** · [LaTeX source](extremal.tex) · [Verification](#large-class-checks)

**[Peak contrast, length bounds and product structure for binary telegraph controls (PDF, 10 pages)](structure.pdf)** · [LaTeX source](structure.tex) · [Verification](#research-note-checks)

**[Read the unified manuscript (PDF, 14 pages)](manuscript.pdf)** · [LaTeX source](manuscript.tex) · [Reproducibility](#reproducibility) · [中文摘要](#中文摘要)

**[Length, contrast and identifiability of binary controls under telegraph noise (PDF, 13 pages)](extensions.pdf)** · [LaTeX source](extensions.tex) · [Follow-up checks](#follow-up-checks)

For a stationary symmetric two-state Markov chain with nearest-neighbor correlation $r$, we compare equal-length sign words through

$$W_s(g,r)=\mathbb E\exp\left(ig\sum_{j=1}^n s_j X_j\right).$$

How many cumulants are needed to distinguish two responses? Which words have identical responses for **all** couplings and correlations?

## Exact classification at deficit one

[Theorems 1 and 2](deficit.pdf) give **$K_1=2$**. Fix the first sign, keep distinct reversals, and suppose at least $2^{a-1}$ length-$3^a$ words share an autocorrelation. Within that class the fourth cumulant, as a polynomial in the correlation, determines the entire telegraph response. At length 27 some pairs require fourth order.

The largest class has $2^a$ words. In every class of exactly half that size, removing all free ternary digits leaves either one palindromic triple or one nonseparable $3\times3$ sign table that differs from its normalized reversal. The table's two positions may be adjacent or separated.

For $a\ge1$ the numbers of autocorrelation and full response classes of size at least $2^{a-1}$ are

$$A_1(a)=1+2a+114\binom{a}{2},\qquad T_1(a)=1+2a+114(a-1)+12\binom{a-1}{2}.$$

At arbitrary deficit, Theorem 6 gives a rank condition on the sign changes caused by reversing low factors. It must hold at every indicated cut in a shortest counterexample to a linear bound. **The growth of $K_t$ for general $t$ remains open.** The preprint received AI-assisted internal review and has not undergone external peer review.

## Simultaneous reversals and three-row descent

At length $3^a$, let $t=a-\log_2|\mathcal A(s)|$ be the deficit in the size of the normalized autocorrelation class. Write $\nu$ for half the first unequal cumulant order as a polynomial in the correlation, taking $\nu=\infty$ for full equality.

**[Theorem 1](stack.pdf) excludes an entire family of shortest counterexamples.** Suppose the two ternary positions immediately below the highest digit each supply a free factor $(1,\pm1,-1)$. Compare the word to **any** autocorrelation partner. If $t+1<\nu<\infty$, a shorter pair exists with finite index $\nu'$ and deficit $t'$ satisfying

$$t'\le t,\qquad \nu\le \nu'+\min\{1,t-t'\}.$$

Thus a shortest counterexample to $\nu\le1+Ct$ for any fixed $C\ge1$ cannot have these positions. The proof allows simultaneous changes below and within the gap, even when the three rows have different autocorrelations.

For an odd number of odd-length rows with aligned symbols and a gap of at least two free digits, Theorem 2 gives an exact formula under a coprimality or common-autocorrelation hypothesis. Theorem 3 treats the remaining reciprocal three-row case with unequal row autocorrelations. Reversing a nonempty proper subset of the gap there first separates the outputs at cumulant four or six. A length-243 example changes all three rows and first separates at six.

**The general bound $K_t=O(t)$ remains open.** Shortening can lead to a word without the required free positions. Several independent upper factors can also obstruct alignment. This AI-assisted preprint has not undergone external peer review.

## Polynomial length and odd stacks

[Theorem 1](doubling.pdf) gives balanced binary controls of **polynomial length for every prescribed first unequal cumulant**. Let $\nu=k$ mean the first unequal cumulant has order $2k$ as a polynomial in the correlation. In particular $k\ge2$ gives identical aperiodic autocorrelation.

The ordinary lift sends $(n,k)$ to $(6n,k+1)$. A new four-block identity sends it to $(36n,2k+1)$. Reading the bits of $k+1$ gives

$$n=O(k^{\log_2 216}),\qquad n=4\cdot36^j\quad\text{when }k=2^{j+1}-1.$$

For example, two doublings give $5\,184$ slots and first separation at cumulant fourteen. The same pair works simultaneously for $0<|r|\le1/2$. For any prescribed $0<\rho<1$, repeating each slot $\lceil\log(1/2)/\log\rho\rceil$ times covers $0<|r|\le\rho$. The result concerns exact separation and gives no lower bound on the measured contrast.

**Odd-length rigidity (Theorem 4 and Corollary 6).** Stack an odd number of odd-length rows with identical autocorrelations. Insert the same run of at least two ternary digits above each row, then change any nonempty subset of their orientations, keeping the rows fixed. If the earliest difference between rows has index $k$, the two resulting words have index exactly $k+1$. Full equality among the rows gives full equality of the two words. The theorem also covers one inserted digit under an additional hypothesis.

At length $3^a$, when the initial class has at least $2^{a-t}$ normalized words, these comparisons have finite index at most $1+K_{t-1}$ or full equality. Section 5.1 gives an example outside the disjoint matching family at length $2\,187$. **The general question $K_t=O(t)$ is open.** Arbitrary pairs may change both the rows and the gap, or have rows with different autocorrelations. The doubling construction has even output length. This AI-assisted preprint has not undergone external peer review.

## Interval constraints for telegraph response classes

[Theorem 1](orientations.pdf) allows all paired tables and free digits to reverse simultaneously. Use $t$ disjoint pairs of ternary positions with at least four free positions between consecutive endpoints. Each pair carries a $3\times3$ sign table of rank greater than one, whose simultaneous row and column reversal equals neither the original table nor its negative. A free position carries $(1,\pm1,-1)$.

To compare two words, mark positions by whether they were reversed, using one bit for both endpoints of each pair. A pair has a **conflict** if a different bit occurs strictly between its endpoints. Its depth $d_p$ is one if two rows have different autocorrelations. Otherwise take one plus the smallest depth of any pair strictly covering its lower endpoint. An empty minimum is infinite.

$$\nu=1+\min_{p\text{ with a conflict}}d_p.$$

Finite $\nu$ means first unequal cumulant $2\nu$. Infinite $\nu$ means equal full responses. For a cutoff through cumulant $2b+2$, join every pair of depth at most $b$ to the pair or free digit at each interior position. The reversal bits must be constant on connected components. With $c_b$ components, each truncated class has exactly $2^{c_b}$ words. **Every attainable finite order already occurs with a single free digit changed.**

For fixed $t\ge1$, the sharp bound $2t+2$ covers a fraction $1-O_t(1/a)$ of the autocorrelation classes of size at least $2^{a-t}$ at length $3^a$, sampled uniformly by class. Theorem 6 gives the limiting probability that even one pair requires the last order,

$$\frac{102\cdot12^{t-1}}{(2t-1)!!\,114^t}.$$

At $t=2$ this is $34/1083$ (about 3.14%). The probability uses the [earlier class count](extremal.pdf) and its small-factor input. The orientation criterion is independent of that count. **The uniform worst-case question $K_t=O(t)$ remains open** for the exceptional classes. All comparisons are identities in the correlation. The paper received AI-assisted internal review and has not undergone external peer review.

## Exact separation orders for matched ternary controls

[Theorem 1 of the depth paper](depth.pdf) gives a sharp linear bound inside a fixed set of oriented tables. Pair $2t$ ternary positions using $t$ admissible sign tables, leaving at least four free digits between consecutive endpoints. Hold the tables fixed. Each remaining digit supplies $(1,\pm1,-1)$. For arbitrary simultaneous changes at free positions $J$, the first unequal cumulant has order

$$2\left(1+\min_{j\in J}\mathrm{dep}(j)\right).$$

At position $j$ consider pairs $(l,r)$ with $l<j<r$. A pair whose rows have different autocorrelations offers depth one. A pair with equal row autocorrelations offers one plus the depth at $l$. Take the least offered depth, with an empty minimum equal to infinity. Infinite depth gives identical responses. **The maximum finite order is $2t+2$**, attained on an overlapping chain.

Each matched class has $2^t$ choices of table orientations. The fixed-table argument left up to $2^{t-1}$ possible full responses after agreement through cumulant order $2t+2$. The [orientation paper](orientations.pdf) reduces this to one.

For $0<\alpha<1$, Theorem 5 gives the exact limiting fraction of qualifying classes containing at least $2^{\lceil\alpha a\rceil}$ words that first separate pairwise at cumulant order $2t+2$. The fraction tends to

$$ (1-\alpha)^{2t}\frac{102\cdot12^{t-1}}{(2t-1)!!\,114^t}. $$

The depth paper also gives the limit without the first factor for fixed family sizes greater than $2^{t-1}$. The [orientation paper](orientations.pdf) extends this to every fixed size of at least two.

## A cutoff from the initial autocorrelation class

Fix the first sign to $+1$ when counting words, retaining distinct reversals. Write $\mathcal A(s)$ for the class sharing the aperiodic autocorrelation of $s$. Let $\mathcal J_k(s)$ fix the cumulants through order $2k$ as polynomials in $r$, and let $\mathcal T(s)$ fix the full response. Then $\mathcal J_1(s)=\mathcal A(s)$.

[Theorem 1 of the cutoff paper](cutoff.pdf) gives a finite $K_t$ for every fixed nonnegative integer $t$. At every length $3^a$,

$$|\mathcal A(s)|\ge 2^{a-t}\quad\Longrightarrow\quad \mathcal J_{K_t}(s)=\mathcal T(s).$$

The initial class size suffices even if only two words still agree at a higher order. The proof gives no explicit $K_t$. The earlier construction below requires $K_t\ge t+1$ for $t\ge1$. The statement concerns polynomial identities in $r$ and leaves open the minimum length needed for a prescribed first difference.

**Theorem 2** bounds the first finite difference for any pair sharing a set of removable ternary digits with at most a fixed number of digits left over. A removable digit supplies an independent factor $(1,\pm1,-1)$, whose orientation can differ between words. The proof uses rotations by roots of unity, algebraic independence of truncated power series and a Wronskian for changes of orientation deep inside a long run. Section 7 derives the required digits from the class size using [Fathi's Lemma A.1](https://doi.org/10.5281/zenodo.25112025). Theorem 2 is independent of that input. The preprint received AI-assisted internal review and has not undergone external peer review.

## Finite cumulant classes

[Finite cumulant classes of binary controls under telegraph noise](finite.pdf) studies a truncated class $\mathcal J_k(s)$, which records cumulants through order $2k$ as polynomials in the correlation. Fix the first sign and take length $3^a$. Then $\mathcal J_1$ is the autocorrelation class and $\mathcal T$ is the full response class.

* **Stabilization at the observed order (Theorem 1).** For each fixed integer $t\ge0$ there is a computable $K(t)$, independent of $a$, such that for every $k\ge K(t)$,

$$|\mathcal J_k(s)|\ge2^{a-t}\quad\Longrightarrow\quad \mathcal J_k(s)=\mathcal T(s).$$

This earlier result gives a computable but very large bound with the size condition checked after truncation. The [cutoff paper](cutoff.pdf) resolves the initial-class question left open there.

* **Delayed separation (Theorem 2).** Among autocorrelation classes of size at least $2^{a-t}$ sampled uniformly, the lower limit of the fraction containing a pair first distinguished at order $2t+2$ is at least

$$\frac{102\cdot12^{t-1}}{(2t-1)!!\,114^t}\qquad(t\ge1).$$

For $t=2$ the bound is $34/1083$ (about 3.14%) for first separation at order six. A family with overlapping ternary digit pairs gives a stronger statement. For any fixed $0<\alpha<1$, multiplying the bound by $(1-\alpha)^{2t}$ gives a lower bound for classes containing at least $2^{\lceil\alpha a\rceil}$ words with that same order for every distinct pair.

## Largest classes and the number of large classes

Fix the first sign to $+1$, retaining distinct reversals. The full telegraph class fixes the response for every coupling and correlation. The autocorrelation class fixes only the ordinary aperiodic autocorrelations.

* **Sharp bound.** Each full telegraph class has $2^d$ members with $3^d\le n$. At odd lengths the same holds for an autocorrelation class. Equality in either result occurs exactly for the single class of iterated products of the three-slot words $(+,+,-)$ and $(+,-,-)$. The proof adapts the small-factor classification and projection argument from [K. Fathi's preprint on substring records](https://doi.org/10.5281/zenodo.25112025).
* **Near the maximum.** At length $3^a$, let $A_t(a)$ and $T_t(a)$ count autocorrelation and telegraph classes, respectively, of size at least $2^{a-t}$. For fixed integer $t\ge 1$ and $a\to\infty$, Theorem 1 gives

$$A_t(a)\sim\frac{57^t}{t!}a^{2t},\qquad T_t(a)\sim\frac{6^t}{t!}a^{2t}.$$

Both counts eventually agree with polynomials of degree $2t$. Among qualifying autocorrelation classes, the fraction left intact by the full response tends to $(2/19)^t$. For example, at length 27 the counts at threshold four are 349 and 247. The limiting fraction concerns growing lengths.

* **What makes the counts different?** The leading configurations pair ternary positions. Of 114 admissible two-dimensional autocorrelation classes on a pair, 12 have equal row autocorrelations. For sufficiently separated positions, exactly those 12 choices per pair survive the telegraph test. The argument includes crossing pairs.

* **Uniform cumulant cutoff for large classes (Theorem 8).** At length $3^a$, suppose **one** of the words belongs to a full telegraph class of size at least $2^{a-t}$. Then there is a computable $K_t$, independent of $a$, such that agreement through cumulant order $2K_t$ forces identical full response against any other word. Equality here is polynomial in the correlation. The bound is very large. The proof also gives a finite counting procedure for $T_t(a)$ by separating fixed and variable gaps between retained digits.
* **When fourth order suffices (Theorem 12).** For a single admissible pair separated by $g\ge1$ removable ternary digits with every other digit removable, 12 of the 114 autocorrelation classes stay intact. Each of the other 102 splits into exactly $2^g$ full classes, already distinguished at fourth order. Thus, among the $A_1(a)$ autocorrelation classes sampled uniformly, the fraction in which fourth order determines the full partition tends to one.

The general even-length autocorrelation bound remains open. The eventual polynomial counts in $a$ do not settle the minimum control length for a prescribed first difference.

## Research note

Throughout the note, the first unequal cumulant has order $2k$ **as a polynomial in the correlation**. A zero at a particular correlation can delay the difference there.

* **Best coupling for the balanced family.** For $N=4\cdot6^{k-1}$, fixed $0<|r|<1$, common variance $V$ and $D_k=\Delta\kappa_{2k}/(2k)!$, Theorem 2 gives the relative asymptotic formula

$$\sup_g|\Delta W|\sim |D_k|\left(\frac{10k}{3eV}\right)^k,\qquad |g_{\rm opt}|\sim\sqrt{\frac{10k}{3V}}\quad (|g_{\rm opt}|\le\pi/2).$$

The peak has $N$-th root tending to $|r|^{1/5}$. The effective variance $3V/5$ comes from this particular recursion. For general pairs with polynomial matching and $k\ge2$, Proposition 1 gives $\sup_g|\Delta W|\le 2|r|^{2k}$.

* **Length and arithmetic.** Theorem 4 improves the necessary length to $n>5.928678k-3.591$ for $k\ge2$. Theorem 5 gives the sharp universal divisor $2^{2k-1}$ of every coefficient of the response difference. Section 3.1 gives a realizable difference whose higher powers cannot be realized at any length. The [doubling paper](doubling.pdf) resolves the polynomial-length existence question.
* **Product controls.** In $A\otimes U$, the signs of $A$ select copies of $U$ or $-U$. At fixed factor lengths, the first difference of two such products occurs at the earlier of the two factor differences. Theorem 6 also proves that every full response partner has the same block shape. With the first signs normalized, the two factor classes can be chosen independently.

All manuscripts are AI-assisted and have not undergone external peer review.

## Results of the second preprint

* **Earlier length bound.** Theorem 1 gives $n\ge4.56956k-0.863$ for $k\ge2$ and a divisibility constraint. The research note above strengthens both results.
* **Peak coherence.** For fixed $0<|r|<1$ and fixed $k\ge2$, matching all lower orders implies $\sup_g|\Delta W|=O_{r,k}(N^{1-k})$. Signed repetitions of balanced pairs attain this scale along multiples of the block length, while their first unequal cumulant grows linearly in the copy count. Theorem 2 separately gives a bound exponential in $k$ that holds for every length.
* **Changing the length budget.** Repeating an $n$-slot block $n$ times gives $N=n^2$ slots. Along the growing-order family, the first unequal cumulant then decays as $\exp(-\Theta_r(\sqrt N))$. The coefficient per slot stays within constant factors of the original one.
* **Continuous time.** Theorem 6 treats any fixed nonempty finite weighted sum of independent stationary symmetric telegraph processes with positive rates and nonzero real weights. Exact integrated coherence over an interval of couplings near zero determines the full discrete response polynomial. Section 5.3 gives a three-state counterexample to extending this equivalence to all finite-state chains. Section 6 treats fixed total duration.

The second preprint discusses transfer matrices, factorization over independent sources and fixed-order Edgeworth expansions with references.

## Main results of the first paper

* **Pointwise separation (Theorem 1).** For every $k\ge1$ a single pair of balanced words of length $N_k=4\cdot6^{k-1}$ first differs at cumulant order $2k$ simultaneously for all $0<|r|<1$. Thus no finite cutoff works over unbounded lengths, even for fixed such $r$. At fixed length $n$, orders through $2\lfloor n/2\rfloor$ suffice.
* **Size of the first difference (Corollary 5).** For this construction and fixed $0<|r|<1$, the $N_k$-th root of $|\Delta\kappa_{2k}|$ tends to $|r|^{1/5}$. The leading difference decays exponentially in length. This result concerns the first unequal cumulant. It does not quantify a finite-coupling measurement.
* **Binary realization (Theorem 2).** Every allowed reciprocal choice in the **bivariate integer** factorization of the auxiliary polynomial $G_s(r,z)$ is realized by a single sign word for all parameters. Factorization precedes numerical specialization.
* **Affine structure (Theorem 3 and Corollary 9).** Each non-self-reciprocal irreducible pair occurs at most once in total. Under binary encoding, a full response class with first sign positive is an affine space of size $2^d\le\lfloor(n+1)/2\rfloor$, where $d$ counts these pairs.

Section 1.2 discusses prior results on spectral factorization, substring reconstruction and noise spectroscopy. Section 6.1 gives counterexamples to omitting the final reversal. The discrete sampling model assumes ideal sign modulation. AI tools assisted with the research, code and writing. The preprint has not undergone external peer review.

## A shorter sixth-order pair

Read the three blocks on each line consecutively. These balanced 54-slot controls agree through fourth order at every correlation and differ at sixth order for all $0<|r|<1$. The shortest fourth-order counterexample has length between 28 and 54 inclusive. The lower bound uses exhaustive computation.

```text
A = ++++--++++------++ +-+--++-+--+-+-++- ----++----++++++--
B = --++++--++++++---- -++-+--++-+-+--+-+ ++----++------++++
```

## Reproducibility

Run the commands from the repository root with Python 3.10 or newer and assertions enabled.

### Deficit-one checks

~~~bash
python deficit_checks.py
~~~

[The standard-library script](deficit_checks.py) reconstructs 320 possible factor and mask pairs by exact rational elimination. It checks the nine-slot continuations using both directed graphs and matrix ranks, scans all 8,191 nonzero symmetric masks with zero endpoints at length 27, and groups the predicted classes by exact response polynomials for $a=1,2,3$.

### Three-row checks

~~~bash
python stack_checks.py
python stack_examples.py
~~~

[Rank and coefficient certificates](stack_checks.py) cover 33 signed masks and the four weights in Lemma 5. [Exact integer tests](stack_examples.py) check all 3,520 within-class pairs among 1,024 normalized length-81 words with the specified two free positions, plus 276 further comparisons through length 6,561. Keep [chain_checks.py](chain_checks.py) in the same directory. The output comparison uses signed edge subsets independently of the row matrices.

### Doubling and odd-stack checks

~~~bash
python doubling_checks.py
python odd_gap_checks.py
~~~

[The doubling checks](doubling_checks.py) verify the universal polynomial identity, 168 full integer comparisons and 256 modular tests through $k=64$. [The odd-stack checks](odd_gap_checks.py) cover the determinants, 33 integer comparisons, the length-2187 example, and 66,592 modular comparisons. Run with [depth_checks.py](depth_checks.py) and [chain_checks.py](chain_checks.py) in the same directory. Agreement at one modular evaluation cannot establish a polynomial identity.

To generate a small pair in Python, use `from doubling_checks import words` and then `x, y = words(7)`. For large orders inspect `list(recipe(k))` after importing `recipe` from the same module. Materializing the full words can use substantial memory.

### Orientation checks

~~~bash
python orientation_checks.py --full
~~~

[orientation_checks.py](orientation_checks.py) imports [depth_checks.py](depth_checks.py). It checks the reflected-pair minor modulo 11, the component and attainable-order formulas on 32,054 typed matchings, and 100 exact comparisons at lengths 81 and 243. It also checks all 16 masks below a reflected inner pair at five depths. The full run adds 8,640 cross-table and 180 chain comparisons at a modular correlation through degree six. Short exact examples intentionally use smaller gaps. Sampled comparisons may repeat and modular ties cannot prove polynomial equality. Omit `--full` for smaller modular samples.

### Depth checks

~~~bash
python depth_checks.py
~~~

[depth_checks.py](depth_checks.py) verifies the 16-column minor modulo 11, the cut and chain calculations on 32,054 typed matchings through $t=5$, all 228 normalized admissible tables, 228 complete integer comparisons at length 27, three integer comparisons through degree six at length 243, and 140 modular comparisons at lengths up to $3^{88}$. Some tests also try closer spacings than the theorem requires. Equal residues cannot certify an identity.

### Cutoff checks

~~~bash
python -m pip install sympy
python rotation_checks.py
python elimination_checks.py
~~~

| Program | Independent check |
|---|---|
| [rotation_checks.py](rotation_checks.py) | Symbolic digit and Jacobian identities, ten steps of the linear recurrence, Lie ranks through degree 12, and 398 phase determinant checks |
| [elimination_checks.py](elimination_checks.py) | For 256 balanced products in each of 16 cases, direct modular lower bounds match the grouped upper bounds of 84 or 182 |

These finite checks exercise parts of the proof. The uniform conclusion uses the algebraic argument in the paper.

### Finite cumulant checks

~~~bash
python jet_checks.py
python chain_checks.py --all-orientations
~~~

| Program | Independent check |
|---|---|
| [jet_checks.py](jet_checks.py) | Rank 24 in eight finite-field cases and two truncated slot-product comparisons up to length 4,782,969 |
| [chain_checks.py](chain_checks.py) | All 4,896 orientations of the compact 243-slot family, further exact edge-subset checks at lengths 243 and 2,187, and modular witnesses through length 177,147 |

Distinct residues certify a difference. Agreement at a single evaluation cannot prove polynomial equality.

### Large class checks

~~~bash
python -m pip install sympy
python odd_classes.py
python quotient_checks.py
python ternary_checks.py
python fourth_checks.py
python descent_checks.py
python gap_checks.py --full
~~~

| Program | Independent check |
|---|---|
| [odd_classes.py](odd_classes.py) | Factor graph versus all 1,365 normalized odd-length words through length 11, grouping of full response factors and longer examples |
| [quotient_checks.py](quotient_checks.py) | Rational checks for finite branches and sampled gap inequalities of Fathi's Appendix A. The classification of infinite series is a cited input |
| [ternary_checks.py](ternary_checks.py) | All 256 normalized three-by-three matrices, separated pairs and all 12,996 crossing configurations of the stated length-81 template |
| [fourth_checks.py](fourth_checks.py) | Fourth-order polynomials and leading differences for all 14,136 words of the one-pair templates through length 243 |
| [descent_checks.py](descent_checks.py) | Coefficients and determinant for levels 2 through 20 and 507 comparisons certifying upper bounds on the order of a difference |
| [gap_checks.py](gap_checks.py) | Two successive gaps, 309 exact groups on 704 words of length 243 with `--full`, and single-point modular comparisons at lengths 19,683 and 177,147 |

For the full length-27 counts, run [scan27.py](scan27.py) as documented below and see Section 8 of the large-class paper.

### Research note checks

The first three programs use the standard library.

~~~bash
python arithmetic_checks.py
python product_checks.py
python peak_profile.py
python -m pip install mpmath
python direct_peak_audit.py
~~~

| Program | Independent check |
|---|---|
| [arithmetic_checks.py](arithmetic_checks.py) | Rational certificates for both length constants, the power example, exhaustive divisibility through length 20 and selected longer pairs |
| [product_checks.py](product_checks.py) | Product classes among all 4,095 normalized words through length 12, 6,438 comparisons of the leading formula and longer examples through 2,916 slots |
| [peak_profile.py](peak_profile.py) | Normalized difference recursion through $k=12$ with an independent exact check through $k=4$ at a fixed rational tangent |
| [direct_peak_audit.py](direct_peak_audit.py) | Integer Taylor coefficients and high-precision direct subtraction for Table 1, repeated with 70 more decimal digits |

The two peak programs evaluate one coupling with $\tan^2g=10k/(3V)$ for each row. They check the numerical illustration. The maximization argument is analytic.

### Follow-up checks

```bash
python valuation.py
python repetition_checks.py
python joint_paths.py
python continuous_checks.py
```

| Program | Independent check |
|---|---|
| [valuation.py](valuation.py) | Expansion at unity, divisibility, and length inequalities through length 18 and in selected longer pairs |
| [repetition_checks.py](repetition_checks.py) | Integer-scaled raw moments, variance and repetition formulas, and the table at the predicted coupling |
| [joint_paths.py](joint_paths.py) | Eight-state generator with rational series remainder bounds for three independent sources |
| [continuous_checks.py](continuous_checks.py) | Exact integrated three-state fourth-order counterexample and high-precision fixed-duration ratios |

### First paper checks

```bash
python results.py
python paths.py
python exceptional.py
python uniform.py
python order10.py
python uniform.py 3
```

| Program | What it checks |
|---|---|
| [results.py](results.py) | Transfer, signed edge subsets, the 54-slot formula and substring comparisons |
| [paths.py](paths.py) | Path counts and an independent raw moment recurrence |
| [exceptional.py](exceptional.py) | The exceptional 72-slot pair at a root of $r^4+r^2-1$ |
| [uniform.py](uniform.py) | Raw moments through the target order up to length 864 and affine closure up to length 12 |
| [order10.py](order10.py) | Exact signed edge sums through length 5,184, plus the 144-slot failure at a root of $r^8+r^4-1$ when the final reversal is omitted |

The last command prints the 144-slot sixth-order pair from Theorem 1. Pass another integer from 1 through 7 to print a different order.

### Factorization and enumeration

```bash
python -m pip install sympy numpy
python partners.py "++-++---+"
python partners.py --test
python orbits.py
python scan27.py
```

The first example produces four words with first sign positive. The orbit check compares all 4,095 such inputs through length 12 to direct edge-subset grouping and includes repeated factors and a length-36 case. The NumPy scan needs about 256 MiB of free memory. It finds 67,125,246 representatives up to sign and reversal, 21,707 candidates after filtering and 1,001 equal-autocorrelation pairs. Of those, 563 match through fourth order and all 563 agree fully.

### Independent path-count check

Use a C++17 compiler with assertions enabled. Allow about 1 GiB of free memory. On Windows with MinGW use `affine27.exe` as the output name and pass `./affine27.exe` to Python.

```bash
g++ -std=c++17 -O3 affine27.cpp -o affine27
./affine27
python factor_paths.py ./affine27
```

[affine27.cpp](affine27.cpp) uses the path-count polynomial of Section 6.3. Modular evaluation is a necessary filter and every tie is resolved exactly. Across lengths 1 through 27 it finds 67,124,686 classes of 134,217,727 words with first sign positive. All classes pass affine closure. [factor_paths.py](factor_paths.py) invokes the compiled binary with `--classes`, recomputes conditional path polynomials for all 2,236 words in the 558 classes of size at least four, and compares every factor choice with the expected class.

### Manuscript and earlier versions

Rebuild each PDF by passing its source to Tectonic, for example `tectonic deficit.tex`. The [deficit-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/deficit-2026-12-17) tag adds the classification at deficit one and the general rank test. The [stack-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/stack-2026-12-17) tag adds the three-row descent theorem and simultaneous changes. The [doubling-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/doubling-2026-12-17) tag adds the polynomial-length construction and odd-stack theorem. The [orientations-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/orientations-2026-12-17) tag gives the all-orientation criterion and the exact single-pair limit. The [depth-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/depth-2026-12-17) tag adds the sharp bound for fixed tables and the exact family-size limit. The [cutoff-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/cutoff-2026-12-17) tag adds the initial-class cutoff and its checks. The [finite-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/finite-2026-12-17) tag adds the truncated-class theorem and crossing construction. The [stabilization-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/stabilization-2026-12-17) tag includes the full-class cutoff, eventual polynomiality and fourth-order classification. The [extremal-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/extremal-2026-12-17) tag preserves the earlier 14-page large-class paper and its checks. The [results-2026-12-17](https://github.com/kanami-strinova/telegraph-response/tree/results-2026-12-17) tag preserves the preceding three-document version. For a reproducible citation, include the Git commit identifier of the version consulted.

```bibtex
@misc{kanami2026deficit,
  author = {{kanami-strinova}},
  title = {Binary autocorrelation classes at deficit one and a rank test for tensor decomposition},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/deficit-2026-12-17/deficit.pdf}
}

@misc{kanami2026stack,
  author = {{kanami-strinova}},
  title = {Simultaneous reversals and three-row descent for telegraph responses},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/stack-2026-12-17/stack.pdf}
}

@misc{kanami2026doubling,
  author = {{kanami-strinova}},
  title = {Polynomial-length separation of telegraph responses and a rigidity theorem for odd lengths},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/doubling-2026-12-17/doubling.pdf}
}

@misc{kanami2026orientations,
  author = {{kanami-strinova}},
  title = {Interval constraints for telegraph response classes},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/orientations-2026-12-17/orientations.pdf}
}

@misc{kanami2026depth,
  author = {{kanami-strinova}},
  title = {Exact separation orders for matched ternary controls},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/depth-2026-12-17/depth.pdf}
}

@misc{kanami2026cutoff,
  author = {{kanami-strinova}},
  title = {A uniform cumulant cutoff from large autocorrelation classes},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/cutoff-2026-12-17/cutoff.pdf}
}

@misc{kanami2026finite,
  author = {{kanami-strinova}},
  title = {Finite cumulant classes of binary controls under telegraph noise},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/finite-2026-12-17/finite.pdf}
}

@misc{kanami2026extremal,
  author = {{kanami-strinova}},
  title = {Large classes of binary words with identical autocorrelation or telegraph response},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/stabilization-2026-12-17/extremal.pdf}
}

@misc{kanami2026structure,
  author = {{kanami-strinova}},
  title = {Peak contrast, length bounds and product structure for binary telegraph controls},
  year = {2026},
  note = {Research note, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/results-2026-12-17/structure.pdf}
}

@misc{kanami2026contrast,
  author = {{kanami-strinova}},
  title = {Length, contrast and identifiability of binary controls under telegraph noise},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response/blob/main/extensions.pdf}
}

@misc{kanami2026telegraph,
  author = {{kanami-strinova}},
  title = {Cumulant separation and exact response classes for binary controls under telegraph noise},
  year = {2026},
  note = {Preprint, 17 December 2026},
  url = {https://github.com/kanami-strinova/telegraph-response}
}
```

The earlier [research note](paper.pdf) ([source](paper.tex), [first commit](https://github.com/kanami-strinova/telegraph-response/commit/0fab17b953031de17dfe1af82af567e7541cf94e)) and [supplement](supplement.pdf) ([source](supplement.tex), [second commit](https://github.com/kanami-strinova/telegraph-response/commit/051c89f4d55e9d4478b15a28eda304bc79456025)) remain available. The unified paper supersedes both and has its own theorem numbering.

## 中文摘要

[亏损一的完整分类与张量分解秩判据](deficit.pdf)证明 **$K_1=2$**。对任意 $3^a$ 长度，固定首符号后，若至少 $2^{a-1}$ 条序列共享同一自相关，则类内第四阶累积量关于相关系数的多项式已能确定全阶电报响应。长度 27 时确实存在必须用到第四阶的序列对。

大小恰为最大值一半的类，在移除全部自由位后，只会剩一个回文三元组或一张不可分离且与归一化反转不同的双位符号表。两位可以相邻，也可以分隔。对 $a\ge1$，达到上述阈值的自相关类和全响应类分别恰有 $1+2a+114\binom{a}{2}$ 和 $1+2a+114(a-1)+12\binom{a-1}{2}$ 个。定理 6 给出了任意亏损下最短反例必须满足的秩条件。一般的 $K_t=O(t)$ 仍未解决。

[同步反转与三行归约](stack.pdf)处理长度 $3^a$、最高位下方连续两个位置都是自由位的全部自相关伙伴。令 $t=a-\log_2|\mathcal A(s)|$，首差指标 $\nu$ 为首次不同的累积量阶数的一半。若 $t+1<\nu<\infty$，一定存在更短的等自相关序列对，亏损 $t'\le t$，有限首差满足 $\nu\le\nu'+\min\{1,t-t'\}$。因此对任意固定 $C\ge1$，若 $\nu\le1+Ct$ 存在有限首差反例，最短反例不可能具有这两个自由位。

允许下层和间隔位同时改变，也允许各行自相关不同。三行自反且行间自相关不同的情形下，只反转间隔中非空真子集时，首差必在第四或第六阶。另有一个长度 243 的例子，三条下层序列全部改变，到第六阶才分开。多上层因子无法统一对齐，或缺少连续自由位的构型仍待解决。一般的 $K_t=O(t)$ 仍是开放问题。

[多项式长度构造与奇数长度刚性定理](doubling.pdf)解决了不限制长度形状时的多项式构造问题。对任意 $k\ge1$，存在两条平衡符号序列，首次在第 $2k$ 阶累积量分开，长度为 $O(k^{\log_2 216})$。四块恒等式把首差指标从 $k$ 提到 $2k+1$，长度乘以 36。若 $k=2^{j+1}-1$，只需 $4\cdot36^j$ 个槽。预先给定任意 $0<\rho<1$，长度再乘一个只依赖 $\rho$ 的常数，同一对序列便能在整个 $0<|r|\le\rho$ 上同时成立。尚未证明多项式长度下可用一对序列覆盖整个 $0<|r|<1$。

定理 4 说明，在奇数个同自相关的奇数长度子块上插入同一段至少两个三进制自由位，仅改变该段的任意非空一组方向时，首差指标恰好比子块之间的最早首差多一。若子块全阶相同，所得序列也全阶相同。在 $3^a$ 长度、初始自相关类至少为 $2^{a-t}$ 的条件下，推论 6 把这种有限首差限制在 $1+K_{t-1}$ 以内。第 5.1 节给出长度 2187 的非配对构型。倍增构造输出偶数长度，奇数定理仍有行与翻转位置的限制，一般的 $K_t=O(t)$ 仍未解决。

[电报响应等价类的区间约束](orientations.pdf)允许配对表和自由位同时翻转。在相邻端点间至少有四个自由位的匹配族中，把同一张表的两个端点标上相同的翻转位。如果一对端点之间出现不同的翻转位，就称该对有冲突。行自相关不全相同的配对深度为一，其余配对的深度等于覆盖其低端点的配对最小深度加一。空集取无穷。首差累积量阶数等于最浅冲突深度加一再乘二。没有有限深度的冲突时，两个响应全阶相同。

每个截断阶的等价类大小由连通分量数精确给出。所有可能的有限首差阶数，都能通过单独翻转一个自由位实现。固定 $t\ge1$，在长度 $3^a$、大小至少为 $2^{a-t}$ 的自相关类中按类等权抽样，有 $1-O_t(1/a)$ 比例的类满足整个类的首差累积量阶数一旦有限就至多为 $2t+2$。存在至少一对恰需最后一阶的极限概率为 $102\cdot12^{t-1}/((2t-1)!!\,114^t)$。当 $t=2$ 时为 $34/1083$。一般的最坏情形 $K_t=O(t)$ 仍未证明。

[配对构型的首差阶数](depth.pdf)给出了精确的线性界。在 $t$ 对三进制位构成的匹配中，相邻端点之间至少留四个自由位，固定各配对表的方向。任意多段自由位同时翻转时，首差累积量阶数为最小变化深度加一再乘二，最大有限值恰为 $2t+2$。深度可直接由配对位置及行自相关是否相同算出。

该稿定理 5 将指数规模序列族的概率下界提升为精确极限。对固定规模，该稿的结论要求规模大于 $2^{t-1}$，后续的[区间约束定理](orientations.pdf)已将这一限制放宽到至少两条。

[初始自相关类的统一判别阶数](cutoff.pdf)回答了上一稿留下的问题。固定非负整数 $t$，在长度 $3^a$ 下，若某条序列的普通非周期自相关类有至少 $2^{a-t}$ 个成员（固定首符号），则存在只依赖于 $t$ 的有限界 $K_t$。任何与它的累积量到 $2K_t$ 阶都一致的同长度序列，必与它全阶一致。比较按相关系数的多项式恒等式进行。无需假定高阶仍有很多序列相同。证明没有给出显式上界，已知 $t\ge1$ 时必有 $K_t\ge t+1$。

定理 2 对任意共享一组可删三进制位的序列对成立，只需剩余位数有界。证明用单位根旋转控制长间隔的泰勒系数，并用朗斯基行列式处理间隔内部稀疏的方向变化。由自相关类大小推出可删位条件时，使用了 [Fathi 预印本的引理 A.1](https://doi.org/10.5281/zenodo.25112025)。定理 2 独立于该引理。

[有限阶判别续稿](finite.pdf)把大类的判别条件推进到有限阶。长度为 $3^a$ 时，固定非负整数 $t$，存在只依赖于 $t$ 的有限界 $K(t)$。当 $k\ge K(t)$，若前 $2k$ 阶累积量一致的序列仍有至少 $2^{a-t}$ 条，它们全阶都相同。判别使用关于相关系数的多项式。这个较早的结论给出了可计算但很大的上界。

对每个固定正整数 $t$，在规模至少为 $2^{a-t}$ 的自相关类中，存在正比例的类能选出多条序列，前 $2t$ 阶相同，到 $2t+2$ 阶才两两分开。按类等权计数，$t=2$ 时需要六阶才能区分至少一对序列的类所占比例的下极限至少为 $34/1083$，约为 3.14%。

[极值与计数英文稿](extremal.pdf)证明，固定首符号后，每个全响应类均有 $2^d$ 个成员，且 $3^d\le n$。奇数长度下，普通非周期自相关类也满足此结论。等号只在三槽序列 $(+,+,-)$ 和 $(+,-,-)$ 的逐层张量积所形成的唯一等价类取得。证明采用 [Fathi 关于子串记录的预印本](https://doi.org/10.5281/zenodo.25112025)中的小因子分类和投影方法。

当 $n=3^a$、固定正整数 $t$ 时，成员数至少为 $2^{a-t}$ 的普通自相关类和全响应类的数量分别渐近于 $57^t a^{2t}/t!$ 和 $6^t a^{2t}/t!$。两种计数从某个 $a$ 起都恰为 $2t$ 次多项式。长度 27 时，至少有四个成员的两类记录分别有 349 和 247 个。一般偶数长度的普通自相关类上界仍未解决。

定理 8 给出了单边判别结论。只要一个序列所在的全响应类有至少 $2^{a-t}$ 个成员，就存在只依赖于 $t$ 的有限界 $K_t$，使任何同长度序列与它的累积量若到 $2K_t$ 阶都相同，则全阶相同。这里比较的是关于相关系数的多项式，所得界很大。定理 12 进一步证明，在只保留一对不相邻三进制位的主导构型中，四阶已经足够。若中间有 $g$ 个可删位，114 个自相关类中有 12 个全阶不分裂，其余 102 个各分成 $2^g$ 个全响应类。

[研究笔记](structure.pdf)将首差为第 $2k$ 阶的必要长度加强到 $n>5.928678k-3.591$（$k\ge2$），并证明响应差的每个整数系数都被 $2^{2k-1}$ 整除，这个统一公因子最优。上述首差按相关系数的多项式恒等式定义。后续的[倍增论文](doubling.pdf)给出了多项式长度构造。

对于原有平衡递归族，在固定 $0<|r|<1$、$k$ 增长时，最佳耦合满足 $|g|\sim\sqrt{10k/(3V)}$，其中 $V$ 为共同方差，耦合取基本区间内的代表。最大相干差的 $N$ 次方根仍趋于 $|r|^{1/5}$。对于固定内外层长度的克罗内克积控制，首差阶等于两层首差阶的最小值，所有全响应等价伙伴均保持原分块结构。

[英文续稿](extensions.pdf)给出长度下界 $n\ge4.56956k-0.863$。在固定非零内点相关系数、固定 $k\ge2$ 下，整块重复能线性放大首差累积量，优化耦合后的最大相干差则可达到 $N^{1-k}$ 的量级。若 $k$ 也增加，相干差有对所有长度统一成立的指数上界。连续时间下，任意固定有限组独立平稳对称电报源的加权和都保留完整等价类。更一般的三态链可以破坏该性质。

[合并英文稿](manuscript.pdf)研究离散平稳对称电报噪声。对每个正整数 $k$，存在同一对长度 $N_k=4\cdot6^{k-1}$ 的平衡控制序列，在所有 $0<|r|<1$ 上恰好从第 $2k$ 阶开始可辨。即使固定这样的相关系数，只要不限制长度，就不存在统一的有限判别阶数。对这族构造，首差累积量绝对值的 $N_k$ 次方根趋于 $|r|^{1/5}$。

对所有参数同时成立的完整响应分类，本文证明每种允许的二元整系数因子反转均由同一条符号序列实现。固定首符号后，每个全响应等价类都是二元仿射子空间。论文给出类大小上界，也列出了会导致错误推广的特殊参数。四阶完备性反例的最短长度仍在 28 到 54 之间。研究和写作经 AI 辅助，尚未经过外部同行评审。
