# Binary controls under symmetric telegraph noise

[Research note (PDF)](paper.pdf) · [Supplement (PDF)](supplement.pdf) · [Note source](paper.tex) · [Supplement source](supplement.tex) · [中文摘要](#中文摘要)

This repository studies how many cumulants distinguish binary controls and how to reconstruct every control with exactly the same response. It contains an AI-assisted working paper and executable checks. It has not undergone external peer review.

For a stationary symmetric two-state Markov chain with nearest-neighbor correlation $r$, we compare equal-length sign words through

$$W_s(g,r)=\mathbb E\exp\left(ig\sum_{j=1}^n s_j X_j\right).$$

## Results

* **Pointwise separation at every even order.** For every $k\ge1$ the supplement gives two balanced words of length $4\cdot6^{k-1}$ whose first unequal cumulant has order $2k$ simultaneously for every $0<|r|<1$. Hence no finite cutoff works over unbounded lengths, even for a fixed such $r$. At fixed length $n$, orders through $2\lfloor n/2\rfloor$ suffice.
* **Why the last reversal matters.** The original substitution raises the first unequal order by two as a polynomial identity in $r$. Its length-72 example first differs at order ten at $r=\sqrt{(\sqrt5-1)/2}$, although it first differs at order six generically. The supplement uses a balanced seed and reverses both inputs in the last step to avoid such exceptions.
* **An explicit pair.** The balanced 54-slot words below agree through fourth order for all $r$, yet differ in sixth order at every $0<|r|<1$. The length is an upper bound, with 28 the computational lower bound.
* **Full response classes.** The reciprocal-factor description and candidate count use standard spectral factorization. The realization theorem proves that every allowed flip of the **bivariate integer** polynomial gives a single valid sign word for all parameter values. Arbitrary roots of a numerical specialization do not come with this guarantee.
* **Affine structure.** The supplement proves that each non-self-reciprocal pair of irreducibles occurs at most once in total. With $d$ pairs and the first sign fixed, the class has $2^d$ words. Encoding negative signs by ones makes the class an affine space over $\mathbb F_2$.

Read the three blocks on each line consecutively.

```text
A = ++++--++++------++ +-+--++-+--+-+-++- ----++----++++++--
B = --++++--++++++---- -++-+--++-+-+--+-+ ++----++------++++
```

## Reproduce the checks

Use Python 3.10 or newer with assertions enabled. The following commands use only the standard library.

```bash
python results.py
python paths.py
python exceptional.py
python uniform.py
python uniform.py 3
```

The first script uses polynomial transfer and signed bond subsets. The second starts from the literal words, counts paths by flip count and signed sum, and checks raw moments by a separate recurrence. The third checks the pointwise exception by polynomial reduction. The fourth checks every raw moment polynomial up to the target order for the first four balanced constructions, through length 864, and affine closure in all 2,137 classes through length 12. The last command prints the longer, 144-slot sixth-order pair from the general construction.

```bash
python -m pip install sympy numpy
python partners.py "++-++---+"
python partners.py --test
python orbits.py
python scan27.py
```

The first example produces four words with the first sign positive. The orbit check compares all 4,095 such inputs through length 12 to direct edge-subset grouping. It also covers repeated factors and a length-36 example. The last command is an independent exhaustive search using NumPy and path counts. Allow at least 256 MiB of free memory. Its expected final totals are 67,125,246 representatives up to sign and reversal, 21,707 candidates after filtering, 1,001 equal-autocorrelation pairs, 563 pairs matching through fourth order and 563 matching fully. These calculations are separate from the proofs for arbitrary lengths.

Rebuild the two PDFs with `tectonic paper.tex` and `tectonic supplement.tex`. Section 7 of the original note identifies relevant prior work and open questions. The model uses discrete samples and ideal binary modulation. No experimental performance claim is made.

## 中文摘要

本文研究离散平稳对称电报噪声。[首版](paper.pdf)证明了关于相关系数的多项式升阶公式，特定参数上可能出现额外消零。[补充稿](supplement.pdf)给出更强的结论。对任意正整数 $k$，都有一对长度 $4\cdot6^{k-1}$ 的平衡序列，同时在所有 $0<|r|<1$ 上恰好从第 $2k$ 阶开始可辨。因此即使固定这样的相关系数，只要不限制长度，也不存在统一的有限判别阶数。针对六阶，首版另有更短的 54 槽平衡构造。四阶完备性反例的最短长度目前介于 28 和 54 之间，下界来自穷举。

完整响应分类沿用已有的互反因子分配与计数。本文证明每一种允许的二元整系数因子反转均对应一条在所有参数上同时有效的正负号序列。补充稿进一步证明，固定首符号后，每个全响应等价类都是二元仿射子空间。研究稿和验证程序经 AI 辅助制作，尚未经过外部同行评审。
