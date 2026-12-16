# Binary controls under symmetric telegraph noise

[Read the research note (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [中文摘要](#中文摘要)

This repository studies how many cumulants distinguish binary controls and how to reconstruct every control with exactly the same response. It contains an AI-assisted working paper and executable checks. It has not undergone external peer review.

For a stationary symmetric two-state Markov chain with nearest-neighbor correlation $r$, we compare equal-length sign words through

$$W_s(g,r)=\mathbb E\exp\left(ig\sum_{j=1}^n s_j X_j\right).$$

## Results

* **No uniform finite cutoff.** A substitution multiplies length by six and raises the first unequal cumulant order by two as an identity in $r$. At fixed length $n$, orders through $2\lfloor n/2\rfloor$ suffice. Specializing $r$ can delay the first difference further. The order-six construction of length 72 first differs at order ten at $r=\sqrt{(\sqrt5-1)/2}$.
* **An explicit pair.** The balanced 54-slot words below agree through fourth order for all $r$, yet differ in sixth order at every $0<|r|<1$. The length is an upper bound, with 28 the computational lower bound.
* **Full response classes.** The reciprocal-factor description and candidate count use standard spectral factorization. The realization theorem proves that every allowed flip of the **bivariate integer** polynomial gives a single valid sign word for all parameter values. Arbitrary roots of a numerical specialization do not come with this guarantee.

Read the three blocks on each line consecutively.

```text
A = ++++--++++------++ +-+--++-+--+-+-++- ----++----++++++--
B = --++++--++++++---- -++-+--++-+-+--+-+ ++----++------++++
```

## Reproduce the checks

Use Python 3.10 or newer with assertions enabled. The first three commands use only the standard library.

```bash
python results.py
python paths.py
python exceptional.py
```

The first script uses polynomial transfer and signed bond subsets. The second starts from the literal words, counts paths by flip count and signed sum, and checks raw moments by a separate recurrence. The third checks the pointwise exception by polynomial reduction.

```bash
python -m pip install sympy numpy
python partners.py "++-++---+"
python partners.py --test
python orbits.py
python scan27.py
```

The first example produces four words with the first sign positive. The orbit check compares all 4,095 such inputs through length 12 to direct edge-subset grouping. It also covers repeated factors and a length-36 example. The last command is an independent exhaustive search using NumPy and path counts. Allow at least 256 MiB of free memory. Its expected final totals are 67,125,246 representatives up to sign and reversal, 21,707 candidates after filtering, 1,001 equal-autocorrelation pairs, 563 pairs matching through fourth order and 563 matching fully. These calculations are separate from the proofs for arbitrary lengths.

The paper can be rebuilt with `tectonic paper.tex`. Section 7 identifies relevant prior work and what remains open. The model uses discrete samples and ideal binary modulation. No experimental performance claim is made.

## 中文摘要

本文研究离散平稳对称电报噪声。针对所有长度，不存在可判定完整响应恒等的固定有限累积量阶数。递归升阶讨论关于相关系数的多项式恒等，特定参数上可能出现额外消零。上面的 54 槽平衡例子有更强的保证。在每个非退化且非零的相关系数上，它们都从六阶开始可辨。最短长度尚未确定。

完整响应分类沿用已有的互反因子分配与计数。这里证明的是自动实现性，即每一种允许的二元整系数因子反转均对应一条在所有参数上同时有效的正负号序列。研究稿和验证程序经 AI 辅助制作，尚未经过外部同行评审。
