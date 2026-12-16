# Cumulant separation and exact response classes for binary controls under telegraph noise

**kanami-strinova** · English preprint · 17 December 2026

**[Read the unified manuscript (PDF, 14 pages)](manuscript.pdf)** · [LaTeX source](manuscript.tex) · [Reproducibility](#reproducibility) · [中文摘要](#中文摘要)

For a stationary symmetric two-state Markov chain with nearest-neighbor correlation $r$, we compare equal-length sign words through

$$W_s(g,r)=\mathbb E\exp\left(ig\sum_{j=1}^n s_j X_j\right).$$

How many cumulants are needed to distinguish two responses? Which words have identical responses for **all** couplings and correlations?

## Main results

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

Run the commands from the repository root with Python 3.10 or newer and assertions enabled. The first set uses only the standard library.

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

Rebuild the unified PDF with `tectonic manuscript.tex`. For a reproducible citation, include the Git commit identifier of the version consulted.

```bibtex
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

[合并英文稿](manuscript.pdf)研究离散平稳对称电报噪声。对每个正整数 $k$，存在同一对长度 $N_k=4\cdot6^{k-1}$ 的平衡控制序列，在所有 $0<|r|<1$ 上恰好从第 $2k$ 阶开始可辨。即使固定这样的相关系数，只要不限制长度，就不存在统一的有限判别阶数。对这族构造，首差绝对值的 $N_k$ 次方根趋于 $|r|^{1/5}$，说明可辨信号会随长度指数衰减。

对所有参数同时成立的完整响应分类，本文证明每种允许的二元整系数因子反转均由同一条符号序列实现。固定首符号后，每个全响应等价类都是二元仿射子空间。论文给出类大小上界，也列出了会导致错误推广的特殊参数。四阶完备性反例的最短长度仍在 28 到 54 之间。研究和写作经 AI 辅助，尚未经过外部同行评审。
