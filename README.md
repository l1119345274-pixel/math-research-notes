# Math Research Notes

## A Study of 20 Open Problems in Mathematics

These AI-assisted notes explore 20 questions drawn from open problems in mathematics, theoretical computer science and mathematical physics. Each note examines a special case or a bound. The proofs are in Chinese, with an English index and reproducible calculations.

[中文目录与复算说明](notes/README.md) · [Offline reader](https://github.com/l1119345274-pixel/math-research-notes/releases/download/v1.0.0/Math-Research-Notes.html) · [Release files](https://github.com/l1119345274-pixel/math-research-notes/releases/tag/v1.0.0) · [Sources and licenses](CREDITS.md)

**Review status.** These drafts have not been independently peer reviewed or formalized in Lean. Six focus on structural results in specified models and fourteen on bounds or precision relative to cited benchmarks. Several share an argument. Novelty and current record status are unconfirmed.

这 20 份研究草稿围绕数学、理论计算机科学和数学物理中的开放问题展开。每篇列出假设、证明与比较对象。运行程序可以核对其中的有限计算，解析论证仍需逐步审阅。题号沿用原题库，部分题只处理母问题的特定情形。

## A first example

[Note 020](notes/020.md) asks whether turning one of two identical point sets can produce more pairs at distance one than any translation. For the illustrated combs, each copy contains 162 points and 263 internal unit edges. A vertical shift contributes 162 edges between copies. A half-turn fills the gaps and contributes 375.

![Two 162-point combs. Translation gives 688 unit distances and a half-turn gives 901.](figures/020.svg)

Run the example from the repository root with Python 3. It uses only the standard library.

~~~sh
python3 example.py
~~~

~~~text
translation   526 internal + 162 cross = 688
half-turn     526 internal + 375 cross = 901
m = 18, 162 points per copy, difference = 213
~~~

[The example](example.py) tests every pair in these two placements using integer arithmetic. Try `python3 example.py 12` for a smaller pair of combs. The optimality argument for all multiples of six is in [the proof](notes/020.md), with finite comparisons in [020_comb.py](notes/020_comb.py).

## Index

The numbers identify the original questions. Each title links to the draft. The last column points to a calculation readers can inspect.

| Note | Question or result | Computation |
| --- | --- | --- |
| 020 | [Unit distances under translations and rotations](notes/020.md) | [Lattice counts](notes/020_comb.py) |
| 026 | [Lovász theta versus independence in triangle-free circulant graphs](notes/026.md) | [Small checks](notes/structural_checks.py) |
| 048 | [A last possible zero for a class of integer recurrences](notes/048.md) | [Order-11 example](notes/structural_checks.py) |
| 049 | [Resolution length for a local Ramsey extension obstruction](notes/049.md) | [Clause derivations](notes/structural_checks.py) |
| 055 | [A sharp step threshold for gradient descent with isolated long steps](notes/055.md) | [Rational matrices](notes/055_verify.py) · [Second check](notes/055_independent.py) |
| 089 | [Convergence of local gap bounds in a class of spin chains](notes/089.md) | [Finite example](notes/structural_checks.py) |
| 076 | [An energy bound and the limits of a symmetric 18-site cluster method](notes/076.md) | [Lower bound](notes/076_extended.py) · [Method ceiling](notes/076_upper.py) |
| 097 | [A lower bound for the single-set sum–difference exponent](notes/097.md) | [Weighted counting](notes/097_verify.py) |
| 003 | [Large difference sets with prescribed sumset size](notes/003.md) | [Finite counts](notes/003_checks.py) · [Seed](notes/097_verify.py) |
| 004 | [Four small projections and an injective fifth projection](notes/004.md) | [Weights](notes/004_verify.py) |
| 022 | [Monochromatic five-cliques in two-colourings](notes/022.md) | [Counts](notes/022_count.cpp) · [Densities](notes/ramsey_verify.py) |
| 100 | [A recurrence for clique densities and a six-clique bound](notes/100.md) | [Counts](notes/100_count.cpp) · [Densities](notes/ramsey_verify.py) |
| 038 | [A polynomial upper bound for the Bohr radius of the bidisc](notes/038.md) | [Coefficient checks](notes/038_verify.py) |
| 039 | [A triangular correction for Fourier sign uncertainty](notes/039.md) | [Correction](notes/039_bridge.py) · [Base certificate](notes/039_sonny/verify.py) |
| 040 | [The largest Taylor term of an entire function](notes/040.md) | [Tail estimates](notes/040_verify.py) |
| 045 | [Fourier entropy and influence of balanced monotone Boolean functions](notes/045.md) | [Interval checks](notes/045_signal.py) |
| 061 | [Refining nonnegative functions to lower the peak of a self-convolution](notes/061.md) | [Integer convolution](notes/convolution_verify.py) |
| 062 | [A uniform autocorrelation lower bound and alternating extrema](notes/062.md) | [Exact polynomials](notes/062_verify.py) |
| 063 | [Refining signed functions under an absolute peak constraint](notes/063.md) | [Integer convolution](notes/convolution_verify.py) |
| 069 | [An enclosure for an endpoint embedding constant on the two-torus](notes/069.md) | [Interval bounds](notes/069_verify.py) |

## Reproduction

**Reading.** Download and open [the single HTML file](https://github.com/l1119345274-pixel/math-research-notes/releases/download/v1.0.0/Math-Research-Notes.html) locally for typeset formulas, search, and an interactive diagram. The proofs and diagram work offline. Links to code in this standalone edition open GitHub. In either ZIP, open `notes/阅读版.html` for local links.

**Two small checks.** The following commands run from the project root with the Python standard library. Note 055 has two implementations for the same 310 matrices. These checks use different interpolation nodes.

~~~sh
python3 notes/055_verify.py
python3 notes/055_independent.py
~~~

**Larger computations.** The tested setup used Python 3.12 on a 64-bit little-endian Mac. Use a C++17 compiler with signed 128-bit integer support and allow at least 4 GB of available RAM and 2 GB of temporary disk space. Keep assertions enabled.

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r notes/requirements.txt
.venv/bin/python notes/verify_all.py --quick --hash
.venv/bin/python notes/negative_controls.py
~~~

Quick mode skips the global base check for 039, the two large convolutions and the 18-site spectral calculation. The negative controls corrupt eight temporary copies and check that the expected inequalities fail. See the [recorded run](notes/复核记录.txt) and [negative controls](notes/negative_controls.log).

For the full set of default arithmetic checks, use the command that matches your copy.

| Copy | Command |
| --- | --- |
| Git clone or light ZIP | `.venv/bin/python notes/verify_all.py --hash --download` |
| Full ZIP with input arrays | `.venv/bin/python notes/verify_all.py --hash` |

The download flag retrieves two pinned inputs for 061 and 063 into a temporary directory and checks their SHA-256 digests. The full ZIP can run offline after dependencies are installed. Add `--upstream` to also replay the older comparison in the appendix of 039.

## Scope and corrections

The estimates in 003 use 097. Notes 022 and 100 share a recurrence. Notes 061 and 063 share a refinement argument. In 076 the upper endpoint bounds the performance of a restricted method. A stronger energy lower bound is reported elsewhere and discussed in [the note](notes/076.md).

Corrections in English or Chinese are welcome. Please give the note number, the first disputed equation or command, and a calculation, counterexample or reference when available. For a failed computation, include the Python version and compiler. Remove personal file paths from logs before posting.
