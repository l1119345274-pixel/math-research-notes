# Sources and licensing

The [Chinese reading guide](notes/README.md) and each note give the mathematical sources and comparison values. The project contains AI-assisted drafts. Inclusion of an earlier result or dataset does not imply its authors reviewed this work.

The following materials keep their original terms. There is no single license for the entire collection. Please retain the relevant credits, notices and licenses with any redistribution the applicable terms allow.

## 004 · Four slopes

[Justin Bronder's weights](https://github.com/Aargau/katz-tao-four-slope/tree/42e73d4826fb28cbc3320ba473f5c083bfac0107) supply the reference in `004_Bronder.json`. The adapted data in `004_data.json` extend the two supports from 73 and 75 points to 81 and 79 and adjust the weights. See [Bronder's Apache 2.0 notice](notes/licenses/004_LICENSE) and the [full license text](notes/licenses/039_THIRD_PARTY_LICENSES_APACHE-2.0-BCK2026.txt).

## 039 · Sign uncertainty

- [Sonny's certificate and verifier](https://github.com/SonnyChecksIn/sign-uncertainty-upper-bound-93a/tree/1b84cb3b7dacdd248717bb290ca3efce13571b41) retain the [MIT license](notes/039_sonny/LICENSE). The base array is unchanged. Three parts of the Arb path in the supplied verifier were adjusted to round conservatively. The correction is checked separately in [039_bridge.py](notes/039_bridge.py).
- The earlier comparison uses [G. Du's materials](https://github.com/math-optimization-problems/c93a-sign-uncertainty-constant/tree/167ebe10e4a89218fc0c6c87be806237e8753d5b) in `039_Du.json` and `039_upstream/` under [CC BY-NC-SA 4.0](notes/licenses/039_LICENSE). See the [upstream notice](notes/licenses/039_NOTICE). The original BCK array, renamed `039_BCK.json`, is preserved byte for byte under [Apache 2.0](notes/licenses/039_THIRD_PARTY_LICENSES_APACHE-2.0-BCK2026.txt). Its SHA-256 digest is `ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8`.

## 061 and 063 · Self-convolution

The large input arrays in the full edition come from G. Du's [1a](https://github.com/math-optimization-problems/c1a-sidon-autocorrelation/tree/6e48666980fb0fd65c8fb5dd04ba21a119f833e5) and [1d](https://github.com/math-optimization-problems/c1d-signed-autocorrelation/tree/c86fb579e9d1d8cbc23da5520a7fedff5c702fb4) constructions. The light edition can retrieve the same inputs with pinned hashes. [Devin Wright's 1a](https://github.com/d3lefts/d3lefts/tree/cc9e74753c608de74278ee572493a7c63349610e/research/optimization-constants/2026-12-17/1a) and [1d](https://github.com/d3lefts/d3lefts/tree/1dea89518affecd1daca6a6ad4b7c0fd7f3e6f9a/research/autocorrelation/2026-12-15/1d-refinement) provide parameters and differences under `notes/latest/`. The notes also credit N. Tiruviluamala's refinements.

The changes include subdivision and 207 or 289 integer edits respectively. The input arrays, parameter data and adapted data remain under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Copies of the terms are included for [Du 1a](notes/licenses/061_LICENSE), [Du 1d](notes/licenses/063_LICENSE), [Wright 1a](notes/licenses/Wright_061_LICENSE) and [Wright 1d](notes/licenses/Wright_063_LICENSE).

## 062 · Autocorrelation

[SeanSagait's degree-20 certificate](https://github.com/SeanSagait/c1c-autocorrelation-certificate/tree/308005a40a6d) is the comparison point. The local `062_reference.json` records only the four rational numbers `T`, `M`, `margin` and `bound` used to reproduce the comparison. The source certificate `pwcert_p20_dps40_S120.json` has SHA-256 digest `8aa13b614c8a4751dca0a2dde7ad556b09d9b9f225e824b0774ee22d7518340f`. The new profile and calculation are in [062_profile.json](notes/062_profile.json) and [062_verify.py](notes/062_verify.py).

## Reader

The HTML reader uses [KaTeX](https://katex.org/) to typeset the mathematics. Its styles and fonts are embedded. The [MIT notice](notes/licenses/KaTeX_LICENSE.txt) is also included in the HTML.
