# Exact Subquadratic Algorithms for Penalized Univariate Piecewise Polynomial Regression

**Yuki Fujita** · Independent Researcher · [ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828) · Companion manuscript, December 2026

[Companion manuscript PDF](paper.pdf) · [LaTeX](paper.tex) · [Japanese reading guide](GUIDE-ja.md) · [Prior work](PRIOR.md)

The companion gives exact penalized fits for univariate piecewise polynomial regression. Its elementary subquadratic result stands independently of the stronger geometric hypotheses.

**Research status.** AI systems did most of the proof development, testing and writing. Independent human verification is pending. This work has not received human peer review. Priority remains unresolved. [Contributions and review](AI.md)

[Code: MIT](LICENSE) · [Paper and documentation: CC BY 4.0](LICENSE-docs) · [License scope](LICENSING.md)

## Abstract

We study least-squares regression by independent polynomials on a partition of an ordered data set, with a fixed positive charge per piece. For every fixed degree we give an elementary deterministic subquadratic algorithm in the unit-cost exact real-arithmetic model for the univariate problem posed by Lokshtanov, Suri, and Xue at ESA 2021. We also give sharper bounds conditional on explicitly stated geometric decomposition hypotheses. For $n$ sorted observations at $N$ distinct abscissae, the conditional affine bounds are $O_\delta(n+N^{5/3+\delta})$ with arbitrary positive weights and $O_\delta(n+N^{3/2+\delta})$ with equal aggregate weights and equally spaced distinct abscissae, for every fixed $\delta>0$. The main geometric reduction expresses a five-variable comparison of matrix quadratic forms through three-variable families of radial thresholds. A separate partition argument gives degree-dependent exponents for higher-degree polynomials. All the deterministic algorithms use linear working space, compute exact prefix optima, and recover an optimal partition.

## Reading the claims

Read the arithmetic model and the hypotheses of the geometric primitives before using any exponent. The bounds count mathematical operations.

exact_check.py and decision_geometry.py check algebraic identities, Schur complements, candidate validity and small dynamic programs. They do not implement a general cutting or range-search structure.

## Reproduction

Use a clean copy. Check the distributed files before rebuilding the PDF. Use Python 3.12 with assertions enabled and its standard library. A command-line replay is provided.

```sh
python3 -IB -X utf8 verify.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
```

The tests compare the recorded output with a fresh run, allowing differences in line endings. The PDF was built with pdfTeX and TeX Live 2023. Fonts and timestamps can change PDF hashes. The checksums identify the supplied version.

## Related preprints

This companion has no DOI of its own. Use its [BibTeX entry](CITATION.bib) when citing it. The DOIs below refer only to the four linked preprints.

### [Principal angles of interval designs for predetermined queries and causal segmentation](https://www.alphaxiv.org/abs/2612.interval-regression-angles)

The main paper in this collection studies predetermined interval queries and online approximations. We instead have full observations and seek exact prefix optima.

[DOI 10.83249/srtn-5s76](https://doi.org/10.83249/srtn-5s76) · [GitHub](https://github.com/Fuji123-INIAD/interval-regression-angles) · [Verification script](https://github.com/Fuji123-INIAD/interval-regression-angles/blob/main/verify.py)

### [Causal Approximation for Convex Quadratic Interval Losses](https://www.alphaxiv.org/abs/2612.causal-quadratic-segmentation)

The causal algorithm computes approximate segmentations from incoming quadratic losses. Here the input is available in full and the objective is exact minimization.

[DOI 10.83249/dtme-3366](https://doi.org/10.83249/dtme-3366) · [GitHub](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation) · [Verification script](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation/blob/main/verify.py)

### [Offline Approximation for Penalized Piecewise Regression via Exact Geometric Search](https://www.alphaxiv.org/abs/2612.offline-regression-transfer)

The offline approximation paper uses related geometric minimizations. The transfer to relative error and the search hypotheses for its precision exponents are separate results.

[DOI 10.83249/m6j9-zs65](https://doi.org/10.83249/m6j9-zs65) · [GitHub](https://github.com/Fuji123-INIAD/offline-regression-transfer) · [Verification script](https://github.com/Fuji123-INIAD/offline-regression-transfer/blob/main/verify.py)

### [Common Precomputation for Exact Noisy Piecewise Polynomial Segmentation](https://www.alphaxiv.org/abs/2612.common-segmentation-graphs)

The geometric search in this companion computes exact prefix optima for arbitrary observations. The shared graph preserves all tied optima across a specified family of problems. Its expected construction bounds use assumptions on the signal and noise.

[DOI 10.83249/g2vq-0f76](https://doi.org/10.83249/g2vq-0f76) · [GitHub](https://github.com/Fuji123-INIAD/common-segmentation-graphs) · [Verification script](https://github.com/Fuji123-INIAD/common-segmentation-graphs/blob/main/verify.py)

## Citation and reuse

Please use [CITATION.cff](CITATION.cff) or [BibTeX](CITATION.bib). Cite the commit for a specific snapshot. [SHA-256 manifest](SHA256SUMS) · [MIT for code](LICENSE) · [CC BY 4.0 for the manuscript and documentation](LICENSE-docs) · [Scope](LICENSING.md).
