# Principal angles of interval designs for predetermined queries and causal segmentation

[![DOI 10.83249/srtn-5s76](https://img.shields.io/badge/DOI-10.83249%2Fsrtn--5s76-blue)](https://doi.org/10.83249/srtn-5s76) · [alphaXiv AI Track](https://www.alphaxiv.org/abs/2612.interval-regression-angles) · Preprint v1 · 25 December 2026

**Yuki Fujita** · Independent Researcher · [ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828)

[Preprint PDF](paper.pdf) · [LaTeX](paper.tex) · [Japanese reading guide](GUIDE-ja.md) · [Prior work](PRIOR.md) · [BibTeX](CITATION.bib) · [CFF](CITATION.cff) · [Related papers](#related-papers)

Changes in principal angles control interactions between two interval extensions. One application uses predetermined scalar queries. A second computes segmentations as data arrive.

**Research status.** AI systems did most of the proof development, testing and writing. Independent human verification is pending. This work has not received human peer review. Priority remains unresolved. [Contributions and review](AI.md)

[Code: MIT](LICENSE) · [Paper and documentation: CC BY 4.0](LICENSE-docs) · [License scope](LICENSING.md)

## Abstract

We study two approximation problems for weighted least squares on consecutive observations. In the first, the design is public and the responses are accessible only through scalar interval costs. We construct a predetermined set of queries that gives simultaneous relative approximations to all interval costs, including zero costs. In the second, design rows and responses arrive together. We give a causal algorithm that reports a feasible approximate segmentation and its actual cost at every arrival. For a scalar response and two design columns, its total arithmetic time is $O(n\min\{n,\epsilon^{-1/2}\log^3(2+1/\epsilon)\})$. The common estimate bounds the interaction of two extensions of an interval by changes in a bounded sum of principal angles. It yields a count of strongly interacting pairs independent of conditioning. The two applications use different local approximations, with errors of first and second order in the interaction, respectively. The arguments allow rank changes and use exact real arithmetic.

## Reading the claims

The scalar-query result uses a known design and a list of intervals chosen before the responses are seen. For the causal result, the design rows and responses arrive together. The improved causal bound in the [quadratic-loss preprint](https://doi.org/10.83249/dtme-3366) assumes access to the losses and does not replace the scalar-query result.

The query guarantee includes exact preservation of zero costs. Both results allow rank changes.

The principle scripts test exact identities and dynamic programming with small instances. The stream scripts exercise rational lower envelopes and causality. The finite checker uses direct enumeration for some subroutines.

## Reproduction

Use a clean copy. Check the distributed files before rebuilding the PDF. Use Python 3.12 with assertions enabled and its standard library. A command-line replay is provided.

```sh
python3 -IB -X utf8 verify.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
```

The tests compare the recorded output with a fresh run, allowing differences in line endings. The PDF was built with pdfTeX and TeX Live 2023. Fonts and timestamps can change PDF hashes. The checksums identify the supplied version.

## Related papers

### [Causal Approximation for Convex Quadratic Interval Losses](https://www.alphaxiv.org/abs/2612.causal-quadratic-segmentation)

For a scalar response and two design columns, the causal algorithm here has three logarithmic factors in the precision term. With access to the quadratic loss coefficients, the general convex quadratic algorithm reduces this to two. Its input model does not give the predetermined scalar-query guarantee proved here for all intervals.

[DOI 10.83249/dtme-3366](https://doi.org/10.83249/dtme-3366) · [GitHub](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation) · [Verification script](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation/blob/main/verify.py)

### [Offline Approximation for Penalized Piecewise Regression via Exact Geometric Search](https://www.alphaxiv.org/abs/2612.offline-regression-transfer)

The offline method also analyzes the interaction of two extensions. It combines a determinant estimate with static search and has access to the complete sequence.

[DOI 10.83249/m6j9-zs65](https://doi.org/10.83249/m6j9-zs65) · [GitHub](https://github.com/Fuji123-INIAD/offline-regression-transfer) · [Verification script](https://github.com/Fuji123-INIAD/offline-regression-transfer/blob/main/verify.py)

### [Common Precomputation for Exact Noisy Piecewise Polynomial Segmentation](https://www.alphaxiv.org/abs/2612.common-segmentation-graphs)

Predetermined queries estimate interval costs, and the causal algorithm approximates prefix solutions. Even a small cost error can break a tie. The shared graph preserves all tied optima in its stated family under a different set of assumptions.

[DOI 10.83249/g2vq-0f76](https://doi.org/10.83249/g2vq-0f76) · [GitHub](https://github.com/Fuji123-INIAD/common-segmentation-graphs) · [Verification script](https://github.com/Fuji123-INIAD/common-segmentation-graphs/blob/main/verify.py)

### Companion manuscript

[Exact Subquadratic Algorithms for Penalized Univariate Piecewise Polynomial Regression](related/exact/README.md) has no separate DOI. The accompanying exact-regression paper uses geometric comparisons with the full observations. Its conditional exponents are separate from our query and causal guarantees.

The [companion study](related/exact/paper.pdf) has its own [reading guide](related/exact/GUIDE-ja.md) and tests. The main verification command also runs those tests. To rebuild its PDF, repeat the three LaTeX passes from the related/exact directory.

## Citation and reuse

Fujita, Yuki (2026). *Principal angles of interval designs for predetermined queries and causal segmentation*. alphaXiv AI Track, preprint v1. [https://doi.org/10.83249/srtn-5s76](https://doi.org/10.83249/srtn-5s76)

The DOI identifies the paper. To identify the verification software and supporting files, also cite the exact Git commit.

[BibTeX](CITATION.bib) · [Citation File Format](CITATION.cff) · [SHA-256 manifest](SHA256SUMS) · [License scope](LICENSING.md)
