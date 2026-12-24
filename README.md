# Principal angles of interval designs for predetermined queries and causal segmentation

**Yuki Fujita** · Independent Researcher · [ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828) · Preprint, December 2026

[Preprint PDF](paper.pdf) · [LaTeX](paper.tex) · [Japanese reading guide](GUIDE-ja.md) · [Prior work](PRIOR.md)

Changes in principal angles control interactions between two interval extensions. One application uses predetermined scalar queries. A second computes segmentations as data arrive.

**Research status.** AI systems did most of the proof development, testing and writing. Independent human verification is pending. This work has not received human peer review. Priority remains unresolved. [Contributions and review](AI.md)

[Code: MIT](LICENSE) · [Paper and documentation: CC BY 4.0](LICENSE-docs) · [License scope](LICENSING.md)

## Abstract

We study two approximation problems for weighted least squares on consecutive observations. In the first, the design is public and the responses are accessible only through scalar interval costs. We construct a predetermined set of queries that gives simultaneous relative approximations to all interval costs, including zero costs. In the second, design rows and responses arrive together. We give a causal algorithm that reports a feasible approximate segmentation and its actual cost at every arrival. For a scalar response and two design columns, its total arithmetic time is $O(n\min\{n,\epsilon^{-1/2}\log^3(2+1/\epsilon)\})$. The common estimate bounds the interaction of two extensions of an interval by changes in a bounded sum of principal angles. It yields a count of strongly interacting pairs independent of conditioning. The two applications use different local approximations, with errors of first and second order in the interaction, respectively. The arguments allow rank changes and use exact real arithmetic.

## Reading the claims

The interval-query problem and the causal approximation problem expose different input and output interfaces. Zero and singular costs need explicit treatment.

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

## Related manuscripts

The exact-regression companion is included below. Separately maintained manuscripts are cited by title. Their public availability may differ from that of this preprint.

- [Exact Subquadratic Algorithms for Penalized Univariate Piecewise Polynomial Regression](related/exact/README.md) (Yuki Fujita, 2026). The accompanying exact-regression paper uses geometric comparisons with the full observations. Its conditional exponents are separate from our query and causal guarantees.
- *Causal Approximation for Convex Quadratic Interval Losses* (Yuki Fujita, 2026). The general quadratic method covers the online least-squares setting and reduces the logarithmic factor in the scalar two-column comparison. Its input includes the quadratic coefficients. It does not supply our guarantee from predetermined scalar queries.
- *Offline Approximation for Penalized Piecewise Regression via Exact Geometric Search* (Yuki Fujita, 2026). The offline method also analyzes the interaction of two extensions. It combines a determinant estimate with static search and has access to the complete sequence.

The [companion study](related/exact/paper.pdf) has its own [reading guide](related/exact/GUIDE-ja.md) and tests. The main verification command also runs those tests. To rebuild its PDF, repeat the three LaTeX passes from the related/exact directory.

## Citation and reuse

Please use [CITATION.cff](CITATION.cff) or [BibTeX](CITATION.bib). Cite the commit for a specific snapshot. [SHA-256 manifest](SHA256SUMS) · [MIT for code](LICENSE) · [CC BY 4.0 for the manuscript and documentation](LICENSE-docs) · [Scope](LICENSING.md).
