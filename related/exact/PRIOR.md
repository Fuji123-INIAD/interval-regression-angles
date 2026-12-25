# Prior work and scope of the regression results

Where both links are given, the DOI identifies the publication and the section, theorem and equation numbers refer to the linked preprint.

## The closest earlier formulation

[Efficient algorithms for least square piecewise polynomial regression](https://doi.org/10.4230/LIPIcs.ESA.2021.63) (ESA 2021, Sections 2–3, Theorem 1) studies the same univariate objective as the present paper in the unit-weight case. Each interval receives an independent polynomial of bounded degree, and the objective combines squared residuals with a charge per interval. The earlier algorithm normalizes the positive penalty and gives a $(1+\epsilon)$-approximation in $O((n/\epsilon)\log(1/\epsilon))$ time after sorting.

Section 5, p. 63:14, asks whether exact optimization admits a subquadratic algorithm or has a nearly quadratic lower bound. The present paper addresses the algorithmic question in a unit-cost exact arithmetic model. Its elementary theorem claims deterministic time $O_g(n+N^{2-c_g})$ for some $c_g>0$ at every fixed degree $g$, with linear working space. Here $N$ counts distinct abscissae after observations sharing an abscissa have been aggregated. Positive observation weights are allowed.

The distinction between approximation and exact optimization matters because competing fits can have arbitrarily close objective values. The parameter $\delta$ in the paper’s sharper bounds allows additional running time while preserving exact minimization.

## Earlier dynamic programming methods

[Approximate dynamic programming using halfspace queries and multiscale Monge decomposition](https://doi.org/10.1137/1.9781611973082.129) ([arXiv version](https://arxiv.org/abs/1003.4942), Sections 3.1–3.2) treats penalized constant fitting with unit weights. It already subtracts the prefix sum of squared responses to expose a rational transition cost. It uses halfspace queries for additive approximation and a multiscale Monge construction for multiplicative approximation. The present paper extends prefix subtraction to polynomial fits and retains the exact denominators in candidate comparisons.

[On the fine-grained complexity of one-dimensional dynamic programming](https://doi.org/10.4230/LIPIcs.ICALP.2017.21) ([arXiv version](https://arxiv.org/abs/1703.00941), Problem 3.4, Lemma 3.5, Algorithm 1) supplies a closely related reduction to static column minima. The regression paper gives a schedule that respects when prefix optima become available, treats short intervals separately, and accounts for working space.

[A novel optimal segmentation algorithm for large-scale time series applications](https://doi.org/10.1109/OJSP.2026.3713804) (Algorithms 1–3, Theorems 1–2) considers independent lines over observation indices with a prescribed segment count $k$. The relevant recurrence requires at least two observations per segment and has stated complexity $O(kn^2)$. The present objective permits singleton blocks and optimizes the number of blocks. Varying a linear penalty need not recover every prescribed-count optimum.

## Geometric results and conditional claims

The sharper general-degree bounds depend on the point and range partition hypotheses stated in the paper. Their cited sources are [Multilevel polynomial partitions and simplified range searching](https://doi.org/10.1007/s00454-015-9701-2) ([arXiv version](https://arxiv.org/abs/1406.3058v2), Theorems 1.1 and 1.3, Section 4) and [An efficient algorithm for generalized polynomial partitioning and its applications](https://doi.org/10.1137/19M1268550) ([arXiv version](https://arxiv.org/abs/1812.10269v2), Lemma 4.6 and Theorem 4.7). The latter’s Theorem 5.3 also motivates a separate expected-time approach using vertical ray shooting, subject to additional computational assumptions.

For affine fits, the paper invokes [Nearly-tight bounds for vertical decomposition in three and four dimensions](https://arxiv.org/abs/2605.09234v1) (Section 3.1, Theorem 3.1). The required hypothesis includes tangencies and other permitted degeneracies, with a uniform bound on each region’s description size. The paper explicitly flags the need to check this generality against the source.

Under that hypothesis, the paper derives a five-variable matrix comparison from three-variable radial thresholds and uses labeled covers in both search directions. It claims time $O_\delta(n+N^{5/3+\delta})$ for arbitrary positive weights and $O_\delta(n+N^{3/2+\delta})$ for equally spaced abscissae with equal aggregate weights.

These comparisons follow the supplied paper’s account of the cited results. The external geometric hypotheses have not been independently verified here. The arithmetic bounds establish neither subquadratic bit complexity nor a practical crossover point with direct dynamic programming.

## An earlier geometric reduction

[Agarwal, Ezra and Sharir](https://doi.org/10.1137/1.9781611977912.8) ([arXiv v1](https://arxiv.org/abs/2311.01597v1)), Section 8.1, already use candidate-dependent trivariate envelopes, sampling and recursive conflict lists for point-to-line search. These ideas precede the regression application. The first footnote in their [later treatment](https://arxiv.org/abs/2605.09234v1) identifies a gap in the earlier proceedings proof. This comparison does not supply the geometric hypothesis needed for the sharper affine bounds here.

## Related preprint by the author

[Causal Approximation for Convex Quadratic Interval Losses](https://doi.org/10.83249/dtme-3366) (alphaXiv AI Track, v1, 2026). The causal algorithm computes approximate segmentations from incoming quadratic losses. Here the input is available in full and the objective is exact minimization.
