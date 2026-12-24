# Earlier results and the scope of comparison

The paper studies two ways to use interval least-squares costs. One starts with a known design and obtains only scalar residual costs. The other reads observations as they arrive and reports a penalized segmentation for every prefix. The comparisons below follow the paper’s “Relation to prior work” and its bibliography. They do not establish priority.

## Approximate segmentation

The closest comparison for polynomial fitting is Lokshtanov, Suri and Xue’s [Efficient algorithms for least square piecewise polynomial regression](https://doi.org/10.4230/LIPIcs.ESA.2021.63). Their Theorem 1 and Section 3 give a $1+\epsilon$ approximation in $O((n/\epsilon)\log(1/\epsilon))$ time after sorting, in the small-$\epsilon$ regime. The shared setting includes disjoint pieces, fixed polynomial degree, a scalar response and a positive penalty per piece. Their construction uses interval costs to select canonical intervals.

The present paper allows arbitrary design rows in the supplied order. Its causal algorithm must report a parent and the actual cost of the resulting partition before reading the next observation. For two design columns and one response, it gives a total arithmetic bound of

$$
O\!\left(n\min\{n,\epsilon^{-1/2}\log^3(2+1/\epsilon)\}\right).
$$

This includes fitting a constant and a linear term. The bound permits uneven work across arrivals.

Tatti’s [Strongly polynomial efficient approximation scheme for segmentation](https://arxiv.org/abs/1805.11170), Section 5, addresses prefix segmentation for specified segment counts up to $k$. It gives $O(nk^2/\epsilon)$ time for inclusion-monotone segment costs available in constant time. A fixed penalty per segment leaves the optimal count dependent on the data.

For the unit-weight constant model, Miller and coauthors’ [Approximate dynamic programming using halfspace queries and multiscale Monge decomposition](https://arxiv.org/abs/1003.4942) studies additive approximation through halfspace queries and multiplicative approximation through a multiscale Monge construction. The latter uses interval length as a denominator scale. The present paper also treats arbitrary positive weights and gives a separate scalar procedure that minimizes exactly over the retained starting positions. Selecting those positions still introduces approximation.

## What the measurements preserve

Chen and Price’s [Active regression via linear-sample sparsification](https://proceedings.mlr.press/v99/chen19a/chen19a.pdf), Theorem 1, considers a known matrix and an unknown single response. It uses randomly selected labels and bounds expected squared prediction error relative to the best residual.

Here each measurement returns one interval’s residual summed over all response columns. The same deterministic query list must work for every response matrix, with simultaneous relative error on every interval, including exact preservation of zeros. Rosman and coauthors’ [Coresets for $k$-segmentation of streaming data](https://people.csail.mit.edu/mikhail/publications/5581-coresets-for-k-segmentation-of-streaming-data.pdf) reads the signal and preserves a whole-signal objective for a specified segment count. A whole-signal guarantee can conceal substantial relative error on a subinterval.

The paper’s query lower bound leaves a logarithmic gap even for one design column. It concerns access to the entire cost table and gives no arithmetic lower bound for segmentation from raw observations.

## The angle argument and local search

The normalized interaction has the strengthened Cauchy–Schwarz interpretation described by [Vecharynski, Saad and Sosonkina](https://www-users.cse.umn.edu/~saad/PDF/umsi-2011-143.pdf). [Knyazev and Argentati](https://arxiv.org/abs/math/0508591) study changes in principal angles under subspace variation. The particular inequality needed here bounds interaction from above by two increments of a bounded angle sum. Summing those increments across a cut controls the number of strongly interacting pairs independently of conditioning.

The local affine searches draw on [Aurenhammer’s power diagrams](https://www.cs.jhu.edu/~misha/Spring20/Aurenhammer87.pdf) and [Matoušek and Schwarzkopf’s ray-shooting tradeoff](https://doi.org/10.1007/BF02573975). The paper supplies constructions for deterministic arithmetic, ties and future query points. Its complexity claims assume exact real arithmetic and provide no finite-precision or elapsed-time guarantee.
