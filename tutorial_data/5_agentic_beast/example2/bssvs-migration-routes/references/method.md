# Method: Bayes factors and migration rates for BEAST 2 BSSVS

Read this when the user asks how the numbers are computed, wants a methods paragraph, or the
model in their XML differs from the BEAUti default. Statements about BEAST behaviour were
checked against the source of BEAST.base 2.7 (`GeneralSubstitutionModel`, `BitFlipOperator`)
and BEAST_CLASSIC 1.6.4 (`SVSGeneralSubstitutionModel`, `SVSGeneralSubstitutionModelLogger`,
`BitFlipBSSVSOperator`).

## 1. The model

K locations evolve along the tree as a continuous-time Markov chain. Each possible route has a
relative rate r > 0 and an indicator delta in {0, 1}.

- `symmetric="true"` (the default): M = K(K-1)/2 routes, rate i->j = rate j->i. Order: row by
  row along the upper triangle, (1,2), (1,3), ..., (1,K), (2,3), ...
- `symmetric="false"`: M = K(K-1) routes. Order: row by row skipping the diagonal,
  (1,2), ..., (1,K), (2,1), (2,3), ... Row = from, column = to. The XML may declare
  `dimension="15"` for 6 locations; BEAST_CLASSIC resizes it to 30 at run time with a warning.

Location order = the codes in the `UserDataType` `codeMap` (`Africa=0,Asia=1,...`).
The SVS logger writes `relGeoRate_<from>_<to>` = r x delta in that same order.

## 2. Prior on the number of routes

N = sum(delta) has a Poisson prior with an offset: N = offset + X, X ~ Poisson(lambda).
BEAUti's default is offset = K - 1 and lambda = ln 2 = 0.693:

- K - 1 is the fewest routes that can connect K locations (a spanning tree). Fewer routes would
  cut a location off.
- P(X = 0) = e^(-lambda) = 1/2, so half the prior mass is on the minimal network
  (Lemey et al. 2009).

Without a correction, a prior on a sum of indicators is multiplied by the number of indicator
vectors with that sum, C(M, N). BEAST's `BitFlipOperator` (with `uniform="true"`, the default)
and BEAST_CLASSIC's `BitFlipBSSVSOperator` both include the Hastings term
-log((M - N)/(N + 1)) when switching a route on (and the reverse when switching off), which
divides out C(M, N). So the prior on N really is the stated Poisson, truncated at M.

Routes are exchangeable under this prior, so each has the same prior inclusion probability

    q = E[N] / M,    E[N] computed under the truncated distribution.

For K = 6 with the default prior: E[N] = 5.693; q = 0.380 (symmetric, M = 15) or 0.190
(asymmetric, M = 30). The script computes the truncation exactly; it only matters when
offset + lambda is close to M.

Disconnected networks are not excluded by this prior. With data from every location they have
zero likelihood, so they are removed by the data, not the prior. The standard BF calculation
(Lemey et al. 2009; SpreaD3) uses the unconstrained prior above, and so does the script.

## 3. Bayes factor

    p_hat = fraction of post-burn-in samples with delta = 1   (relGeoRate > 0)
    BF    = [p_hat / (1 - p_hat)] / [q / (1 - q)]

If p_hat = 1 (on in all n samples), the estimate is infinite; the only defensible statement is
BF > (n - 1) / [q / (1 - q)], the value one "off" sample would give. If p_hat = 0, BF < 1/[(n-1)
(q/(1-q))]. More samples sharpen these bounds; they do not make an infinite BF meaningful.

Reading (Kass & Raftery 1995): 1-3 barely worth mentioning, 3-20 positive, 20-150 strong,
> 150 very strong. BF > 3 is the usual cut-off for "supported".

Monte Carlo error: p_hat near 0 or 1 needs many effectively independent samples. The script
reports the ESS of N, of the trait clock and of the posterior, and, for several runs, the
largest between-run difference in p_hat.

## 4. Migration rates

BEAST builds Q from the relative rates and the location frequencies pi, then normalises it to one
expected change per unit time at equilibrium:

    Q_ij = r_ij delta_ij pi_j / S,   S = sum_k pi_k sum_{l != k} r_kl delta_kl pi_l,
    Q_ii = - sum_{j != i} Q_ij

(symmetric: r_ij = r_ji). The branch rate model multiplies Q by the trait clock rate mu
(`traitClockRate`), and the site model by its mutation rate (normally fixed at 1). Hence

    m_ij = mu x Q_ij

is the expected number of moves i -> j per lineage per unit of branch length. Branch lengths are
in the units of the tip dates, so with dates in years: **location changes per lineage per year**.
At equilibrium a lineage changes location mu times per unit time on average
(sum_i pi_i sum_{j!=i} Q_ij = 1).

With equal frequencies (BEAUti's default for discrete traits, pi = 1/K):

    m_ij = mu x (K/2) x r_ij delta_ij / sum_routes r delta        (symmetric)
    m_ij = mu x K     x r_ij delta_ij / sum_routes r delta        (asymmetric)

m_ij is computed for every sample. The script reports its median and 95% HPD over the samples in
which the route is on (the rate "if the route exists"), and in the CSV also the model-averaged
mean over all samples (zero when off).

What m_ij is not: the number of introductions. That also depends on how many lineages were in
location i, and is estimated by counting jumps on the tree (Markov jumps / stochastic mapping).

## 5. Caveats to pass on

- Sampling: locations with many sequences attract more inferred routes; locations with few
  sequences rarely reach support. Lack of support is not evidence of no migration.
- The symmetric model has no direction.
- BFs scale with the prior odds q/(1-q): a larger lambda lowers every BF. Strongly supported routes
  are robust to this, borderline ones are not.

## References

- Lemey P, Rambaut A, Drummond AJ, Suchard MA (2009) Bayesian phylogeography finds its roots.
  PLoS Comput Biol 5: e1000520.
- Kass RE, Raftery AE (1995) Bayes factors. J Am Stat Assoc 90: 773-795.
