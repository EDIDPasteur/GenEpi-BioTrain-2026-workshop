---
name: bssvs-migration-routes
description: Compute Bayes factors for the migration routes of a BEAST 2 discrete phylogeography (BSSVS) analysis and report the supported routes with their migration rates in real units (location changes per lineage per year), plus a network figure, a CSV and a Markdown report. Use this whenever someone has a BEAST 2 / BEAST_CLASSIC discrete-trait or phylogeographic run (SVSGeneralSubstitutionModel, rateIndicator, relativeGeoRates, relGeoRate_A_B columns, traitClockRate) and wants to know which routes or transitions are supported, wants BSSVS or "SpreaD3-style" Bayes factors, asks what the migration or transition rates mean or what their units are, wants a migration network figure, or wants to combine several replicate runs - even if they only say "which routes are significant" or "summarise my phylogeography log". BEAST 2 only (not BEAST X / BEAST 1 logs).
---

# BSSVS migration routes (BEAST 2)

Turns a BEAST 2 discrete phylogeography run into the three things people usually want:
which routes the data support (Bayes factors), how fast migration is along them (absolute
rates with units), and a figure. Everything is computed by one script,
`scripts/bssvs_routes.py`, which reads the model from the XML instead of assuming it, so
it works for symmetric and asymmetric models, any number of locations and any Poisson prior.

## What you need

- The **BEAST 2 XML** that was run. The script needs it for the location names (in state
  order), whether the model is symmetric, the location frequencies, the Poisson prior on the
  number of routes and the trait clock. Do not guess these from the log: the prior in
  particular changes every Bayes factor.
- One or more **trace logs** (`.log`) of that XML. Replicate runs with different seeds can be
  passed together; each gets its own burn-in and the samples are pooled.
- Python 3 with numpy and matplotlib.

The trees files are not needed.

## Workflow

1. **Find the files.** Ask for the XML if only a log was given. If there are several logs,
   check that they come from the same XML (same columns) before pooling them.

2. **Run the script** (paths are examples):

   ```bash
   python3 <skill-dir>/scripts/bssvs_routes.py \
       --xml analysis.xml \
       --log run1.log run2.log \
       --out results/myvirus
   ```

   Options: `--burnin 0.1` (fraction of each log), `--threshold 3` (BF above which a route
   is called supported), `--order A,B,C,...` (ring order of the locations in the figure; put
   neighbouring regions next to each other so that the supported arrows are short),
   `--time-unit year` (only a label: the rates are in whatever unit the tip dates are in),
   `--trait <id part>` (if the XML has more than one discrete trait), `--no-figure`,
   `--prior-inclusion p` (only if the XML has no Poisson prior on the indicators).

   It writes `<out>_routes.csv`, `<out>_report.md` and `<out>_network.png/.pdf`, and prints
   the supported routes.

3. **Check the diagnostics before reporting.** Open `<out>_report.md`. If any ESS is below
   200, or if replicate runs disagree on a route's inclusion probability by more than about
   0.1, say so first: inclusion probabilities near 0 or 1 converge slowly, and a BF from a
   poorly mixed chain can be off by a large factor. Look at the figure too; if labels collide,
   rerun with a different `--order`.

4. **Report.** Give the supported routes as a table (route, posterior inclusion probability,
   BF, rate with 95% HPD), state the units of the rates, and add the interpretation notes
   below that apply. Point to the CSV for all routes. Keep the numbers as the script gives
   them: a route that is on in every sample has no finite BF estimate, only a lower bound
   ("BF > 14,000"), and should be reported that way rather than as infinity or as a
   specific number.

## How to explain the results

The full derivations are in `references/method.md`; read it if the user asks how something is
computed or wants a methods paragraph. The short version:

- **Bayes factor** = posterior odds / prior odds that the route is in the model. The posterior
  probability is the fraction of samples in which the route's indicator is on. The prior
  probability is E[N]/M, where N = offset + Poisson(lambda) is the prior on the number of routes
  switched on and M the number of possible routes (BEAST's bit-flip operators make the prior on
  N exactly that Poisson). With the BEAUti default (offset K-1, lambda = ln 2), 50% of the prior
  mass is on the smallest network that connects all locations. Kass & Raftery (1995): BF 3-20
  positive, 20-150 strong, > 150 very strong.
- **Migration rate** = trait clock rate x normalised Q entry
  = mu * r_ij * pi_j / sum_k pi_k sum_{l!=k} r_kl pi_l: the expected number of moves from i to
  j per lineage per unit time, in the units of the tip dates (usually years). Its inverse is
  the expected waiting time for that move on one lineage. It is summarised over the samples in
  which the route is on. The `relGeoRate_*` and `relativeGeoRates` columns in the log are
  relative rates without units; only their ratios mean anything.

Interpretation notes worth passing on:
- Support is not volume: a strongly supported route can have a low rate.
- No support is not evidence of no migration. Locations with few samples rarely get support.
- The symmetric model cannot tell the direction of spread; the asymmetric model can.
- Rates are per lineage. They are not counts of introductions (that needs Markov jumps /
  stochastic mapping, which plain BSSVS runs do not log).
- BFs depend on the prior on N and on how unevenly the locations were sampled.

## Things that go wrong

- **Asymmetric XML says `dimension="15"` but the model has 30 rates.** BEAST_CLASSIC resizes
  the indicator and rate parameters to K(K-1) at run time. The script takes the number of rates
  from the `symmetric` attribute (default true), never from `dimension`.
- **Column names lack the partition prefix.** BEAST 2 logs `traitClockRate.c:geo_location` as
  `traitClockRate.geo_location`; the script matches both forms.
- **No `relGeoRate_A_B` columns** (no `SVSGeneralSubstitutionModelLogger` in the XML): the
  script falls back to `rateIndicator.k x relativeGeoRates.k`, in BEAST's order (row by row,
  upper triangle if symmetric; row by row skipping the diagonal if not).
- **Trait clock is not a strict clock**: the script needs a single `clock.rate` (estimated
  and logged, or fixed). With a relaxed trait clock it stops; report Bayes factors with
  `--no-figure` after setting the clock aside, or ask the user how they want rates summarised.
- **BEAST X / BEAST 1 logs** (`location.indicators`, `location.rates`) use a different layout
  and a different prior setup; this skill does not handle them.
- **BEAST_CLASSIC 1.6.4 known issues** (not about this skill, but users hit them): the
  asymmetric BSSVS model can crash mid-run when the indicators switch off enough routes to
  disconnect a location, and ancestral root locations can be drawn from rejected proposals,
  biasing root-state summaries of the trait trees. Neither affects the Bayes factors or rates
  computed here from the trace log.
- **All runs write the same trait-tree file name** (`<trait>_tree_with_trait.trees`), so
  replicate runs must be in separate folders; the report labels logs by folder when the file
  names are the same.
