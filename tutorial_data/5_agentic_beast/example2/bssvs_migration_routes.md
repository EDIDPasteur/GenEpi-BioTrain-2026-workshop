# Extracting supported migration routes from a BEAST2 phylogeography log

This tutorial is the companion to the **Agentic Coding** slides. It covers one
concrete task: from a BEAST2 discrete phylogeography (BSSVS) trace log, read
the routes the data support, with Bayes factor support values, and the
migration rates along them in real units (location changes per lineage per
year).

You should already have built a phylogeographic model by hand earlier in the
day (we provide a working log nonetheless), so this session ends with a check
that the extracted numbers are consistent with the model in the log.

## 1. What we are building

The BSSVS model treats every possible route between locations as a relative
rate and an indicator that switches the route on or off. After the run, the
questions are: which routes does the data support, and how fast is migration
on each? The answer is a table of supported routes with Bayes factor support
values and migration rates, a network figure, and a report that explains the
numbers and their caveats.

**The log, `zika_phylogeography.log`.** A working BEAST 2 discrete
phylogeography run: six locations (Africa, Asia, Caribbean, North-America,
Oceania, South-America) with the symmetric `SVSGeneralSubstitutionModel`, 15
rates, BEAUti's default Poisson prior on the number of routes, and a strict
trait clock. It is a working analysis that produced a valid posterior sample.

**The skill, `bssvs-migration-routes.skill`.** A package that contains the
procedure to answer the questions: a `SKILL.md` description,
`scripts/bssvs_routes.py` (the script that computes the numbers from the log),
and `references/method.md` (the full derivations, for when the user asks how
something is computed). Extract it before the session.

## 2. The model

K locations evolve along the tree as a continuous-time Markov chain. Each
possible route has a relative rate r > 0 and an indicator delta in {0, 1}.

- `symmetric="true"` (the default): M = K(K-1)/2 routes, rate i->j = rate
  j->i. Order: row by row along the upper triangle, (1,2), (1,3), ..., (1,K),
  (2,3), ...
- `symmetric="false"`: M = K(K-1) routes, ordered row by row skipping the
  diagonal (row = from, column = to). The XML may declare `dimension="15"`
  for 6 locations; BEAST_CLASSIC resizes it to 30 at run time with a
  warning.

Location order = the codes in the `UserDataType` `codeMap`
(`Africa=0,Asia=1,...`). The SVS logger writes `relGeoRate_<from>_<to>` = r x
delta in that same order.

## 3. Bayes factors

The Bayes factor compares the odds the route is in the model after the data
to the odds before the data:

    p_hat = fraction of post-burn-in samples with delta = 1   (relGeoRate > 0)
    BF    = [p_hat / (1 - p_hat)] / [q / (1 - q)]

where q = E[N]/M is the prior inclusion probability, and N = offset +
Poisson(lambda) is the prior on the number of routes switched on. BEAST's
bit-flip operators make the prior on N exactly that Poisson, truncated at M,
so the routes are exchangeable and each has the same prior inclusion
probability.

With the BEAUti default (offset K-1, lambda = ln 2), 50% of the prior mass is
on the smallest network that connects all locations. Kass & Raftery (1995):
BF 1-3 barely worth mentioning, 3-20 positive, 20-150 strong, > 150 very
strong. BF > 3 is the usual cut-off for "supported".

If p_hat = 1 (on in all n samples), the estimate is infinite; the only
defensible statement is BF > (n - 1) / [q / (1 - q)], the value one "off"
sample would give. If p_hat = 0, BF < 1/[(n-1) (q/(1-q))]. More samples
sharpen these bounds; they do not make an infinite BF meaningful.

## 4. Migration rates

BEAST builds Q from the relative rates and the location frequencies pi, then
normalises it to one expected change per unit time at equilibrium:

    Q_ij = r_ij delta_ij pi_j / S,   S = sum_k pi_k sum_{l != k} r_kl delta_kl pi_l,
    Q_ii = - sum_{j != i} Q_ij

The branch rate model multiplies Q by the trait clock rate mu (`traitClockRate`),
and the site model by its mutation rate (normally fixed at 1). Hence

    m_ij = mu x Q_ij

is the expected number of moves i -> j per lineage per unit of branch length.
Branch lengths are in the units of the tip dates, so with dates in years:
**location changes per lineage per year**. At equilibrium a lineage changes
location mu times per unit time on average (sum_i pi_i sum_{j!=i} Q_ij = 1).

What m_ij is not: the number of introductions. That also depends on how many
lineages were in location i, and is estimated by counting jumps on the tree
(Markov jumps / stochastic mapping).

## 5. Running the analysis

### 5.1. Setup

1. Extract the skill: `unzip bssvs-migration-routes.skill` into a working
   directory, so `scripts/bssvs_routes.py` and `references/method.md` are
   reachable.
2. Verify Python 3 with numpy and matplotlib is available (`python3 -c
   "import numpy, matplotlib"`).

### 5.2. Run the script

The script takes the **XML** that was run, not the log, because it needs the
location names in state order, whether the model is symmetric, the location
frequencies, the Poisson prior on the number of routes, and the trait clock.
All of that is embedded in the log header as comment lines, so extract it
from there (the 191 `#`-prefixed lines at the top, ending in `</input>`) and
pass it as `--xml`.

```bash
python3 <skill-dir>/scripts/bssvs_routes.py \
    --xml extracted_model.xml \
    --log example2/zika_phylogeography.log \
    --out results/zika
```

Options: `--burnin 0.1` (fraction of each log), `--threshold 3` (BF above
which a route is called supported), `--order A,B,C,...` (ring order of the
locations in the figure), `--time-unit year` (only a label), `--no-figure`,
`--prior-inclusion p` (only if the XML has no Poisson prior on the
indicators). It writes `<out>_routes.csv`, `<out>_report.md` and
`<out>_network.png/.pdf`, and prints the supported routes.

### 5.3. Check the diagnostics before reporting

Open `<out>_report.md` first. If any ESS is below 200, or if replicate runs
disagree on a route's inclusion probability by more than about 0.1, say so
first: inclusion probabilities near 0 or 1 converge slowly, and a BF from a
poorly mixed chain can be off by a large factor. The figure too: if labels
collide, rerun with a different `--order`.

### 5.4. Report

The supported routes as a table (route, posterior inclusion probability, BF,
rate with 95% HPD), the units of the rates, and the interpretation notes. A
route that is on in every sample has no finite BF estimate, only a lower
bound ("BF > 14,000"), and should be reported that way rather than as
infinity or as a specific number.

## 6. Writing smoke tests

A smoke test verifies the analysis pipeline before you trust any number.
Write it as a small script (bash or python) that runs the checks in order and
exits non-zero on the first failure. For this task, four checks are enough:

1. **The log parses.** Strip the `#` header and confirm the data lines have
   the expected columns: `posterior`, `likelihood`, `prior`, the rate
   indicators (`rateIndicator.<trait>.1` ... `.<M>`), the relative rates
   (`relativeGeoRates.<trait>.1` ... `.<M>`), and the SVS logger columns
   (`relGeoRate_<from>_<to>`, or the partition-prefixed `.<logger_id>.`
   form). If the header is missing the logger columns, the script still
   works from `rateIndicator x relativeGeoRates`, but the columns must exist.
2. **The XML is the model that made the log.** Extract it from the header
   and confirm it declares the same `SVSGeneralSubstitutionModel` (symmetric
   flag, number of rates M, location names in `codeMap` order), the same
   Poisson prior (offset and lambda), the same trait clock, and the same
   location frequencies. A mismatch here silently invalidates every Bayes
   factor.
3. **The script runs.** Run it with `--out` to a fresh directory and confirm
   it writes all three outputs: `<out>_routes.csv`, `<out>_report.md`,
   `<out>_network.png` and `<out>_network.pdf`.
4. **The diagnostics pass.** Read `<out>_report.md` and confirm: no ESS below
   200; the posterior inclusion probabilities are stable across replicate
   runs (if there are several); and the figure renders without label
   collisions (check the `--order` output).

A smoke test should print `PASS` for each check and exit 0 only when all
four pass. If a check fails, stop before reporting any numbers.

## 7. What the output looks like

The script writes three files:

| File | Role |
| --- | --- |
| `<out>_routes.csv` | Every route: posterior inclusion probability, Bayes factor, migration rate (median and 95% HPD given the route is on) |
| `<out>_report.md` | Supported routes, diagnostics, units, caveats |
| `<out>_network.png/.pdf` | Two-panel network figure: supported routes (BF) and their rates |

The figure is a ring of the locations, with a dashed grey arrow for each
unsupported route and a coloured arrow for each supported route; the left
panel shows the Bayes factors, the right panel the migration rates.

The CSV lists every one of the M = 15 routes, so the numbers below the
supported threshold are visible too. A route that is on in every sample is
reported with a bound ("BF > 14,000") rather than a specific number.

## 8. Interpretation notes

- Support is not volume: a strongly supported route can have a low rate.
- No support is not evidence of no migration. Locations with few samples
  rarely get support.
- The symmetric model cannot tell the direction of spread; the asymmetric
  model can.
- Rates are per lineage. They are not counts of introductions (that needs
  Markov jumps / stochastic mapping, which plain BSSVS runs do not log).
- BFs depend on the prior on N and on how unevenly the locations were
  sampled.

## 9. Limitations to discuss

This session is short, so two limitations are worth naming:

- **The prior comes from the XML.** If the XML was not the one run, every
  Bayes factor is wrong and the diagnostics are the only way to notice.
- **The local model path is optional.** LFM3 1.7B can run the task fully
  locally, but the tutorial treats the Flash models as the primary path
  because they produce more reliable CLI orchestration.

## 10. Supplementary information

Details that are useful but not part of the core workflow.

### 10.1. The agentic workflow

The agent reads the skill's `SKILL.md` before doing anything, which is the
trust boundary of this session. The agent is told to work from the skill
rather than from memory. A working prompt form:

> "Extract the supported migration routes from this BEAST2 phylogeography log
> (`example2/zika_phylogeography.log`). The skill is extracted at
> `bssvs-migration-routes/`. Run `scripts/bssvs_routes.py` with the XML
> extracted from the log header, and report the supported routes with their
> Bayes factors and migration rates, in the units of the log."

The agentic part is extracting the XML from the log, running the script,
checking the diagnostics, and reporting the supported routes with their
rates. The agent is told to read the spec before writing anything.

### 10.2. The tools we point the agent at

The tutorial runs on the agent's ability to read a spec and operate a CLI
script. Tool choice matters for how reliably it does that.

| Tool | Role | Why it is used |
| --- | --- | --- |
| OpenCode (CLI) | Primary agent | Fast, strong at structured output and CLI work; the go-to for this task |
| LFM3 1.7B | Optional, fully local | A small local model. Feasible as a fallback when no API key is
available, but not expected to match the primary path on script tasks |

### 10.3. Things that go wrong

- **Asymmetric XML says `dimension="15"` but the model has 30 rates.**
  BEAST_CLASSIC resizes the indicator and rate parameters to K(K-1) at run
  time. The script takes the number of rates from the `symmetric` attribute
  (default true), never from `dimension`.
- **Column names lack the partition prefix.** BEAST 2 logs
  `traitClockRate.c:geo_location` as `traitClockRate.geo_location`; the
  script matches both forms.
- **No `relGeoRate_A_B` columns** (no `SVSGeneralSubstitutionModelLogger` in
  the XML): the script falls back to `rateIndicator.k x relativeGeoRates.k`,
  in BEAST's order (row by row, upper triangle if symmetric; row by row
  skipping the diagonal if not).
- **Trait clock is not a strict clock**: the script needs a single
  `clock.rate` (estimated and logged, or fixed). With a relaxed trait clock
  it stops; report Bayes factors with `--no-figure` after setting the clock
  aside, or ask the user how they want rates summarised.
- **BEAST X / BEAST 1 logs** (`location.indicators`, `location.rates`) use a
  different layout and a different prior setup; this skill does not handle
  them.
- **BEAST_CLASSIC 1.6.4 known issues** (not about this skill, but users hit
  them): the asymmetric BSSVS model can crash mid-run when the indicators
  switch off enough routes to disconnect a location, and ancestral root
  locations can be drawn from rejected proposals, biasing root-state
  summaries of the trait trees. Neither affects the Bayes factors or rates
  computed here from the trace log.
- **All runs write the same trait-tree file name** (`<trait>_tree_with_trait.trees`),
  so replicate runs must be in separate folders; the report labels logs by
  folder when the file names are the same.

## 11. Files

| File | Role |
| --- | --- |
| `zika_phylogeography.log` | The BEAST2 BSSVS trace log |
| `bssvs-migration-routes.skill` | The skill: `SKILL.md`, script, and method |
| `scripts/bssvs_routes.py` | The script that computes the routes (after extraction) |
| `references/method.md` | The derivations (after extraction) |

## 12. References

- Lemey P, Rambaut A, Drummond AJ, Suchard MA (2009) Bayesian phylogeography
  finds its roots. PLoS Comput Biol 5: e1000520.
- Kass RE, Raftery AE (1995) Bayes factors. J Am Stat Assoc 90: 773-795.
- The skill's `references/method.md` for the full derivations.
