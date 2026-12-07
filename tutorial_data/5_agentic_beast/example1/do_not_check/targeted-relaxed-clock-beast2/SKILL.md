---
name: targeted-relaxed-clock-beast2
description: Use when building, editing, or reviewing a BEAST 2 XML that combines an uncorrelated lognormal relaxed clock with continuous per-branch rates, ORC rate-coupling operators, and TargetedBeast weighted tree operators, or when generating the ECDC2026 tutorial target (standard_ucln_orc_target.xml) from a BEAUti baseline. Ships the generator build_targeted_xml.py, pinned package versions, invariants, and the known drift failures with the defect each one prevents.
---

# Targeted relaxed clock with ORC and TargetedBeast (BEAST 2)

This skill produces a BEAST 2 XML that upgrades a standard BEAUti analysis
(HKY + gamma site model, uncorrelated lognormal relaxed clock, constant-size
coalescent) to a design with continuous per-branch rates and two packages of
specialised operators:

- **ORC** (optimised relaxed clock, Douglas, Zhang & Bouckaert 2021):
  constant-distance and NER operators that change node heights and the
  adjacent branch rates together, keeping genetic distances fixed so the
  chain wanders along the likelihood ridge.
- **TargetedBeast** (Duchêne et al.): tree moves guided by parsimony-based
  edge weights, so proposals concentrate on poorly supported or long branches.

## Golden rule: generate, do not hand-edit

Run the bundled generator on the BEAUti baseline XML:

```bash
python build_targeted_xml.py SOURCE.xml [-o OUTPUT.xml] [--chain-length N]
```

- `SOURCE.xml` is a BEAUti "Standard" export (the tutorial's
  `standard_ucln.xml` is the reference input). The generator reads ONLY the
  source file: it copies the alignment and date-trait blocks verbatim and
  takes the chain length from the source unless `--chain-length` is given.
- The default output name is `<source stem>_orc_target.xml`.
- The generator runs a self-check before writing: XML well-formedness,
  dangling `idref`/`@id` references, a grep for the known defect list below,
  and the `ucldMean` initial value. A failure means the design drifted; fix
  the generator, not the output.

Hand-editing the output is the failure mode this skill exists to prevent:
every defect listed below was observed in a hand-edited or no-skill attempt,
and most are silent (the XML parses and the chain runs, but the model is not
the intended model). If the design itself must change, change the generator
template and regenerate.

## What the generator changes relative to the baseline

1. Clock mode: the baseline's discretized clock (`rateCategories`, an
   `IntegerParameter` of per-branch categories) becomes continuous per-branch
   rates (`rates`, a `RealParameter` of dimension 2n-2). ORC's operators
   require the continuous parameterisation.
2. A `RatesPrior` (LogNormal, `meanInRealSpace=true`, scale tied to the
   clock stdev) is added over the rates vector.
3. The operator set is replaced: BEAUti's default tree and clock operators
   give way to TargetedBeast moves, ORC samplers, and the adaptive
   kappa/gamma samplers.
4. The tree initialiser becomes `targetedbeast.init.ensureNoZeroEdgeLength`
   (UPGMA), because TargetedBeast operators reject zero-length edges.
5. The header is pinned to the boot-verified package set (see below).

## Invariants (do not drift)

Each row is a rule, the reason, and the failure the rule prevents.

| Rule | Reason / failure prevented |
|---|---|
| `edgeWeights` (`targetedbeast.edgeweights.ParsimonyWeights`) must be a `<distribution>` INSIDE the posterior compound | Outside the posterior BEAST never invalidates it, so every weighted move reads stale weights for the whole run, silently |
| Use `ParsimonyWeights`, not `ParsimonyWeights2` | v2 threw `ArrayIndexOutOfBoundsException` in this environment |
| Tree init = `targetedbeast.init.ensureNoZeroEdgeLength` with `clusterType="upgma"` | `RandomTree` initialisation can produce zero-length edges that TargetedBeast operators reject |
| Rates vector: `id="rates.c:<dataid>"`, `dimension="2n-2"`, init `1.0`, `lower="0.0"` | ORC operators index the vector by branch; a wrong dimension or a constrained-sum transform breaks the proposals |
| No `LogConstrainedSumTransform` on the rates | The rates are LogNormal-distributed and unconstrained; the transform over-constrains them |
| Clock uses `rates="@rates.c:..."`, never `rateCategories=` | The discretized parameterisation is incompatible with the ORC constant-distance operators |
| `ucldMean` init `0.001` | The Gamma(0.01, 100) prior has mean 1e-4; starting at 1.0 (the BEAUti default) puts the chain far in the prior tail |
| Rate-scaling tree moves use `targetedbeast.operators.IntervalRateCoScaler`, not `IntervalScaleOperator` | Only `IntervalRateCoScaler` declares `branchRates` and `stdev`; the TargetedBeast v2.0.0 examples get this wrong and fail to parse |
| `ScaleAll` (`IntervalScaleOperator`) keeps BOTH children: `<down idref="ucldMean..."/>` and `<up idref="popSize..."/>` | Dropping the `up` child decouples the clock mean from the population size and the joint scaling move degenerates |
| No BEAUti/BICEPS tree operators (`Exchange`, `WilsonBalding`, `ScaleAll` base variant, `NodeHeightOperator`...) alongside the TargetedBeast moves | Two competing operator schemes for the same tree space; the design intent (weighted moves) is lost |
| No stray empty `<operatorschedule spec="OperatorSchedule"/>` | Parses but is a no-op; it signals an unfinished edit |
| Logger file names use `$(filebase).trees` / `$(filebase).log`, never `$(tree)` | `$(tree)` is not a valid BEAST file-name token |
| Header namespace lists only `beast.base.*` packages, no legacy duplicates | Mixed legacy/base namespaces resolve ambiguously and inflate the file |
| `required="BEAST.base v2.7.7:BEASTLabs v2.0.3:TargetedBeast v2.0.0:ORC v1.2.1"` | The boot-verified set. The baseline declares BEAST.base v2.7.8; the target pins v2.7.7 because that is the combination the design was tested with |

## Legitimate variation

These may differ from the gold without changing the model:

- Chain length, `logEvery`, `storeEvery` (run-length choices).
- Operator weights, provided the scheme keeps the same operators and the
  adaptive samplers stay adaptive.
- Taxon set, alignment, and dates: whatever the source XML contains. The
  generator copies them verbatim; date strings with trailing zeros
  (e.g. `2024.6940` vs `2024.694`) are numerically identical, BEAST parses
  both as doubles.
- Element order inside the posterior compound and the operator block.

## Validation checklist

Run after every generation, in order:

1. **Parses and loads.** Boot BEAST with a short chain
   (`--chain-length` or sed to ~300) in an environment with the four pinned
   jars (BEAST.base, BEASTLabs, TargetedBeast, ORC). Expect the benign
   "created but not used in the MCMC" warning for models that act as
   likelihoods; expect no parse errors.
2. **Model matches spec.** Compare against the BEAUti baseline: same data id,
   same taxa and sequence values, `dimension` of the rates vector equals
   2n-2 for the taxon count, all six priors present (kappa, gamma shape,
   popSize, mean rate, clock stdev, rates), `RatesPrior` tied to the clock
   stdev.
3. **Design loggers.** The trace log must contain the posterior, likelihood,
   prior, tree likelihood, tree height, kappa, gamma shape, clock mean and
   stdev, the per-branch rate statistic, popSize, and the coalescent
   likelihood. If a mixed-effects clock is added later, add its design
   loggers too.

The generator's own self-check covers well-formedness, dangling references,
and the defect greps, so a generated file that passes the self-check has
already cleared the mechanical part of checks 1 and 2. The boot test (check
1) needs the package jars and cannot run on a base-only BEAST install.

## Glossary

- **BEAUti**: BEAST's graphical interface for building analysis XMLs.
- **HKY**: Hasegawa-Kishino-Yano substitution model (kappa transition bias,
  empirical base frequencies).
- **G6**: discrete gamma site-rate heterogeneity with 6 rate categories.
- **UCLN**: uncorrelated lognormal relaxed clock; each branch draws its rate
  independently from a LogNormal distribution.
- **ORC**: optimised relaxed clock package (Douglas, Zhang & Bouckaert 2021,
  PLOS Comput Biol 17:e1008322); constant-distance operators plus NER.
- **NER**: Narrow Exchange Rate operator; a small topological move plus rate
  re-proposals that keep selected genetic distances constant. The shipped
  variant `NEROperator_dAE_dBE_dCE` conserves the DAE, DBE, DCE distances.
- **TargetedBeast**: package of tree operators weighted by per-edge
  parsimony/likelihood weights (Duchêne et al.).
- **AVMN**: Adaptable Variance Multivariate Normal operator kernel.
- **Bactrian kernel**: heavy-tailed proposal kernel (Yang & Rodríguez 2013)
  that adapts its step size during the run.
- **RNNI**: Ranked Nearest Neighbour Interchange; a polynomial-time tree
  distance used by BEASTLabs' `RNNIMetric`, which the adaptive NER sampler
  needs.
- **MCMC**: Markov chain Monte Carlo, the sampling algorithm BEAST runs.
- **ESS**: effective sample size, the convergence measure of an MCMC run.
- **UPGMA**: unweighted pair group method with arithmetic means, the
  distance-based tree building used by the `ensureNoZeroEdgeLength`
  initialiser.