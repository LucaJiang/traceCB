# Core audit and rerun, 2026-10-02

Production branch: `fix/ldsc-core-rerun-20261002`, baseline `6248606`.
Run root: `/home/wjiang49/traceCB_core_rerun_20261002`. Historical results are
comparison data only. Current scope is three cohorts (EAS_eQTLGen, EAS_GTEx,
AFR_eQTLGen), all seven curated simulation families, and EAS_eQTLGen-only
S-LDSC / ORA / pathway analyses.

## Demonstrated errors and statistical contracts

* **Executed LDSC fixed-intercept SE:** `get_coef` supplies
  $y_w=\sqrt{w}(y-c)$, so residuals must be $y_w-X_s\hat\beta_s$.
  The free-slope covariance is
  $[e^Te/(n-k)](X_s^TX_s)^{-1}$, with $k=p-1$ and fixed-intercept SE zero.
  Scientific WLS point estimates, working weights, existing positive weight
  floor and native heritability / correlation bounds are retained. No robust or
  jackknife estimator replaces production SEs.
* **Auxiliary regression:** the old fixed branch only solved coefficient 1.
  All free slopes now solve their own Gram system; vector and column responses
  share a documented return shape. Empty, nonfinite, nonpositive sample sizes or
  weights and nonpositive residual degrees of freedom raise explicit errors;
  singular systems raise `LinAlgError`, without pseudoinverse regularization.
  Finite negative cross-LD is allowed. Single-population inverse-LD weighting
  requires positive LD. Cross-population weights keep the established max(LD,1).
* **Auxiliary jackknife (not executed by production):** for B delete-block
  estimates the covariance is $(B-1)/B\sum_b(\beta_{(-b)}-\bar\beta)^2$.
  The previous sample-covariance multiplier gave an SE inflation of
  $\sqrt{B/(B-1)}$. Direct delete fits now handle scalar and multivariate cases
  and use the same adjusted-response convention as `regression`.
  This agrees with the pseudovalue normalization in
  [upstream LDSC](https://github.com/bulik/ldsc/blob/master/ldscore/jackknife.py).
* **GMM moment equations:** for target k, $\lambda=A\Omega_j[:,k]/\omega_{j,kk}$
  and $V_k=A\Omega_jA^T+SCS+\Sigma_o-\omega_{j,kk}\lambda\lambda^T$.
  Solving $V_kq=\lambda$ gives $\hat b=q^Tb/(\lambda^Tq)$ and
  $SE^2=1/(\lambda^Tq)$. Both one- and two-tissue equations, including
  off-diagonal sampling overlap and other-cell covariance, agree with an
  independently whitened scalar GLS reference. Replacing matrix inverses by
  solves leaves valid results unchanged. Native fallback for nonpositive
  fitted variance is retained; unidentifiable zero/negative marginal genetic
  variance now explicitly returns native estimates. Invalid sampling SEs,
  proportions, or other-cell variance are rejected, without introducing floors.
* **Tissue proportions:** distinct cell types must be selected by index, not by
  unequal floating-point proportions. Equal-sized different cell types were
  wrongly excluded from ordered cross terms. Current proportions are validated
  for uniqueness, finite nonnegative values, and sum to 100%. Nonfinite LDSC
  significance cannot pass the per-gene GMM gate.
* **Unused PD utilities:** a zero-eigenvalue matrix is not positive definite.
  Helpers now require finite symmetric matrices with strictly positive
  eigenvalues, validate shrink factors, and preserve caller arrays. The legacy
  explicit diagonal fallback remains; these helpers are not on production paths.

## Validation and timings

`tests/test_fixed_intercept_se.py` was restored from the reference run and
independently expanded by `test_ldsc_audit.py` and `test_gmm_audit.py`.
Analytic coverage includes c=0/1/0.37, heterogeneous per-SNP sample sizes,
multiple free slopes, free intercepts, invalid shapes/weights, rank deficiency,
empty filters, delete-block normalization, sample overlap, tissue covariance,
and nonmutation. Exact logs and benchmark observations are in run provenance.

The isolated SE-only source snapshot passes 75 tests and exactly reproduces the
EAS_eQTLGen/QTD000021/chr22 historical pilot: 321 genes; GMM 143, tissue 72;
traceC/traceCB eGenes 113/125; significant pairs 8,227/9,981.

Five warmed, single-thread Numba measurements of 30,000 tissue GMM evaluations:
inverse median **0.12921 s**, solve median **0.10654 s**, **1.213×** speedup;
accumulated point estimates agree to 1e-12. Timings exclude compilation.

The optional chr22 sharding arguments retain global replicate IDs and assign
architectures before slicing genes. An exact paired check covers 2 replicates
and 4 genes: 1,568 SNP rows and 40 gene-method rows match unsharded execution.
Column-first LD selection avoids copying all gene annotations for each gene;
representative values/order are independently checked against the original
row-first expression. The formal chr22 campaign retains the reference run's
5 scenarios × 100 replicates × 1,228 genes, not a small-window SNP limit.

## Alleles, input reuse, and interpretation

GTEx input content is audited directly; old script text or a historical report
is not sufficient evidence to flip effects. The 22-chromosome source sample
contains ALT-first effects after resolving multiallelic rsID matches. On the
QTD000021/chr22 pilot all **818,610** harmonized tissue pairs match the expected
ALT-to-target allele sign, with zero reversed effects or incompatible alleles.
[GTEx effect definition](https://sites.google.com/broadinstitute.org/gtex-faqs/home).
Coordinate conversion and GTEx enrichment remain explicitly outside scope.

The real model continues to use identity sampling-error C and fixed LDSC
intercepts [1,1,0], as in the established no-overlap analysis. Arbitrary overlap
is tested in the public GMM kernels; no overlap parameter is inferred without
data. Seed mappings and true/estimated omega modes remain unchanged. Increased
significant calls must be interpreted jointly with null calibration and
independent replication, not labelled new confirmed biology.

## Reproduction

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  /opt/anaconda3/envs/py312/bin/python -m pytest -q
```

Runners in `rerun/` use explicit output roots, immutable input links, bounded
inner threads, a shared admission budget, atomic state files, identity-aware
resume, and independent scheduler locks. No shared editable install is used.

## Downstream corrections frozen separately from core models

BCX2 quantitative blood phenotypes had incorrectly been passed as case-control
traits to `coloc.abf`. The original [BCX2 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7480402/)
specify rank-based inverse-normal transformed residuals. The configured 14 BCX
traits now use `type=quant, sdY=1`; the three BBJ disease traits retain `type=cc`.
Unknown trait names require explicit metadata. Both discovery and external
replication coloc use the same metadata helper. An independent Wakefield ABF
calculation verifies the quantitative 0.15 versus case-control 0.2 prior SD in
installed coloc 5.2.3. The 17-trait panel and PP4 > 0.70 threshold are retained.
Coloc input GWAS chromosomes are cached without changing row order or joins.

AFR eSNP export previously fell back to every significant raw target SNP for
skipped genes, although the fitted native comparison only tests the intersection
of three QTL and three LD inputs. The reference run's audited reconstruction is
ported here: per-gene counts are checked, and mismatches trigger exact native
joins, NSNP and significant-count assertions. This affects export consistency,
not the core model. All three selected cohorts will be recomputed and validated.

### Production-discovered invalid working variance

The first full real-data batch exposed a 1,589-SNP fit in
EAS_eQTLGen/QTD000066/chr11 with one nonpositive cross working variance (minimum
−0.866257). Its second marginal initial prediction reached −0.889670. The old
implementation converted the resulting negative weight to the existing lower
weight bound; this is not a valid variance model. The saved NPZ and independent
reconstruction are in `provenance/invalid_ldsc_*`.

No new variance floor is introduced. A failed main LDSC fit now produces an
explicit `invalid_main` summary with native SNP counts and no GMM output. A failed
tissue LDSC fit records `invalid_tissue` and retains valid traceC estimates.
`LDSC_REASON` records the actual exception. Three integration tests verify these
paths and the equal-cell-proportion cross term; the full suite passes **107 tests**.
This runner-only correction is frozen separately. At this stage simulations imported
an immutable snapshot of the original tested core freeze `68c1b35`; this
runner-only correction did not change scientific simulation functions. Real-data tasks with obsolete identities must be
rerun. Failed and superseded attempts remain distinguishable in logs/provenance.

## Formal execution and reporting checks

The formal inventory contains 606 small-window settings (100 replicates and
2,000 SNPs each), 6,500 chr22 shards covering five complete scenarios, 660 real
chromosome tasks, 510 cohort/study/trait coloc tasks plus one external comparison,
and 400 mashr fits. S-LDSC has 726 annotation/chromosome and 198 trait/annotation
tasks, exclusively EAS_eQTLGen. Native task and consolidated manifests retain
failed/pending states until independent checks pass.

Four mashr checks compare the unmodified sequential canonical-PCA driver with
independent replicate fits. Selection and fit statuses agree exactly; maximum
observed numerical difference in the final campaign is 6.791e-12. This is numerical agreement, not
bitwise equality. The original R driver has no explicit random seed; simulation
draws retain their established component-specific seeds.

The early chr22 scheduler attached a derived `artifact_path` manifest field at
inconsistent times. Resume accepts only either explicitly recomputed identity
(with or without that field), with identical scientific source, argv, seeds and
inputs. Producer hashes are preserved. No historical-run output is accepted.

Monte Carlo uncertainty uses independent replicate rates. In masked-omega runs
the target h1² is zero: the supplied column named `power` measures rejection at
causal-*labelled* positions, not biological power. Reporting retains this column
under an explicit label and also computes the all-target-SNP rejection rate.
Python modules under `src/tracecb_reports/` generate all required notebook
figures and tables through `main(result_root=...)`; notebooks contain only
configuration/import/call cells and are executed with fresh isolated kernels.

Supplemental coloc renderers used hard-coded eQTLGen filenames. Their selectors
now accept the configured tissue source, and ordinary ggplot legend extraction
uses the existing grid objects rather than an unavailable optional ggpubr
package. Both GTEx and AFR coloc figures are executed after the repair. These
rendering changes do not modify posterior probabilities or selection cutoffs.
The original chr22 paper plots retain their configured **gene** error unit
(across gene means); notebook Monte Carlo intervals explicitly use **replicate**
means across 100 repeats. These uncertainty summaries answer different questions.

## Same-ancestry tissue LD correction and second small-window freeze

Calibration inspection exposed an additional executed error in the main,
robustness and masked-omega simulation drivers. Both the auxiliary single-cell
sample and tissue sample are generated from population 2, but their auxiliary
LDSC call supplied cross-population LD for the tissue marginal and their joint
design. For independent SNP effects with covariance $\omega I$, the marginal
cross-moment is $\operatorname{diag}(R_2\omega I R_2^T)=\omega\sum_k R_{2,jk}^2$.
Both design arguments must therefore be `ld2`, not
$\sum_k R_{1,jk}R_{2,jk}$. The real-data, chr22 and traceCB² calls already use
the correct within-population scores. No scientific threshold or clipping rule
changes with this fix.

`test_simulation_tissue_ld.py` independently verifies this covariance identity
and exercises all three actual driver call paths with distinct LD arrays.
The complete first-stage 606-setting output, matching formula controls and
validation are retained under `results/comparisons/pre_tissue_ld_fix/` and
`provenance/simulation/pre_tissue_ld_fix/`. All 606 small-window settings are
recomputed under a separate tested immutable snapshot. This makes the final
small-window campaign uniform while leaving the already-correct chr22 and
real-data freezes explicit. Paired old-SE controls are also recomputed with
the corrected tissue LD so that they continue to isolate the SE formula.

Before this LD correction, the main estimated-omega null rates ranged from
0.05754–0.06492 (traceC) and 0.05743–0.06668 (traceCB), whereas the true-omega
null gate returns the original rates, 0.050555. The traceC excess cannot be
caused by the tissue-only LD error. Full final calibration, paired deltas and
gating diagnostics must be reported; numerical correctness of WLS SE does not
establish calibration of subsequent plug-in, data-selected inference. No
threshold is tuned to force nominal calibration.

In the segmented robustness design, "null region A" means zero direct causal
effects in A. Marginal effects can still equal $R_{AB}\beta_B\ne0$ because of LD
with causal region B. Its rejection rate is labelled a causal-null-region
diagnostic rather than a global-null type-I error. The main h1²=0 settings and
masked target h1²=0 settings are the relevant global-null calibration controls.

External eSNP reference preprocessing is separately reusable: the EAS_eQTLGen
cache prefix has identical Python AST to the historical reference, each raw
source size/mtime matches, and all 14 cache files are copied and SHA-256 checked.
No historical cohort discoveries, intersections or replication statistics are
reused. Local ORA retains gseapy's established BH family: nonzero-overlap terms
within each query/library, excluding zero-overlap terms.


### Final small-window checks and plot input audit

All 606 final settings pass raw-output comparisons against the first stage:
every native/traceC statistic is exactly unchanged, and all columns in
true-omega and traceCB² settings are exactly unchanged. Tissue statistics change
in 177 settings. The complete test suite now passes **111 tests**. Final main
estimated-omega null rates are 0.057540–0.064920 (traceC) and
0.057505–0.068210 (traceCB); the corresponding MC SE ranges are
0.003389–0.004932 and 0.003382–0.006013. The original and true-omega trace rates
remain 0.050555 (MC SE 0.002412). Paired old-SE controls retain identical draws;
24 selected settings isolate the SE formula after correcting tissue LD.

The supplemental LD illustration had paired the actual 3,833-column genotype
arrays with a different 3,123-SNP regenerated-panel header. Neither the old
coordinate labels nor that header can identify this window. The figure now
uses the actual genotype column indices (1000:3000), explicitly states the
absence of a matching genomic coordinate map, and rejects mismatched mappings
in coordinate mode. No genotype, seed, or scientific computation changes.
Masked-omega paper labels now describe causal-labelled / noncausal-labelled
rejection; the h1²=0 target and non-null auxiliary population do not share a
single biological-power or global-null interpretation. Plot aggregation merges
all 30 validated 100-replicate settings without duplicate parameter/rep/method
keys; power-gain figures wait for both source aggregation tasks.

The actual chr22 LD lookup benchmark uses 32 evenly spaced configured genes
and the full 43,991 × 1,232 pop1 LD table. All arrays and row orders match
exactly. Five warmed repetitions give median 2.177235 s (row-first) versus
0.010157 s (column-first), a 214.4× lookup speedup. This measures only
selection, not file loading or the full simulation pipeline. The reproducible
runner is `rerun/benchmark_chr22_ld.py`; full timing observations and gene SNP
counts are in `provenance/chr22_ld_lookup_benchmark.json`.


The complete chr22 null-gene result also exposes the established marginal
summary convention: through-origin Gaussian regression uses ML residual
variance SSE/n and a normal Wald threshold. For a nondegenerate SNP under the
Gaussian null, Z = sqrt(n/(n−1)) × t_(n−1), up to the numerical epsilon.
At n=100 its reference rejection probability is 0.0539878, lying within the
observed native replicate MC interval [0.053063, 0.054220] (mean 0.053642).
This accounts for baseline finite-sample approximation, not the additional
traceC/traceCB rejection near 0.057. The established ML/Wald association
convention is retained and explicitly labelled; it is not silently replaced
by a t threshold to force the plots to 5%. The analytical check and exact
source fingerprint are in `provenance/chr22_native_wald_diagnostic.json`.
Final plotting-interface checks additionally pass 10 existing tests (these
are a recheck of the relevant subset, not 10 new distinct tests).
