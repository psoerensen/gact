# Replication v1 analysis plan

Freeze this plan, pairs.tsv, the accession and checksum inventory, QC decisions,
axis hashes, discovery snapshot, candidate lists, scores, hyperparameters,
annotation weights, LD settings and seeds separately before unblinding.
This plan covers chr22 and chr1 only. No replication outcome enters fitting,
model selection, priors, annotation learning or choice of endpoints. An
independent evaluator joins the locked exports after confirming the K run
passed its own convergence gates. Do not select the best K run on replication.
Amendments require a new version and a new holdout for confirmatory claims.

## Gates

* Classify independence against Pan-UKB separately from possible overlap
  among external studies. Require documented separate recruitment and no
  UKB input or shared controls in the actual file. Require participant-level
  clearance for a zero-shared-person claim. A consortium with unresolved
  UK co-enrolment is exploratory. Never pool releases or count co-analysed
  traits as independent trials. No substitution of binary diagnoses.
* Require provider MD5, indexed/full effect parity, unique oriented alleles
  and identical release maps. Require at least one million finite Z, all
  autosomes represented, at least 100,000 matched HM3 rows and at least
  10,000 observed K markers per chromosome. Flag |mean Z| > 0.1, SD outside
  [0.7,3], or |cross-intercept| > 3 jackknife SE for review. Never use lack
  of significance to establish independence. Report sparse panels separately
  below 50% backbone coverage. Keep non-EUR strata, proxies and different
  treatment policies separate. Study N is context, never a variant N.
* Confirmatory replication requires an eligible independent, same-trait
  and ancestry-compatible resource. Otherwise label every endpoint exploratory
  or unavailable. Hold effects on their supplied scales. Exclude ambiguous
  A/T and C/G alleles unless independent strand and frequency verification
  succeeds. No missing-value replacement. Report available and intended
  denominators and missingness by trait and rank.

## Endpoints

1. Lock the top 100 markers per trait, chromosome and method, breaking ties
   by release index. Clump in descending discovery rank at EUR r² >= 0.1
   within 1 Mb before truncation. For each lead use its exact external allele
   pair, discovery sign and the supplied two-sided p (halve if concordant,
   otherwise one minus half). Report sign fraction, one-sided replications
   with Holm family-wise 0.05 across all scheduled lead tests, including
   missing as non-replicated for the planned denominator, and conditional
   rates among measured leads. Do not replace missing leads with proxies.
2. Compare equal budgets against marginal |Z| and the frozen univariate fit.
   Report incremental replicated loci, exclusive hits and overlaps, matched
   by the same clumping rule. For multivariate vs univariate, report each
   trait's paired change, including negative values. Flag negative transfer
   when a paired 95% interval lies wholly below zero. Do not average it away.
3. For each frozen discovery 95% credible set, compare external lead inclusion,
   intersection, Jaccard, size and physical span against an independently
   fitted 95% set using the same fixed window and priors. Require external
   allele-matched LD, variant N, compatible effects and >=95% window
   coverage including every discovery set member. Otherwise report only
   coverage and measured lead direction. No inference of causality.
4. Replay the locked gminer gene and pathway definitions, build, background
   and window on external statistics. Require identical measured universe,
   complete ranks and available annotation versions. Report Spearman,
   top-20 overlap and enrichment relative to 10,000 size and LD matched
   permutations, seed 2601. Control BH at 5% within each enrichment family.
   Truncated top-marker exports cannot validate full-universe ranks.
5. For fixed standardised-genotype weights w, report signed score association
   w'Z / sqrt(w'Rw) using matched external LD R and comparable per-marker
   samples. Require positive variance, known scale, common samples, complete
   weights and adequate matched LD. Do not claim individual prediction,
   calibration or R² from a summary Z. Otherwise abstain.
6. For paired changes resample 5 Mb physical blocks within each chromosome
   10,000 times, seed 2602, assigning loci by lead position. Use percentile
   intervals and show both chromosomes separately. Suppress intervals with
   fewer than 10 informative blocks. Treat comparisons beyond the scheduled
   lead family as exploratory. No genome-wide extrapolation.
