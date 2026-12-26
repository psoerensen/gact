# Cohort review for v1

The comparison is against the Pan-UKB EUR quantitative, both-sex IRNT
columns in [pairs.tsv](pairs.tsv). See [source pins](sources.tsv) for study
N and hashes and [eligibility](eligibility.tsv) for decisions. Each selected
asset is the Catalog harmonised 1-based GRCh38 file. The older harmonised
tables use hm fields for coordinate, effect allele and beta, together with
standard_error and p_value. The original build cannot be inferred from the
article's publication year. Do not lift the harmonised files a second time.
All selected studies are continuous. There is no separate common disease
control panel, but participants in cohort and case-control substudies can
be reused. No participant-level linkage was available.

## External blood pressure

[Rowell and colleagues](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2855821)
describe a US Kaiser Permanente Research Bank sample. The study's
population-specific analyses, methods and Supplement 1 distinguish this
from a UKB meta-analysis. The Catalog submissions for
[SBP](https://www.ebi.ac.uk/gwas/studies/GCST90992861) and
[DBP](https://www.ebi.ac.uk/gwas/studies/GCST90992865) each have
176,457 participants in the European-labelled files. The paper combines
European and West Asian ancestry at >95% assignment. TOPMed imputation,
a 0.1% MAF floor and 0.8 INFO threshold were reported. The GWAS used
REGENIE with age, age squared, sex, specimen type and PCs. Measurements
are longitudinal outpatient means before antihypertensive treatment.
The source is GRCh38. Do not infer direct mmHg comparability to a UKB
normal score. Verified separate cohort by recruitment and GWAS composition.
Allow paired BP sensitivity only, with shared participants across traits.
Do not add GERA as a second independent US cohort.

[Hoffmann](https://pmc.ncbi.nlm.nih.gov/articles/PMC5370207/) distinguishes
GERA-only analyses from ICBP and UKB combinations. The deposited GERA
strata span ancestries. The SBP header lacks a supplied SE.
[Ehret](https://pmc.ncbi.nlm.nih.gov/articles/PMC5042863/) and Supplement
sections 3.2–3.3 separate chip analyses from UKB validation and selected
stage 5 combinations. The 201,529 headline is not an all-SNP UKB-free
guarantee. Catalog reports 128,272 variants, while
[Liu](https://pubmed.ncbi.nlm.nih.gov/27618448/) used an exome array.
[Evangelou](https://pubmed.ncbi.nlm.nih.gov/30224653/) combines UKB and ICBP.

## Lipids

[Teslovich](https://pmc.ncbi.nlm.nih.gov/articles/PMC3039276/) Supplement 1
covers 46 studies. Lipid-lowering medication exclusions have exceptions
including Fenland and EPIC Norfolk. The [Willer](https://pmc.ncbi.nlm.nih.gov/articles/PMC3838666/)
GWAS plus Metabochip builds on prior GLGC data. Its supplement lists
UK samples including EPIC-Norfolk subgroups and heterogeneous fasting
and medication handling. LDL was direct or Friedewald-derived, unlike
direct UKB LDL. Residuals were quantile normalised after adjustment for
age, age squared and sex. Use signed effects on the supplied scale.
Catalog's discovery N of 94,595 for both Willer files must not be used
as per-SNP N. The source joint analysis includes additional samples and
the broader paper has some non-European contributors. Check each file's
N, and keep ancestry scope under review even with an EUR label.
These studies predate the large UKB GWAS releases. That timing excludes
reuse of those analyses but cannot exclude co-enrolment. The older pair
is historical sensitivity only. Avoid the standard [Graham](https://pubmed.ncbi.nlm.nih.gov/34887591/)
UKB-inclusive release.

## Glycaemic traits

[Chen](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610958/) Supplementary
Table 1 lists UK cohorts including Ely, Fenland, EPIC-Norfolk, TwinsUK,
Whitehall II and Generation Scotland. The UK Biobank strings in the
Fenland-OMICS and Oxford Biobank rows refer to arrays. UKB BMI lookups
and downstream T2D analyses in the paper and Supplementary Note are
distinct from the input cohorts for the [MAGIC EUR files](https://www.magicinvestigators.org/downloads/index.html).
No UKB recruitment arm was found in that table. Medication and diagnostic
exclusions removed diabetes according to cohort-specific criteria.
Fasting glucose is BMI-adjusted. HbA1c can also reflect erythrocyte biology.
The paper describes raw and normalised residual analyses. Do not equate
beta units across releases without file-specific confirmation.
[Dupuis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3018764/) and its supplement
describe fasting glucose in non-diabetic populations including UK cohorts.
Fasting measurements are proxies for the discovery glucose phenotype.
Older MAGIC releases (including [Wheeler](https://pubmed.ncbi.nlm.nih.gov/28898252/))
do not establish new independent samples. GLGC and MAGIC have contributors
in common, including EPIC-Norfolk. Avoid independent-study meta-analysis
of these panels or repeated releases.

## Further leads

[FinnGen](https://www.finngen.fi/en/access_results) requires a form and
email instructions. No registration was submitted. The [deCODE index](https://www.decode.com/summarydata/)
links lipid results through an access form. Iceland-only composition was
not verified. HUNT [data access](https://www.ntnu.edu/hunt/data/) does
not by itself establish an unrestricted matching six-trait release.
[Chen CY](https://pubmed.ncbi.nlm.nih.gov/38116116/) has Taiwan-specific
accessions outside the EUR LD scope, alongside pooled analyses including
UKB. Do not substitute hypertension, diabetes, lipid treatment response
or a combined multi-biobank file for quantitative trait replication.
