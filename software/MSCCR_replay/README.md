# MSCCR tissue and blood score replay

This package reproduces ten AUROCs for contemporaneous microscopic activity and six sampling estimates for the pooled inflammatory bowel disease cohorts. It uses fixed expression references and fixed weights. It does not refit the development models, reproduce all analyses of this cohort or forecast relapse.

## Inputs and execution

Use Python 3.13 with NumPy and pandas. Exact tested versions appear in requirements.txt. No Internet connection is used by the program. The four original compressed GEO files are not redistributed. Their public locations and required SHA-256 checksums appear in tables/Clinical28_sources.tsv. Place all four files together under a directory named geo and keep the files compressed. Run from this directory with Python assertions enabled.

~~~bash
python -B replay.py --input geo
~~~

The program verifies each digest and prints aggregate results. The original GEO files include participant codes. These are used only to match records in memory. The package includes no individual measurements or participant identifiers.

## Analysis

GSE193677 and GSE186507 are tissue and blood measurements from the same registry. The tissue calibration subset comprised 376 people without a recorded local Nancy index. The evaluation included 1,183 graded biopsies from 543 other participants. The highest observed Nancy index and the maximum tissue RNA score for each participant can come from different biopsies. An index of at least 2 defines microscopic activity. Endoscopic remission is the visit-level study annotation.

Marker denotes the tissue S100A8 and S100A9 model. Lineages adds lineage proxies. Programs also includes expression programs. Blood denotes the paired circulating score. Rank-based AUROCs are checked against the supplied tables with an absolute tolerance of 1e-9. Sampling calculations enumerate possible draws without replacement, giving equal weight to each participant. The output includes sample counts, active cases and the AUROCs in each comparison.
