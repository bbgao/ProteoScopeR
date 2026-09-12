# ProteoScopeR v1.0.0 case study

This directory documents the locked September 12, 2026 ProteoScopeR v1.0.0
case-study analysis. The dataset contains 69 samples and 3,667 imported protein
groups. Overall detection of at least 30% retained 3,662 protein groups; all
samples were retained.

The approved analysis used an independent group-only design, `~ 0 + group`,
with nAMD–Ctrl, pmCNV–PM, and nAMD–pmCNV contrasts. Age and sex were excluded
from every configured model so that the same group-only specification could be
used with the protein-level MSstats adapter. This choice supports software
comparison; it does not establish causal clinical effects.

The locked workflow used cyclic-loess normalization. The complete-data branch
used `imputeLCMD::impute.MinProb(q = 0.01, tune.sigma = 1, seed = 1701)` for
limma and the ordinary linear model. proDA, MSstats, and msqrob2 used the same
cyclic-loess-normalized incomplete matrix. All five workflows used the same
group-only design and the thresholds adjusted P < 0.05 and absolute log2 fold
change >= 0.5.

`proteoscope_config_v1.0.0.yaml` records the v1.0.0 analysis choices. The
approved configuration, decision audit, execution receipt, matrices, result
tables, package versions, session information, and checksum manifest should be
distributed together as the analysis bundle. They are the authoritative record
of the completed run.

## Reanalysis

`reanalyze_v1.0.0.R` creates a new group-only v1.0.0 analysis from an extracted
v1.0.0 analysis bundle and writes a fresh output directory. It is intended for
sensitivity analysis or regeneration after review of dependencies and settings.
It does not replace the saved approved configuration or execution receipt.

```bash
Rscript case-study/reanalyze_v1.0.0.R /path/to/extracted_v100_bundle /path/to/new_output
```

## Data-release requirements

The case-study matrices and metadata are clinical research data. Confirm consent,
institutional approval, de-identification requirements, and any durable public
data accession before retaining them in a public source repository. The MIT
License applies to ProteoScopeR software only and does not itself license the
case-study data.
