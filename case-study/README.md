# Experimental aqueous humor case study

This folder contains the real experimental inputs and recalculated results used
in the revised Technical Note. It is a workflow case study, not a benchmark
against known concentrations or a comparison with the published study's results.

## Inputs and results

`input/` contains the supplied DIA-NN protein-group and precursor matrices,
original sample metadata, and the native ProteoScopeData object from September 4.
The native object preserves the exact sample annotations used to approve this
analysis. The inputs contain 3,667 protein groups, 24,632 precursor features,
and 69 samples. Their recorded MD5 checksums match the supplied files.

`results/` contains the recalculated proDA and limma results, annotations, counts,
input and final QC, approved configuration, execution receipt, decision audit,
and session information. Both engines received the median-normalized protein
matrix without imputation. Selection required BH-adjusted P < 0.05 and absolute
log2 fold change >= 0.5, separately by engine and contrast.

| Contrast | proDA selected | limma selected | Shared |
| --- | ---: | ---: | ---: |
| nAMD-Ctrl | 13 | 15 | 13 |
| pmCNV-PM | 0 | 0 | 0 |
| nAMD-pmCNV | 32 | 61 | 32 |

The original 33 sample decisions are historical records. Corrected input QC
flags four samples; three remain flagged after median normalization. All 69
samples were retained. Limma has non-estimable entries in one nAMD-Ctrl row and
three pmCNV-PM rows; these entries are not significant. proDA returns finite
P values for all 3,667 features in each contrast.

## Reproduce

Install ProteoScopeR 0.2.3, proDA and limma, then run:

```sh
Rscript case-study/reproduce_case_study.R
```

An optional first argument chooses another output directory. The script reads
the original native data and the approved configuration, fits both engines,
and writes a new execution receipt and reproducibility bundle. The supplied
`results/` directory is preserved. Package versions and numerical libraries
can produce small floating-point differences; compare estimates, uncertainty
and selection counts rather than expecting cross-platform byte identity.

To exercise the Shiny input module, select **DIA → DIA-NN** and provide
`input/pg_matrix.tsv`, `input/pr_matrix.tsv`, and `input/metafile.csv`. Verify
the metadata and group-only design before reviewing and running the analysis.
The case-study files accompany the source ZIP and are excluded from R package
installation by `.Rbuildignore`.
