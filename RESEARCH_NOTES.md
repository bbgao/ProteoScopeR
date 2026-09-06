# Research and statistical notes

ProteoScopeR is designed to make analysis assumptions visible. It does not
replace experimental-design review or statistical judgment.

## Design

- The experimental unit must be represented correctly in sample metadata.
- Repeated subject identifiers should be used only for paired or repeated
  designs; the bundled realistic demo is an independent-groups design.
- Rank deficiency, confounding, and non-estimable contrasts are blocking design
  errors rather than warnings to ignore.

## Missing data

- Observed summaries can support or contradict mechanisms but cannot prove
  MCAR, MAR, or MNAR.
- Imputation methods should be chosen from plausible mechanisms and sensitivity
  of conclusions, not discovery counts.
- proDA, MSstats, and msqrob2 receive normalized non-imputed matrices in the app
  workflow where appropriate.

## Differential abundance

- Engine results are standardized without claiming that incompatible test
  statistics are identical.
- Raw p-value counts are descriptive; adjusted p-values should normally govern
  discovery claims.
- The statistical-engine comparison counts each protein once per engine and
  contrast at fixed 0.05 and 0.01 cutoffs.
- Agreement across engines is sensitivity evidence, not a voting proof of a
  biological mechanism.

## AI-assisted review

- AI recommendations are interpretation inputs, not executable calculations.
- Scientist approval and rationale are required for changes to the locked
  configuration.
- Sample exclusions are never applied automatically.
