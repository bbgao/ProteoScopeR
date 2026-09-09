# ProteoScopeR v0.2.4 — method comparison figures

Released 2026-09-08. Based on the supplied v0.2.3 source archive.

- Added `plot_normalization_comparison()` with all successful normalization
  methods in shared-axis sample-distribution panels, and within-group SD plots.
  Boxplot statistics use every finite observation. Sample order and group colors
  are held constant across panels; sample identifiers are available in plot data.
- Added `plot_missing_comparison()` with observed/imputed densities, a shared
  bandwidth and fixed axes, counts of filled entries and retained features, and
  feature-retention bars. Density curves use all finite entries. proDA is omitted
  from density panels because it does not impute values.
- Added `compare_differential_methods()` and `plot_differential_comparison()` for
  one contrast, selected engines, and explicit adjusted-P/log2FC thresholds.
  Figures include volcano facets, pairwise effect scatterplots and exact set
  intersections. Counts distinguish available, testable, included and excluded
  features. The common-testable option preserves each engine's original adjusted
  P values. Empty intersections are explicit; duplicate result rows are rejected.
- Added Shiny comparison views and PDF/300-dpi PNG downloads with adjustable
  dimensions. Each view shares the same plotting functions as scripts. Changing
  display thresholds updates the new differential plots and counts together.
- Record matrix checksums, dimensions and missing counts for successful
  differential engines so users can distinguish model comparisons from changes
  in the full preprocessing workflow.
- Retained the existing comparison computations and before/after diagnostics.
  Normalization/missing comparisons now record the settings used to compute them.
- Missing-data comparisons and diagnostics run sequentially when the optional
  future.apply package is absent, instead of failing before running any method.
- Added a case-study figure script, exact supporting tables, figure provenance,
  comparison audit and regression tests. Historical case-study inputs and approved
  statistical results remain preserved.

These figures demonstrate method behavior and sensitivity. They are not
ground-truth benchmarks, and no method is selected by maximizing discoveries.
