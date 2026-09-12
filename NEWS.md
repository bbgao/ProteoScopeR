# ProteoScopeR 1.0.0

- Uses the MIT License with consistent v1.0.0 package, citation, and
  About-page metadata.
- Uses explicit acquisition-method and processing-platform selection; automatic
  platform recognition is disabled and submitted files are validated against the
  selected platform contract.
- Uses red for positive values, white for zero, and blue for negative values in
  effect-agreement heatmaps.
- Implements `method = "minprob"` through
  `imputeLCMD::impute.MinProb(q = 0.01, tune.sigma = 1)` and records the
  implementation, parameters, package version, and seed with the analysis.
- Adds validation that preserves observed values and sample order, rejects
  unsupported configuration fields and invalid recommendation types, and
  records review IDs, scientist rationales, model provenance when supplied, and
  export-only pseudonymization choices.
- Adds regression tests, a release-validation script, Docker build instructions,
  and a GitHub Actions R-CMD-check workflow.
- Renders an explicit empty state when no differential rows have finite effects
  and adjusted P values, avoiding plot warnings during automated validation.
- Documents the locked September 12, 2026 group-only case study and its
  reproducibility materials separately from the software package.
