# ProteoScopeR 1.0.0

- Adopted the MIT License and consistent v1.0.0 metadata; About names Benbo Gao
  and reports the package version.
- Kept explicit platform selection and clarified its validation contract.
- Fixed correlation heatmaps so white is exactly zero, blue negative, red positive.
- Replaced the legacy `minprob` implementation with `imputeLCMD::impute.MinProb`;
  recorded canonical parameters and prevented silent replay of legacy configurations.
- Fixed singleton JSON arrays in recommendation schemas/examples; added strict
  structural/run-specific validation, duplicate-flag checks and review IDs.
- Restored scientist rationale entry/persistence and actual confidence display.
  Flagged samples default to retention; changes and flagged decisions need a reason.
- Added model-provenance recording and concise decision-relevant AI questions.
- Applied export-only pseudonymization and metadata minimization to both AI stages;
  redacted configurations are explicitly non-executable review copies.
- Added version/result checks to generated reproduction scripts and new regression tests.
- Consolidated release documentation; removed stale engineering notes, duplicate
  projects and runtime logs from the release copy. Historical clinical evidence is
  separate from the source package.

Compatibility note: pre-1.0.0 `minprob` was a custom Gaussian imputer, not canonical
MinProb. Historical results keep their original provenance. Validation of this
release in R and Docker is pending; see README.
