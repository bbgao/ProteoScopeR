# ProteoScopeR v1.0.0 release checklist

Do not create the GitHub Release or `v1.0.0` tag until every item below is
complete and recorded.

## Software validation

- [ ] Run `source("tools/validate_release.R")` in a clean R 4.4.x environment.
- [ ] Run `R CMD build .`.
- [ ] Run `R CMD check --as-cran ProteoScopeR_1.0.0.tar.gz` with zero errors and
  no unreviewed warnings or notes.
- [ ] Confirm that all GitHub Actions R-CMD-check jobs pass on Windows, macOS,
  Ubuntu release, and Ubuntu devel.
- [ ] Build and start the Docker image; record the image digest and test date.
- [ ] Record package versions and the test/session output with the release.

## Scientific and data provenance

- [ ] Confirm the package version is 1.0.0 in `DESCRIPTION`, `NEWS.md`,
  `CITATION.cff`, the About page, and package startup files.
- [ ] Confirm `method = "minprob"` delegates to
  `imputeLCMD::impute.MinProb(q = 0.01, tune.sigma = 1)` and that its regression
  tests pass.
- [ ] Confirm the September 12, 2026 case-study bundle contains the locked
  configuration, scientist decision audit, execution receipt, checksum manifest,
  matrices, result tables, package versions, and session information.
- [ ] Confirm every clinical data file is cleared for public distribution or move
  it to a controlled-access location before publication.

## GitHub release

- [ ] Merge the documentation and workflow updates only after reviewing the
  failing Actions logs.
- [ ] Create an annotated tag: `git tag -a v1.0.0 -m "ProteoScopeR v1.0.0"`.
- [ ] Push the tag and create the GitHub Release from that exact tag.
- [ ] Attach the validated source tarball, the case-study evidence archive
  `ProteoScopeR_analysis_bundle_20260912.zip`, and, if applicable, the Docker
  digest.
- [ ] Archive the tag with a durable DOI before citing the software release.
