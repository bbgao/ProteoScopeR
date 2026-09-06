# ProteoScopeR release checklist

## Source and metadata

- [ ] Confirm `DESCRIPTION` version, date, author, license, and dependencies.
- [ ] Confirm every R source header reports version 0.2.3.
- [ ] Regenerate `NAMESPACE` and `man/` with roxygen2 and review the diff.
- [ ] Confirm no MSstatsConvert import API or dependency reference is present.

## Automated validation

- [ ] Run `devtools::document()`.
- [ ] Run `devtools::test()`.
- [ ] Run `devtools::check(args = c("--as-cran"))` with zero errors and warnings.
- [ ] Run checks on Windows, macOS, and Linux.
- [ ] Test installation with only required Imports installed.
- [ ] Test optional engines individually and verify explicit unavailable-engine messages.

## Application validation

- [ ] Launch the installed application with `ProteoScopeR::run_app()`.
- [ ] Exercise all eight module Help tabs.
- [ ] Import representative DDA, DIA, Olink, SomaScan, and generic datasets.
- [ ] Verify demo subjects are unique and the design is independent.
- [ ] Compare one-worker and multi-worker differential results.
- [ ] Verify the statistical-engine cutoff table for multiple engines and contrasts.
- [ ] Export and reproduce a complete analysis bundle.

## Release artifacts

- [ ] Build the source package with `R CMD build .`.
- [ ] Test the built tarball with `R CMD check ProteoScopeR_0.2.3.tar.gz`.
- [ ] Validate the Docker image and health endpoint.
- [ ] Update `NEWS.md`, `CITATION.cff`, and checksums.
- [ ] Tag the exact reviewed commit as `v0.2.3`.
