# Changelog

All notable public-release changes will be recorded in this file.

## Unreleased

## [2.0.2] - 2026-08-25

- Recorded Yuanjing Zhao as the ISYMREG project author and maintainer in the
  README, authorship record, citation metadata, and provenance notice.

## [2.0.1] - 2026-08-25

- Replaced the incorrectly packaged ISAMO-style synthetic CU/SEC/CAPEX fixture with the six electrolysis surrogate examples distributed with GM1.0.
- Restored the three eCO2R cases (`eCO2_VTU_FE`, `eCO2_VTU_J`, and `eCO2_VTU_SPCE`) and the three water-electrolysis cases (`eH2O_PTJ_FE`, `eH2O_PTJ_HTO`, and `eH2O_PTJ_V`).
- Added clean per-response sample data, deterministic train/validation/test preparation, smoke and production profiles, and a six-case batch runner.
- Removed the sample-level PySR and ISAMO synthetic-benchmark scripts and documentation.
- Clarified that the six samples are target-specific applications of one ISYMREG engine, not six separate algorithms, and require no Aspen, gPROMS, or TEA software.

## [2.0.0] - 2026-08-25

- Renamed the local working directory from `GM1.0` to `GM_isymreg`.
- Reframed the repository as a reusable MATLAB symbolic-regression engine.
- Moved Aspen, techno-economic, green-methanol application data, and generated results to an external archive.
- Included an interim synthetic packaging fixture; this was not the canonical GM1.0 sample suite and was replaced in 2.0.1.
- Moved the generic user callback into `core/`.
- Removed the TEA-only test from the engine test suite.
- Expanded ignore rules for generated results, local environments, editor files, and MATLAB artefacts.
- Added an explicit provenance and licensing review notice.
- Added a MATLAB R2021b GitHub Actions workflow for the complete engine test suite.
