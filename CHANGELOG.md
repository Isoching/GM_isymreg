# Changelog

All notable public-release changes will be recorded in this file.

## Unreleased

## [2.0.0] - 2026-08-25

- Renamed the local working directory from `GM1.0` to `GM_isymreg`.
- Reframed the repository as a reusable MATLAB symbolic-regression engine.
- Moved Aspen, techno-economic, green-methanol application data, and generated results to an external archive.
- Retained the deterministic synthetic project sample used by engine tests.
- Moved the generic user callback into `core/`.
- Removed the TEA-only test from the engine test suite.
- Expanded ignore rules for generated results, local environments, editor files, and MATLAB artefacts.
- Added an explicit provenance and licensing review notice.
- Added a MATLAB R2021b GitHub Actions workflow for the complete engine test suite.
