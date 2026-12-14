# Changelog

All notable changes to this project should be documented in this file.

The project uses [Semantic Versioning](https://semver.org/): `MAJOR.MINOR.PATCH`.

## [Unreleased]

### Added
### Changed
### Fixed

## [2.2.2] - 2026-12-14

### Added
- Added optional `enst_id` argument to `UniProt.get_sequence()` to specify the Ensembl transcript used for COSMIC and local REVEL filtering.
- Added a warning when multiple Ensembl transcript IDs are found, while retaining selection of the first.
### Changed
### Fixed

## [2.2.1] - 2026-11-05

### Added
### Changed
### Fixed
- Fixed gnomAD annotation when exome or genome allele count data are missing
- Fixed COSMIC cancer site and histology metadata handling to filter out None values

## [2.2.0] - 2026-10-07

### Added
### Changed
- Improved performance of RevelDatabase module by switching database parsing from pandas to polars
- Improved performance of dbPTM module: Replaced pandas with polars
- Migrated COSMIC datasources from pandas to polars, with lazy loading and filtering support.

### Fixed

## [2.1.2] - 2026-08-20

### Changed
- Improved variant-sequence mismatch messages to report the expected wild-type sequence and variant coordinates.

## [2.1.1] - 2026-08-06

### Fixed
- Improve UniProt alias error handling by returning unresolved aliases as `None` entries and raising a `ValueError` when required alias conversions cannot be resolved.

## [2.1.0] - 2026-07-16

### Added
- Added support for retrieving and annotating in-frame deletions, insertions, and deletion-insertion variants from cBioPortal, COSMIC, and ClinVar.
- Added a variant_types argument for selecting the protein variant types to retrieve (default: missense).
- Added parsing and internal representations for supported protein and genomic variant types.
- Added genomic annotation and assembly-conversion support for indels.
- Extended gnomAD annotation to supported insertions, deletions, and deletion-insertion variants.
- Added an indel retrieval tutorial and corresponding example output.

### Changed
- Restricted REVEL annotation to missense variants.
- Updated the documentation to describe indel retrieval and the variant_types argument.
- Changed cBioPortal to use study-wise genome assembly information if per-mutation is not available.

### Fixed
- Fixed cBioPortal hg38 genomic mutations being incorrectly annotated as hg19.
- Fixed handling of mutations with NAs in cBioPortal.


## [2.0.1] - 2026-07-15

### Fixed

- Changed ClinVar data source class to filter out genomic variants using unsupported genome assemblies

## [2.0.0] - 2026-06-16

### Added

- Added a documented release process based on Semantic Versioning and annotated git tags
- Added a Markdown changelog with an `Unreleased` section for collecting upcoming changes
- Overhaul of inner workings of the package to support non-missense mutations (PR #265 #270)

### Changed

- Centralized package versioning so `setup.py` reads the version from `cancermuts.__version__`.

## [0.1.0] - 2018-07-02

### Added

- First preliminary release of cancermuts.
- Logging system and associated partial refactoring.
