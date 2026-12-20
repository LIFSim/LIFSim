# Changelog

All notable changes to LIFSim are listed here.

## [4.1.0] - unreleased

### Changed
- `excitationSpec`, `absorptionSpec`: the sum over lines and wavenumbers is vectorised (one matrix per block of lines instead of one `interp1` call per line and point). Same model, inputs and outputs; results equal within rounding. Spectrum fits are about 10-50 times faster.
- `emissionSpec`: one `interp1` call per emission line instead of one per wavenumber; about 10-30 times faster.

### Fixed
- `getNextPixels`: for masks with islands (pixels not connected to the fitted region), the start values could come from an unfitted pixel outside the mask, and `fitExcImageDataset` stopped with "+Inf detected in lower bound". The start values now come from the nearest fitted pixel. Connected masks are not affected.

### Added
- `verify/compareFull.m`, `verify/verifyVectorised.m`: compare this version with a previous LIFSim folder (spectra, physics modules, fits, pixel order).

### Declaration of AI use
The code changes in this version, the comparison scripts and this changelog were drafted with the AI assistant Claude (Anthropic). The author reviewed all changes and checked the results against version 4.0.1 with `verify/compareFull.m` (177 cases, same results within rounding; fits within the `lsqnonlin` tolerance). The author is responsible for the content.

## [4.0.1] - 2026-06-02 (commit c9ee4a5)

Changes after the version accepted for the paper (4.0.0).

### Added
- `absorptionSpec`: number density `N` and absorption path length `L` as inputs (2025-01-27, 2025-02-13).
- Plots in nm (2025-06-02).

### Changed
- `absorptionSpec`: the overlap function is divided by its total FWHM (Partridge and Normand, Appl. Opt. 34, 2645) and by the speed of light, so the result is an absorbance (2025-03-04).
- README: citation of the paper (2025-02-19). `init.m` updated (2026-06-02).

### Fixed
- GitHub issues #1 and #2 (2025-02-10, 2025-02-13).

## [4.0.0] - 2025-01-06 (commit c9b0e7f)

- Version accepted for the paper (received 2024-11-07, accepted 2025-01-09, published online 2025-03-10): A. El Moussawi et al., LIFSim, a modular laser-induced fluorescence code for concentration and temperature analysis of diatomic molecules, Appl. Phys. B 131 (2025).
- Submitted version: commit 9488312 (2024-11-07, "First publish").
