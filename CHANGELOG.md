# Changelog - NiftySim Integration

All notable changes and local adaptations related to the `NiftySim` finite element solver are documented in this file.

## Attribution and Acknowledgement

This project is based on the original NiftySim software developed at **University College London (UCL)**, Centre for Medical Image Computing (CMIC).

### Original Authors and Contributors

- **Zeike Taylor** (original author, z.a.taylor@sheffield.ac.uk)
- **Stian Johnsen** (stian.johnsen.09@ucl.ac.uk)
- University College London team

### Original Publication

Taylor, ZA, Cheng, M, Ourselin, S (2008): High-speed nonlinear finite element analysis for surgical simulation using graphics processing units. IEEE Transactions on Medical Imaging, 27(5), 650-663.

Additional references in README.md cover the full publication record and GPU acceleration techniques.

**Original Source**: [NiftySim on SourceForge](https://sourceforge.net/projects/niftysim/)

### License

This software is released under the **BSD 2-Clause License** (see LICENSE.txt). This restriction applies to both the original work and all derivatives.

---

## [1.1.0] - 2026-12-02 - Modernization: CUDA 13, VTK 9.x, GCC 13+

### Summary

Major modernization of NiftySim codebase to support contemporary compiler and GPU computing stack. This version builds on v.2.5.0 from 2017 with comprehensive updates for modern software ecosystems.

### Added

**C++ Compatibility (GCC 11+)**
- Fixed stream manipulation for GCC11+ strict type safety (Patch 001)
- Replaced unsafe `sprintf` with `snprintf` for buffer safety (Patch 002)
- 30 documented patches consolidating GCC 11→17 compatibility
- See PORTING_GCC11.md for complete migration history

**VTK 9.x Support**
- Complete CMake refactoring for VTK 9.x component-based discovery (Patch 006, 007)
- Removed legacy VTK 6.0 compatibility code (Patch 008)
- Fixed VTK API changes: `GetTupleValue()` → `GetTypedTuple()` (Patch 009)
- Dynamic VTK include directory detection (Patches 010-012)
- VTK auto-initialization for rendering pipeline (Patch 006, 007)

**CUDA 12.x/13.x Support**
- Modern CUDA language integration via `enable_language(CUDA)` (Patch 022)
- Explicit GPU architecture targeting: `CMAKE_CUDA_ARCHITECTURES` (Patch 022)
- Texture API modernization:
  - Compatibility layer for legacy texture references (Patch 025)
  - Dual-path texture object support (Patch 026)
  - Device texture handle abstraction (Patch 026)
  - Kernel-level texture fetch wrapper (Patch 027)
  - Host-side binding modernization (Patch 028)
- Removed CUDA <5.0 compatibility code (Patches 014-021)

**Build System**
- CMake 3.28+ compatibility with modern target properties
- Explicit include directory management via `target_include_directories()`
- Component-based library linking for VTK

### Changed

**Validated Environment**
- **OS**: Ubuntu 20.04 → Ubuntu 24.04
- **C++ Compiler**: GCC/G++ baseline now 13.3.0+
- **CMake**: 3.12.0 → 3.28.3+
- **CUDA Toolkit**: 11.7.1 → 12.6.1 (tested up to 13.x)
- **VTK**: 8.2.0 → 9.1

**Code Quality**
- Hardened stream and string operations (5 patches)
- Removed 20+ legacy compatibility guards
- Modernized GPU memory and kernel binding patterns

**CMake Structure**
- Reorganized test compilation order (Patch 003)
- Refined CUDA detection and configuration (Patches 004, 005, 022)
- VTK dependency discovery now explicit and version-aware

### Fixed

- Buffer overflow risk in string formatting (Patch 002)
- VTK component link failures in visualization module (Patches 006-008)
- Texture binding compatibility in modern CUDA (Patches 025-028)
- Target include path propagation in test builds (Patches 010-012)

### Deprecated

- Direct `texture<T,1,...>` declarations (use `tledTexFetch<T>()` wrapper)
- Legacy `tex1Dfetch()` kernel calls (use `tledTexFetch<T>()`)
- Direct `cudaBindTexture()` calls (use `tledBindTextureSymbol()`)

### Technical Details

**Texture Modernization Strategy**
- Added `tledTextureCompatibility.h` compatibility layer
- Supports both legacy texture references and modern texture objects
- Controlled via `TLED_USE_TEXTURE_OBJECTS` CMake option
- Automatic backend selection based on CUDA architecture

**Validation Environment**
- Tested on: Ubuntu 24.04, GCC 13.3.0, CMake 3.28.3, CUDA 12.6.1
- VTK 9.1 with OpenGL2 rendering backend
- GPU: Ampere architecture (RTX 30-series) and newer

### Maintenance Notes

- Dockerfile still references Ubuntu 20.04/CUDA 11.7 and should be updated separately
- For latest build guidance, refer to PORTING_GCC11.md which documents all 30 patches
- All changes preserve BSD 2-Clause licensing and academic attribution

---

## [1.0.0] - 2026-10-07

### Summary
This release formalizes the local adaptation of the upstream `niftysim` package for use within the current computational research environment. The original software was preserved as a third-party component, and the project was organized for traceability, documentation, and future change management.

### Included changes
- Initial integration of the upstream repository into the local workspace.
- Preservation of the original package structure, data assets, and documentation.
- Added a formal changelog to track local modifications and maintain reproducibility.
- Documented authorship and publication credit to ensure proper attribution.
- Established a structured baseline for future development and experiment-specific adjustments.

### Research context
This adaptation is intended to support reproducible imaging and computational breast biomechanical simulation workflows while maintaining a clear separation between original upstream contributions and locally applied research modifications.

---

## Maintenance Notes

- Upstream changes should be reviewed independently before being merged into the local workspace.
- Any additional derivative modifications should be recorded here with a short description of intent, affected components, and validation status.
- Scientific and publication outputs derived from this repository must cite the original upstream work and acknowledge the authors listed above.
- For detailed technical migration history, see PORTING_GCC11.md

---

**Last Updated**: 2026-12-02
**Integration Status**: Third-party dependency, independent repository maintained in parallel
**Current Validated Environment**: Ubuntu 24.04, GCC 13.3.0, CMake 3.28.3, CUDA 12.6.1, VTK 9.1
