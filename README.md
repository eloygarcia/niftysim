# NiftySim - Nonlinear Finite Element Solver

> **Integration Status**: This is a modernized version of [NiftySim v.2.5.0](https://sourceforge.net/projects/niftysim/) maintained in this workspace for biomechanical breast compression simulation. This component is published as a **separate GitHub repository**.

## Scope in This Workspace

NiftySim is used as the core finite element solver for breast biomechanical simulation in the compression optimization workflow. It provides GPU-accelerated nonlinear FEM computation for realistic tissue deformation modeling.

## Current Validated Environment (2026-11-04)

This version has been **modernized** to support contemporary computing environments:

| Component | Version | Notes |
|-----------|---------|-------|
| **Operating System** | Ubuntu 24.04 LTS | 20.04 → 24.04 |
| **C++ Compiler** | GCC/G++ 13.3.0+ | GCC 11+ required |
| **CMake** | 3.28.3+ | 3.12.0 → 3.28+ |
| **CUDA Toolkit** | 12.6.1 (tested up to 13.x) | 11.7.1 → 12.6+ |
| **VTK** | 9.1 | 8.2.0 → 9.1+ |

### Original Requirements (Legacy)

The original NiftySim v.2.5.0 required:
- CUDA 11.7
- CMake 3.12.0
- VTK 8.2.0
- Ubuntu 20.04

## Independent Repository

This modified version is maintained as a **separate GitHub repository** that is integrated into the main compression-optimization framework. For standalone use, development, or contributions to the NiftySim solver, refer to the independent repository.

## Modernization Changes

This version includes **30 documented patches** for C++, VTK, and CUDA compatibility. See [PORTING_GCC11.md](./PORTING_GCC11.md) for complete migration history.

### Key Improvements

**C++ Compatibility (Patches 001-002)**
- Fixed stream manipulation for GCC11+ strict type safety
- Replaced unsafe `sprintf` with `snprintf`

**VTK 9.x Support (Patches 003-012)**
- Complete CMake refactoring for VTK 9.x component discovery
- Fixed API changes (`GetTupleValue()` → `GetTypedTuple()`)
- Dynamic VTK include directory detection
- VTK auto-initialization for rendering pipeline

**CUDA 12.x/13.x Support (Patches 013-030)**
- Modern CUDA language integration
- Explicit GPU architecture targeting
- Texture API modernization (compatibility layer + texture objects)
- Removed legacy CUDA <5.0 compatibility code

**Build System**
- CMake 3.28+ compatibility
- Explicit include directory management
- Component-based library linking

## About NiftySim

Nifty Sim is a **high-performance nonlinear explicit finite element solver**, developed for use in surgical simulation and medical imaging applications. A key feature is the option of **GPU-based execution**, which allows the solver to significantly out-perform equivalent commercial packages. The package was developed at University College London, and is based on work presented in Taylor et al.[1-3].

## Building and Running

### Prerequisites

```bash
sudo apt-get install build-essential cmake git
sudo apt-get install libvtk9-dev  # VTK 9.x development libraries
sudo apt-get install cuda-toolkit-12-6  # or later CUDA version
```

### Build from Source

```bash
mkdir build
cd build
cmake -DUSE_CUDA=ON -DUSE_VIZ=ON ..
make -j$(nproc)
make install
```

### Docker (Recommended for Reproducibility)

**Note**: The current [Dockerfile](./Dockerfile) still references Ubuntu 20.04/CUDA 11.7 and should be updated to match the validated environment above.

For reproducible builds with the validated environment, consider:

```dockerfile
FROM nvidia/cuda:12.6.1-runtime-ubuntu24.04
# ... build instructions for validated environment
```

### Running Simulations

```bash
./niftysim -x model.xml -v -t -sport -export-mesh output.vtk
```

For comprehensive usage documentation, refer to the user guide in the `docs/` folder.

## Licensing

NiftySim is released under the **BSD 2-Clause License**. See `LICENSE.txt` for details.

**Citation Requirements**: We appreciate citations of the relevant papers if you use NiftySim in your work (see References section below).

## References

[1] Taylor, ZA, Cheng, M, Ourselin, S (2008): High-speed nonlinear finite element
analysis for surgical simulation using graphics processing units. IEEE Transactions
on Medical Imaging, 27(5), 650-663.

[2] Taylor, ZA, Comas, O, Cheng, M, Passenger, J, Hawkes, DJ, Atkinson, D,
Ourselin, S (2009): On modelling of anisotropic viscoelasticity for soft tissue
simulation: numerical solution and GPU execution. Medical Image Analysis, 13(2),
234-244.

[3] Taylor, ZA, Crozier, S, Ourselin, S (2010): Real-time surgical simulation using
reduced order finite element analysis. 13th International Conference on Medical Image
Computing and Computer Assisted Intervention (MICCAI2010), Beijing, Part II, 388-395.

[4] Johnsen, SF, Taylor, ZA, Clarkson, MJ, Hipwell, J, Modat, M, Eiben, B, Han, L,
Hu, Y Mertzanidou, T, Hawkes, DJ, Ourselin, S (2014): NiftySim: A GPU-based nonlinear
finite element package for simulation of soft-tissue biomechanics. International
Journal of Computer Assisted Radiology and Surgery. DOI: 10.1007/s11548-014-1118-5

[5] Johnsen, SF, Taylor, ZA, Han, L, Hu, Y, Clarkson, MJ, Hawkes, DJ, Ourselin, S
(2015): Detection and modelling of contacts in explicit finite-element simulation
of soft tissue biomechanics. Journal of Computer Assisted Radiology and Surgery.
DOI: 10.1007/s11548-014-1142-5

---

## Original Software Notice

This repository preserves and modernizes the work originally published as **NiftySim v.2.5.0** (outdated from 2017). The primary reason to maintain this version is to compare and validate the newest results against previous approaches.

---

## Maintenance and Development

For detailed technical migration history and patch documentation, see [PORTING_GCC11.md](./PORTING_GCC11.md).

For integration updates and local modifications, see [CHANGELOG.md](./CHANGELOG.md).

---

**Last Updated**: 2026-12-02
**Validated Environment**: Ubuntu 24.04, GCC 13.3.0, CMake 3.28.3, CUDA 12.6.1, VTK 9.1
