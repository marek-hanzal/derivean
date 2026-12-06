# DeRivean Architecture (Reboot — Formula by Formula)

DeRivean is a desktop voxel physics sandbox built strictly from authoritative physical laws, one influence at a time, with a GPU-first compute + native CPU P-core/E-core Day-0 architecture.

## Module Ownership

| Module | Ownership |
| --- | --- |
| [`@simulation`](../@simulation) | Pure deterministic planetary and material physics (Spherical Centroidal Voronoi Tessellation / SCVT parameterized in physical kilometers, material state, conservation laws, headless diagnostics CLI, FP64 reference unit tests). Zero GPU or window dependencies. |
| [`@engine`](../@engine) | Authoritative world bridge: native OS QoS thread pools (`PerformanceCore` / `EfficiencyCore`), `SurfaceAnchor` (double-precision ECEF to local ENU), 16-byte aligned GPU storage contracts & P-core initializers for the SCVT planet and 4 two-way coupled `512 × 512` surface domains (`1,048,576` cells spanning `0.125 m` voxels with `1/16` (`7.8125 mm`) vertical layers out to `32.8 km`), globe raycasting, and camera state. |
| [`@render`](../@render) | Pure C++20 `SDL_GPU` + build-time compiled `Slang` compute and graphics engine (`GpuSimulationEngine` running lock-free SCVT global magma ocean compute + substepped two-way AMR surface compute + GPU raymarch probe + E-core conservation readback; `WorldRenderer` pulling SCVT globe vertices and GPU-frustum-culled indirect surface quads directly from VRAM with zero CPU meshing). |
| [`@app`](../@app) | Thin `SDL3` + `RmlUi` desktop shell with Retina `dp`-scaled embedded fonts/documents, live GPU/CPU conservation and crosshair diagnostics, 1:1 real-time clock, and headless Metal `--smoke` verification. |

## Day-0 Architectural Invariants

1. **Whole planet in physical kilometers — zero `Lx` level concepts:** Global planetary state lives on a Spherical Centroidal Voronoi Tessellation (SCVT) parameterized solely by `targetCellSpacingKilometers` (default `110.0 km` => `40,962` cells: `40,950` hexagons + `12` pentagons, `122,880` orthogonal edges) with exact Girard spherical areas and 3D planet-centered tangent momentum vectors.
2. **Maximum GPU Compute + Zero CPU Meshing:** Both global planetary evolution (`PlanetMagmaEdgeFlux.comp` + `PlanetMagmaCellUpdate.comp`) and playable surface continuum (`SurfaceFluidStep.comp` + race-free two-way `SurfaceFluidCouple.comp` + `SurfaceFluidShift.comp` + `SurfaceProbe.comp`) execute natively on `SDL_GPU` Compute. Surface rendering uses GPU frustum + back-face + exposed-riser culling (`SurfaceEmitVisibleQuads.comp`) driving a single `SDL_DrawGPUPrimitivesIndirect` draw call straight from VRAM.
3. **Native CPU P-core / E-core Threading:** CPU workloads are split from Day 0 across OS QoS-pinned `PerformanceCore` workers (world/surface parallel initialization, future rigid-body/Jolt and streaming) and `EfficiencyCore` workers (periodic global conservation reductions, telemetry, and background I/O).
4. **Material-first physics — zero shader cheats:** All waves, heights, `1/16` layers, and temperatures exist in authoritative simulation state. Rendering visualizes authoritative matter state (e.g. physical Planck blackbody emission from `temperatureKelvin`) with zero fake shader displacement.
5. **Pure functions, one struct per header, zero abbreviations:** Data is modeled as plain `struct`s (one per header under `src/<domain>/type/`) transformed by pure free functions (`src/<domain>/fn/`). Classes (`src/<domain>/service/`) are used exclusively for RAII lifecycle and third-party handle ownership. All identifiers use full English words without abbreviations.
6. **Two-pass delivery per slice:** Every physical slice is implemented cleanly first (Pass 1), verified for conservation and visual accuracy, then profiled and optimized (Pass 2) before moving to the next physical influence.
7. **Single self-contained native binary:** All third-party libraries are statically linked and all shaders, fonts, and UI documents are compiled/embedded into binary memory at build time.
