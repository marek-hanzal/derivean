# DeRivean Architecture (Reboot — Formula by Formula)

DeRivean is a desktop voxel physics sandbox built strictly from authoritative physical laws, one influence at a time.

## Module Ownership

| Module | Ownership |
| --- | --- |
| [`@simulation`](../@simulation) | Pure deterministic planetary and material physics (Spherical Centroidal Voronoi Tessellation / SCVT dual icosahedral mesh, material state, conservation laws, headless diagnostics CLI, unit tests). Zero GPU or window dependencies. |
| [`@engine`](../@engine) | Authoritative playable world bridge: `SurfaceAnchor` (double-precision ECEF to local ENU), `0.125 m` (`1/8 m`) voxel columns with `1/16` (`7.8125 mm`) vertical surface layers, local finite-volume surface dynamics, face-culled voxel meshing, orbital globe meshing, raycasting, and camera state. |
| [`@render`](../@render) | Pure C++20 `SDL_GPU` + build-time compiled `Slang` hardware renderer with reversed-Z depth and embedded `#embed` shader resources. |
| [`@app`](../@app) | Thin `SDL3` + `RmlUi` desktop shell with embedded fonts/documents and first-class live diagnostics (time controls, global conservation panel, crosshair/cursor physical inspector, render mode switching, and headless `--smoke` verification). |

## Day-0 Architectural Invariants

1. **Whole planet from Day 0 (SCVT):** Global planetary state lives on a Spherical Centroidal Voronoi Tessellation (dual subdivided icosahedron relaxed with Lloyd iterations, 10,242 cells at level 5: 10,230 hexagons + 12 pentagons) with exact Voronoi-Delaunay edge orthogonality, zero cube-corner singularities, exact Girard spherical areas, and 3D planet-centered ECEF tangent momentum vectors. Local ENU voxels sample global planetary fields seamlessly via exact Delaunay barycentric interpolation.
2. **Material-first physics — zero shader cheats:** All waves, heights, layers, and temperatures exist in authoritative simulation state. Rendering visualizes authoritative per-cell and per-voxel matter state (e.g. Planck blackbody radiance from real `temperatureKelvin`) without inventing displacement or wetness in shaders.
3. **Voxel precision (`1/8 m` + `1/16` vertical layers):** Local surface matter is represented in `0.125 m` cubic voxels plus `0..15` vertical sixteenths (`0.0078125 m` = `7.8125 mm`) emitted as real raised geometry with exposed side lips.
4. **Pure functions, one struct per header, zero abbreviations:** Data is modeled as plain `struct`s (one per header under `src/<domain>/type/`) transformed by pure free functions (`src/<domain>/fn/`). Classes (`src/<domain>/service/`) are used exclusively for RAII lifecycle and third-party handle ownership. All identifiers use full English words without abbreviations.
5. **Two-pass delivery per slice:** Every physical slice is implemented cleanly first (Pass 1), verified for conservation and visual accuracy, then profiled and optimized (Pass 2) before moving to the next physical influence.
6. **Single self-contained native binary:** All third-party libraries are statically linked and all shaders, fonts, and UI documents are compiled/embedded into binary memory at build time.
