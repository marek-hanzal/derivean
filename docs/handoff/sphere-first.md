# Sphere-First Architecture Handoff (`sphere-first` → `main`)

## Branch & Merge Readiness

- **Branch:** `sphere-first` (14 commits ahead of `6b41774`, net **−15,800 lines** vs legacy flat-tile/Voronoi pipeline)
- **Worktree:** `/Users/marekhanzal/.gemini/antigravity/worktrees/derivean/sphere_first`
- **Independent Pre-Merge Review:** **`APPROVE`** (all blocking findings resolved in `eb5ca4f` and re-verified)
- **Build & Test Status (macOS arm64):**
  - `@simulation`: `simulation-tests SphereFirst` — **PASS** (`L5 4.6 Ga + T42 spin-up 2.07 s`, `land 35.8%`, `budgetErr 2.1e-14`, 5×40 Myr live `stepSpherePlanet` isolation & non-drain verified)
  - `@engine`: `engine-tests` — **PASS** (historical branch-merge boot **`1.49 s`** < 5 s gate; current single authoritative level is `AuthoritativeGlobeLevel = 5`, `10,242` cells, `~223 km` spacing, `streamReady=1`, `digFloor=15006 m`, ENU floating-origin recenter verified, terrain continuity verified)
  - `@napi`: `node --test test/*.test.cjs` — **16/16 PASS** (`3.18 s`, incl. antipodal `teleportSphere`)
  - `@game`: `npm run check` (`tsc --noEmit`) + `npm test` (**7/7 PASS**, incl. 3D globe ray/screen round-trip) + `npm run build` (`vite build` `165 ms`) — **PASS**
- **Unverified Platforms:** Windows `x64` (`clang-cl`) build/tests and live Playwright GPU screenshot capture were not run in this session; verify on Windows CI after merge.

---

## Architecture & Ownership Map

### 1. `@simulation` — Pure C++ Sphere-First World (`src/sphere/`)
All state is value-semantic structs + free functions (zero Voronoi plates, zero hardcoded feature counts, closed finite mass/water budgets):

- **Geodesic Grid & Spectral Basis:**
  - `type/IcoGrid.hpp`, `fn/IcoGrid.cpp`: icosahedral dual spherical Voronoi mesh (`AuthoritativeGlobeLevel = 5`, `10,242` cells, `~223 km` spacing, exact spherical areas, `O(level)` walk `locateCell` / `locateTriangle`).
  - `fn/SpectralBasis.hpp/.cpp`: Gauss-Legendre spherical harmonic $Y_{lm}$ transforms (`T21` mantle, `T42` atmosphere) with exact spectral gradient, curl, and inverse Laplacian.
- **Continuous Planetary Evolution (`0 yr` Hadean → `4.6 Ga` → live play):**
  - `type/SphereMantle.hpp`, `fn/SphereMantle.cpp`: Rayleigh-Bénard spectral mantle convection on $S^2$ with radiogenic heat decay, tidal braking $\Omega(t)$, continental blanketing & cold slab feedback.
  - `type/SphereTectonics.hpp`, `fn/SphereShape.cpp`, `fn/SphereTectonics.cpp`, `fn/SphereRasterize.cpp`:
    - Molten Hadean (`0–280 Myr`) cools into condensed ocean basins + Archean supercontinent assembly on mantle downwellings.
    - Thermal blanketing nucleates domain-warped 3D multi-scale brittle rift fractures (`RiftCut`) splitting supercontinents into rigid `SO(3)` Euler-pole plates (`CrustBlock`) whose facing coastlines remain exact jigsaw complements across opening oceans (`RiftSeam` continuous mid-ocean ridges), plus marginal microcontinents, inland epicontinental seas, leading-edge subduction cordilleras + trenches, continent-continent collision sutures, oceanic subduction island arcs, and emergent mantle-plume hotspot trails.
    - Stored **by value** on `SpherePlanet::tectonics` so immutable engine snapshots never alias.
  - `fn/SpherePlanet.hpp/.cpp`: orchestrates deep-time integration (`evolveSpherePlanet`) and live geological continuation (`stepSpherePlanet`) with sediment recycling and closed `SphereLedger` mass accounting (`budgetError < 1e-13`).
  - `fn/SphereSurface.hpp/.cpp`: Airy isostasy (Christensen & Mooney 1995 `2835 kg/m³` whole-crust continental density; Parsons & Sclater 1977 $\sqrt{\text{age}}$ oceanic subsidence), global Priority-Flood river network + stream-power incision + delta deposition, exact finite ocean volume solver (`solveSphereSeaLevel`), and physical 10-step upwind ocean moisture / continentality / orographic mountain rain-shadow climate (`finalizeSphereClimate`).
- **Atmosphere & 3D Queries:**
  - `type/SpectralAir.hpp`, `fn/SpectralAir.cpp`: pure spectral $Y_{lm}$ baroclinic/primitive atmosphere (`T42`, westerly jets in both hemispheres, Hadean thermal regime).
  - `fn/SphereQuery.hpp/.cpp`: lock-free 3D ECEF surface/voxel queries (`sampleSphereTerrain`, `sphereSolidAt`, `sampleSphere`) using isotropic 3D `gradientNoise3` (zero 2D seam/cliff cuts).
  - `fn/GlobeMesh.cpp`: 2× midpoint-subdivided visual globe mesh (`~55 km` vertices at authoritative `L5`, aligned 1:1 with `SphereDetailGrid`) with temperature-driven alpine/polar snowline, windward/rain-shadow biomes, elevation, and continental crust thickness for submerged shelf preview.

### 2. `@engine` — Floating-Origin ENU World & Streaming
- `nature/service/Nature.hpp/.cpp`: owns `SphereWorld` and publishes thread-safe immutable value snapshots (`std::shared_ptr<const sim::SpherePlanet>`) for worker chunk/column streaming.
- `game/fn/Game.cpp`, `game/fn/Player.cpp`, `game/type/Command.hpp`:
  - Floating-origin local ENU tangent frame (`RecenterThreshold = 98,304 m`), boosted flight (`Ctrl` = `25 km/s`), and global $S^2$ teleport (`Command.teleportSphere`).

### 3. `@napi` — Native Addon Bridge
- `src/addon.cpp`, `src/command.cpp`: exposes `globeMesh` on `WorldInfo` and `teleportSphere` on `advance(controls)`.

### 4. `@game` — WebGPU Renderer, 3D Globe Map & Clean HUD
- **Interactive 3D WebGPU Globe Map** (`src/map/`):
  - `service/WorldMap.ts`, `service/GlobeSurface.ts`, `fn/globeShader.ts`, `fn/globeMath.ts`, `fn/globeLookup.ts`, `type/GlobeView.ts`, `ui/MapChrome.ts`.
  - Replaced legacy flat 2D chart renderer: orbital camera (`M` open/close, drag rotate, wheel zoom, `C` center on player, `Shift+Click` global $S^2$ teleport), glare-free hillshade, anti-aliased `500 m` / `2000 m` elevation contour lines + `1500 m` bathymetric isobaths, submerged continental shelf preview, incandescent Hadean magma glow, and antimeridian-safe 15° graticule.
- **HUD & Surface:** clean 3-pill top bar, incandescent Hadean lava surface in `src/cubes/fn/cubeSurface.ts`.

---

## Historical Branch-Merge Telemetry (`4.6 Ga`, recorded on pre-L5 `icoLevel = 6`, `40,962` cells)

*(Note: authoritative planetary evolution now runs at `AuthoritativeGlobeLevel = 5`, `10,242` cells, `~223 km` thin-sheet spacing; the table below preserves the original `sphere-first` merge snapshot.)*

| Seed | Boot (`L6`, historical) | Plateness | Land % | Octant Land Spread | Median Land (`L50`) | Elevation Range | Mass Budget Error |
|---|---:|---:|---:|---:|---:|---:|---:|
| `42` | `1.48 s` | `0.978` | `36.3%` | `9–52%` | `+787 m` | `-6,189 .. +4,738 m` | `2.1e-14` |
| `43` | `1.10 s` | `0.972` | `30–35%` | `19–46%` | `+566 m` | `-6,913 .. +3,877 m` | `1.9e-14` |
| `1024` | `1.33 s` | `0.980` | `33.8%` | `15–47%` | `+1,110 m` | `-6,420 .. +5,056 m` | `2.1e-14` |

---

## Recommended Next Steps on `main` (Non-Blocking Follow-Ups)

1. **Windows x64 CI & Cross-Platform Determinism:** Build & run `simulation-tests`, `engine-tests`, and `@napi` tests on Windows (`clang-cl`); migrate `std::sin/cos/acos/asin/atan2/exp/pow` in `@simulation/src/sphere/` to `core/fn/Exact.hpp` (CORE-MATH) if bit-identical planets across macOS and Windows are required.
2. **Couple `SpectralAir` 3D Winds Directly into Climate Precipitation:** Replace the analytic 3-cell prevailing wind helper in `finalizeSphereClimate` with direct time-averaged `SpectralAir` wind advection so monsoons, jets, and rain shadows reflect live baroclinic circulation.
3. **Live Globe Mesh Refresh:** When `stepSpherePlanet` advances geology during live deep-time play, push an updated `GlobeMeshData` to `WorldMap` and `GlobeShell`.
4. **Minor Perf Polish:** Eliminate the duplicate `locateTriangle` lookup per vertex in `GlobeMesh.cpp` (`~163k` vertices from 2×-subdivided authoritative `L5`, resolved via cached `coarseFace` topology).
5. **Local Voxel Hydrology & Biomes:** Feed the global Priority-Flood river discharge & upwind precipitation fields from `SpherePlanet` into higher-resolution local terrain valleys, river channels, beaches, and biome ground cover in `SphereQuery.cpp`.
