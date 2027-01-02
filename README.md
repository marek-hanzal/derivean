# DeRivean

**DeRivean** is a native C++23 desktop voxel & planetary physics sandbox. Every planet evolves from a molten protoplanet across 4.568 Gyr of Deep Time on a spherical Voronoi grid, then renders seamlessly from orbit down to first-person surface exploration via a hybrid GPU Visibility Buffer (`Sparse 3D SDF` + procedural `GPU Meshlets` + `3D Surfels`).

All shipping targets compile into **single self-contained native binaries** (macOS arm64 Metal 3.0 & Windows x64 DXIL) with statically linked dependencies, build-time compiled Slang shaders, and `zstd`-compressed C23 `#embed` assets — zero external runtime libraries or loose asset files.

## What DeRivean Can Do

### Available Today
- **4.568 Gyr Planetary Deep-Time Simulation:** Deterministic CPU evolution of plate tectonics, mantle convection, isostasy, volcanism, atmosphere, oceans, and continental erosion with bitwise replay parity.
- **Portable Planet Archives & Sub-2 ms Delta Autosave:** `mmap` zero-copy `zstd` `.drvplanet` archives with configurable Deep-Time checkpoints (default `250 Myr`), `< 20 ms` warm loads, `< 2 ms` dirty-chunk delta autosaves, separate player-session layer, and a built-in headless `--generate-planet` CLI inside the main binary.
- **Live-World Multi-Scale Meso Streaming & `SurfaceAnchorSlot`:** Pure-function `RegionalField → MesoField → SiteField` projection feeding a live 11-operator GPU Meso evolution pool (`~18–31 ms` bake) with Ulrich CDLOD geomorphing, velocity-predictive streaming, scale-invariant `SurfaceAnchorSlot` 3D features, and triple-buffered fence-free async DMA Jolt collision parity.
- **28-Row Data-Driven Matter & Photoreference SVT PBR:** 28 physical/optical material rows (`metallic`, 3D geochemical veins & seams, Deliot–Heitz stochastic tiling) baked into a **Sparse Virtual Terrain Texturing (SVT)** paged megatexture cache with 1-pass runtime GPU BC7 compression — 1 texture fetch per pixel instead of 24.
- **Modern AAA/SIGGRAPH Hybrid Visibility Buffer Renderer:** `Sparse 3D SDF` + 8-byte quantized procedural `GPU Meshlets` (with Nanite-style Compute Software Rasterizer for sub-pixel triangles) + `3D Surfels`, **100 % GPU-Driven IndirectDraw + Hi-Z Culling**, **Clipmap Virtual Shadow Maps (VSM, -90.6 % shadow pass)**, **SIMD Wave 32×32 Tile Classification**, **Motion/Fog 2×2 VRS**, **EGSR 2023 Visibility Bitmask AO**, **Sannikov Radiance Cascades GI**, **Yusov Epipolar God Rays**, **Horizon Panoramic Cache (50–250 km)**, **TSR + 60–100 % DRS Governor**, **Dual-Kawase Bloom + `32³` AgX LUT + 256-bin GPU Histogram Auto-Exposure + Anti-Banding Dither**, and **Native HDR10 / Apple EDR** output.
- **Living Sky, Time & Astrophysics:** 30× accelerated Day-Night cycle decoupled from 1:1 player physics, live diurnal & seasonal surface temperature driven by `23.439°` axial obliquity, baked Milky Way + dust transmittance, lunar Earthshine, solar/lunar eclipses, and a **pure-analytical 3D K-corona** (zero megabyte volume textures).
- **Dedicated Standalone Tools & Automated Gates:** `@catalog` (`~8.8 MB`), `@sandbox` (`~14 MB`), in-game **`[I]` Click-to-Inspect World Inspector**, built-in zero-overhead **Frame Profiler (`F3`)**, headless 5s **`mise run bench`** regression gate, and 10-stop **`mise run tour-verify`** contact-sheet verifier.

### Planned
- `[Planned]` **Unified Multi-Scale GPU Fluid Pipeline:** 2D Shallow-Water clipmap + local 3D PBF/MLS-MPM particles + Narrow-Range surface reconstruction unifying rivers, waterfalls, rain rivulets, tsunami, flash floods, and viscous lava (`#789`).
- `[Planned]` **Atmospheric, Weather & Ocean VFX Suite:** Multi-layer volumetric clouds, 3D wind-driven precipitation with 1-step 3D SDF overhang occlusion, shoreline wavelets & refractive caustics, 3D DBM lightning & `343 m/s` thunder, aurora, glacier calving, and underwater ecosystems (`#623`, `#713`).
- `[Planned]` **Interactive 3D Matter Manipulation & Sandbox Layer:** Digging (void), material layering/stacking, timed dynamite with real avalanches/rockfalls, flora, fauna, and player sandbox UI/UX (`#642`).

## Why This Exists (A Slightly Unreasonable Flex)

*What started as a perfectly reasonable idea for a voxel sandbox quietly escalated into a ~18 MB native C++23 planetary simulator, 11-operator GPU geomorphology engine, and UE5/SIGGRAPH-tier Visibility Buffer renderer — built from scratch with zero third-party game engines, zero Boost, zero loose asset files, and zero excuses.*

- **~18 MB for an entire 4.568-billion-year planet:** The full desktop game — C++23 engine, Jolt physics, RmlUi, compiled Metal 3.0 / DXIL Slang shaders, pure-analytical 3D solar corona (replacing 6.29 MB of legacy volume data with 13 KB of math), headless `--generate-planet` CLI, and `zstd -19` C23 `#embed` assets — ships as **one self-contained native executable** (`@catalog` is **8.8 MB**, `@sandbox` is **14 MB**). No 120 GB installs, no shader compilation stutter (persistent binary PSO cache + background pre-warming), no runtime DLL soup.
- **Hardcore Deep-Time physics, not Perlin-noise wallpaper:** Instead of slapping three octaves of FBM onto a sphere and calling it a continent, DeRivean genuinely evolves planetary interiors, mantle dynamics, isostasy, atmospheres, and oceans on a spherical SCVT Voronoi grid with compensated conservation arithmetic (mass, energy, linear & angular momentum) — and enforces **bitwise-identical replay** across pauses, UI, MCP reads, and worker counts.
- **UE5/SIGGRAPH-tier GPU pipeline without the UE5 bloat:**
  ```text
  [Sparse 3D SDF Bricks]           ─┐
  [8B Quantized GPU Meshlets]      ─┼─► 100% GPU-Driven Hi-Z + SW Rasterizer ─► Unified Reverse-Z VisBuffer
  [3D Micro-Surfels]               ─┘     └─► 32×32 Wave Tile Binning + 2×2 VRS + SVT (BC7) + VSM (-90.6%)
                                              └─► Bitmask AO + Radiance Cascades GI + Epipolar God Rays
                                                  └─► TSR/DRS + Dual-Kawase + 32³ AgX LUT + Native HDR10/EDR
  ```
  Paired with **Render-Graph Transient VRAM Aliasing**, **Octahedral 16-bit normals + `fp16` Slang wave math + `R11G11B10F`/`RGB9E5` HDR buffers**, **Async Compute Overlap**, **50–250 km Horizon Panoramic Cache (`0.10 ms`)**, and **VRR / ProMotion 120 Hz frame pacing**.
- **Bare-metal C++23 & CPU/Memory engineering:** Loop-fused 64B-aligned SoA kernels vectorized with **Google Highway SIMD** + bit-exact SIMD fast math (`fastExp`/`fastLog`/`fastSinCos`/`fastPow`), **Morton Z-order `std::mdspan` layouts**, **Hot/Cold `SplitHotColdSlotMap`** generational handle pools, **`consteval` 64-bit `StringIdentifier`** & lookup tables, **zero-allocation per-frame Linear Bump Arenas**, **branchless hot classifiers**, **128B Apple Silicon false-sharing elimination + lock-free SPSC/MPSC rings + P/E-core QoS routing**, **Zero-Copy UMA / ReBAR GPU upload rings**, and **`mmap` zero-copy `.drvplanet` streaming** with `< 2 ms` delta autosaves.
- **Real astrophysics overhead, not a static skybox:** Live 30× Day-Night cycle, axial-obliquity seasons & diurnal heating, Milky Way with galactic dust transmittance, lunar **Earthshine**, planetary solar/lunar eclipses, and a **pure-analytical 3D physical K-corona**.
- **Merciless Clay-Mode sculpting & automated quality gates:** Every massif, stratovolcano, coastal headland, and karst tower is audited in bare neutral grey clay (**`F4` / `C`**) over an adaptive scale grid (**`G`**), click-to-inspect overlay (**`I`**), zero-overhead frame profiler (**`F3`**), local **MCP bridge**, 5s headless **`mise run bench`**, and 10-stop **`mise run tour-verify`** contact-sheet checks.
- **100 % data-driven & zero-clone hygiene:** Zero hardcoded per-material solver branches (`no if (isLava)`), zero named biome structs in physics, zero abbreviations in code, zero `clang-tidy` warnings, zero `jscpd` clones, and strict separation of production binaries from `ASan/UBSan`, `TSan`, headless GPU, and MCP test suites.

## Architecture

Modules follow a strict linear dependency stack with zero cycles:

```text
@core ← @world ← @simulation ← @engine ← @terrain ← @render ← {@app, @catalog, @sandbox}
```

| Module | Ownership |
| --- | --- |
| `@core` | `WorkQueue`, spherical math, thread QoS, compensated arithmetic |
| `@world` | SCVT `VoronoiSphereGrid`, conserved matter records, planetary surface references |
| `@simulation` | Deterministic CPU Deep-Time planetary evolution (tectonics, mantle, atmosphere, hydrosphere, erosion) |
| `@engine` | Runtime orchestration, Jolt physics collisions, `RegionalField → MesoField → SiteField` projection, portable `zstd` `.drvplanet` persistence |
| `@terrain` | 11-operator GPU `MesoSurfaceEvolutionPipeline`, `VolumeStack` / `Sparse 3D SDF` shaping, procedural sharp meshlets, physical surface masks |
| `@render` | `SDL_GPU` + Slang hybrid Visibility Buffer, deferred shading, Hi-Z culling, `3D Surfels`, procedural PBR cache, 1-bounce SDF GI, TAA/AgX |
| `@app` | Main shipping game (`DeRivean`), UI (`RmlUi`), local MCP bridge, and headless `--generate-planet` CLI |
| `@catalog` | Standalone lookdev & sculpting viewer (`derivean-catalog`, 10×10 km Meso & local specimens, Clay Mode, scale grid) |
| `@sandbox` | Standalone deterministic 3D showcase islands (`derivean-sandbox`) |

## Quick Start

Requires [`mise`](https://mise.jdx.dev/) and [`xmake`](https://xmake.io/) (Slang, LLVM/clang-format/clang-tidy, and other toolchains are managed automatically via `mise.toml`).

```bash
# Build & launch the main game (with local MCP enabled)
mise run play

# Build & launch the standalone Archetype & Material Lookdev Catalog
mise run catalog

# Build & launch the standalone 3D Sandbox showcase
mise run sandbox

# Generate a portable zstd .drvplanet archive headless (with Deep-Time checkpoints)
mise run generate-planet -- --help
```

## Verification & Quality Checks

```bash
mise run test-core         # Fast CPU physics law checks
mise run test-integration  # Small CPU coupling checks
mise run test-engine       # Headless engine, persistence, camera, and Jolt checks
mise run test-gpu          # Headless GPU & renderer verification
mise run bench             # Deterministic 5s headless Seed 42 performance regression gate
mise run tour-verify       # 10-stop Planet Tour contact-sheet & zero-NaN/Jolt verifier
mise run lint              # clang-format, jscpd (zero clones), clang-tidy (zero warnings)
mise run release           # Single-binary static-link verification across @app, @catalog, @sandbox
```

## Documentation

- [Architecture & Contracts](docs/architecture.md)
- [Thermodynamics](docs/thermodynamics.md)
- [Scientific & Library Credits](docs/credits.md)
- [Issues & Roadmap](https://github.com/marek-hanzal/derivean/issues)

## License

Copyright (c) Marek Hanzal.

DeRivean is **Source Available** under the [PolyForm Noncommercial License 1.0.0](LICENSE) (`PolyForm-Noncommercial-1.0.0`): free to read, build, modify, and share for noncommercial purposes; commercial use requires a separate license from the copyright holder. Third-party libraries and scientific references retain their respective licenses and attributions in [docs/credits.md](docs/credits.md).
