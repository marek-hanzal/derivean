# DeRivean

**DeRivean** is a native C++23 desktop voxel & planetary physics sandbox. Every planet evolves from a molten protoplanet across 4.568 Gyr of Deep Time on a spherical Voronoi grid, then renders seamlessly from orbit down to first-person surface exploration via a hybrid GPU Visibility Buffer (`Sparse 3D SDF` + procedural `GPU Meshlets` + `3D Surfels`).

All shipping targets compile into **single self-contained native binaries** (macOS arm64 Metal 3.0 & Windows x64 DXIL) with statically linked dependencies, build-time compiled Slang shaders, and `zstd`-compressed C23 `#embed` assets — zero external runtime libraries or loose asset files.

## What DeRivean Can Do

### Available Today
- **4.568 Gyr Planetary Deep-Time Simulation:** Deterministic CPU evolution of plate tectonics, mantle convection, isostasy, volcanism, atmosphere, oceans, and continental erosion with bitwise replay parity.
- **Portable Planet Archives & Checkpoints:** `zstd`-compressed `.drvplanet` archives with configurable Deep-Time checkpoints (default `250 Myr`), `< 20 ms` warm loads, separate player-session layer, and a built-in headless `--generate-planet` CLI inside the main binary.
- **Multi-Scale Spatial Projection (`RegionalField → MesoField → SiteField`):** Pure-function decomposition turning coarse planetary Voronoi cells into natural mountain ridges, valleys, foothills, and local outcrops with zero save-file overhead.
- **11-Operator GPU Meso-Scale Surface Evolution Pipeline:** One general-purpose physical GPU engine (`~18–31 ms` one-time bake, `100–275 FPS` Retina render) simulating tectonic uplift & faults, layered bedrock hardness, hydraulic erosion & alluvial deltas, thermal talus, glacial troughs, aeolian megadunes, coastal abrasion & spits, effusive lava flows & tephra, karst dissolution & sinkholes, mass-wasting landslides, and granite exfoliation.
- **Hybrid GPU Visibility Buffer Renderer:** `Sparse 3D SDF` (3D overhangs, caves, arches), sharp procedural `GPU Meshlets` + Hi-Z (zero voxel stairstepping on hexagonal basalt columns and sharp cliffs), `3D Surfels`, 1-bounce SDF GI, TAA + AgX display transform, and exact Jolt physics collision parity.
- **Dedicated Standalone Lookdev Tools:** `@catalog` (`~8.8 MB`, 23 Meso & local specimens, Clay Mode, adaptive scale grid) and `@sandbox` (`~14 MB`, deterministic 3D showcase islands) — keeping the main game binary clean.

### Planned
- `[Planned]` **Dedicated `@terrain` module & live-world Meso wiring:** Extract GPU terrain generation out of `@render` into `@terrain` (`#688`) and stream seamless halo-blended 10×10 km Meso tiles with CDLOD geomorphing and Jolt collisions directly onto the live planet (`#704`, `#703`).
- `[Planned]` **Scale-invariant `SurfaceAnchorSlot`:** Deterministic spatial sockets (from 10 cm rock fractures to 500 m valleys) placing clutter, talus, 3D overhangs/arches, waterfalls, veins, and natural negative space without blind noise guessing (`#666`).
- `[Planned]` **Extended Data-Driven Matter & Photoreference PBR:** 24–32 physical/optical material rows (`metallic`, coal seams, ore & quartz veins) paired with histogram-preserving stochastic PBR tiling (`#662`, `#658`).
- `[Planned]` **Atmospheric & Optical VFX:** Volumetric valley fog, interactive 3D clouds, god-rays, subsurface scattering, hybrid reflections, and water caustics (`#623`).
- `[Planned]` **Interactive 3D Matter Manipulation:** Digging (void), material layering/stacking, timed dynamite, and player sandbox UI/UX (`#642`).

## Why This Exists (A Slightly Unreasonable Flex)

*What started as a perfectly reasonable idea for a voxel sandbox quietly escalated into a 17.6 MB native C++23 planetary simulator, GPU geomorphology engine, and hybrid Visibility Buffer renderer — built from scratch with zero third-party game engines, zero Boost, and zero loose asset files.*

- **17.6 MB for an entire planet:** The full desktop game — C++23 simulation, Jolt physics, RmlUi, compiled Metal 3.0 / DXIL Slang shaders, headless planet generator CLI, and `zstd`-compressed `#embed` assets — ships as **one self-contained native executable** (`@catalog` weighs in at **8.8 MB**). No 40 GB installs, no Electron, no runtime DLL soup.
- **Actual 4.568-billion-year physics, not Perlin-noise wallpaper:** Instead of slapping three octaves of FBM onto a sphere and calling it a continent, DeRivean genuinely evolves planetary interiors, crust isostasy, atmospheres, and oceans from a molten protoplanet — and insists on bitwise-identical replay determinism.
- **A mini GPU terrain studio baked straight into the engine:** Eleven coupled physical GPU operators (hydraulic/thermal erosion, faults, glacial troughs, coastal drift, lava flows, karst sinkholes, landslides, megadunes) bake 10×10 km domains in ~25 ms and render at **120–275 FPS on Retina** — outputting physical masks for bedrock, talus, alluvium, water flow, and sand for free.
- **Procedural Nanite-like hybrid geometry:** Organic `Sparse 3D SDF` overhangs, razor-sharp procedural `GPU Meshlets` (hexagonal basalt columns pushing **986 FPS** with zero voxel jaggies), and `3D Surfels` all write into one Unified Visibility Buffer, share one deferred shading pass, and match Jolt collisions down to the millimeter.
- **Merciless Clay-Mode sculpting:** Every mountain massif, stratovolcano, coastal headland, and karst tower is audited in bare neutral grey clay before a single texture is allowed to hide bad geometry.
- **100 % data-driven, zero `if (isLava)` hacks:** Conserved matter state and uniform physical laws all the way down — no hardcoded per-material solver branches and no named biome structs polluting physics code.

## Architecture

Modules follow a strict linear dependency stack with zero cycles:

```text
@core ← @world ← @simulation ← @engine ← @render ← {@app, @catalog, @sandbox}
```

| Module | Ownership |
| --- | --- |
| `@core` | `WorkQueue`, spherical math, thread QoS, compensated arithmetic |
| `@world` | SCVT `VoronoiSphereGrid`, conserved matter records, planetary surface references |
| `@simulation` | Deterministic CPU Deep-Time planetary evolution (tectonics, mantle, atmosphere, hydrosphere, erosion) |
| `@engine` | Runtime orchestration, Jolt physics collisions, `RegionalField → MesoField → SiteField` projection, portable `zstd` `.drvplanet` persistence |
| `@render` | `SDL_GPU` + Slang hybrid Visibility Buffer, `Sparse 3D SDF`, `GPU Meshlets` + Hi-Z, `3D Surfels`, 11-operator GPU `MesoSurfaceEvolutionPipeline`, procedural PBR cache, TAA/AgX |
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
