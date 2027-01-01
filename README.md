# DeRivean

**DeRivean** is a native C++23 desktop voxel & planetary physics sandbox. Every planet evolves from a molten protoplanet across 4.568 Gyr of Deep Time (plate tectonics, isostasy, volcanism, atmosphere, oceans, and erosion) on a spherical Voronoi grid, then renders seamlessly from orbit down to first-person surface exploration via a hybrid GPU Visibility Buffer (`Sparse 3D SDF` + procedural `GPU Meshlets` + `3D Surfels`).

All shipping targets compile into **single self-contained native binaries** (macOS arm64 Metal 3.0 & Windows x64 DXIL) with statically linked dependencies, build-time compiled Slang shaders, and `zstd`-compressed C23 `#embed` assets — zero external runtime libraries or loose asset files.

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
