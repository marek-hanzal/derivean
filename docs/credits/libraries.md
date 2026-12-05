# Credits: engine, libraries and tools

Part of [Credits](../credits.md). A citation credits the people whose work we build on; a licence is what allows us to ship their code. This file records both for the code and tools DeRivean uses. Licences were read from each project's LICENSE file on 26 Nov 2026; versions are the ones pinned in the repository.

| Project | Authors / maintainers | Licence | Version used | Pinned in | What it does here |
| --- | --- | --- | --- | --- | --- |
| [Jolt Physics](https://github.com/jrouwe/JoltPhysics) | Jorrit Rouwe and contributors | MIT | 5.7.0 | `@engine/xmake.lua:1` | Rigid-body collision and physics of the engine |
| [SDL3 / SDL_GPU](https://libsdl.org) | Sam Lantinga and SDL contributors | Zlib | 3.4.20 | `@render/xmake.lua:4`, `@audio/xmake.lua:4` | Native windowing, HiDPI input, real-time audio output (`SDL_AudioStream`), and cross-platform Metal / Direct3D 12 GPU backend (statically linked) |
| [Slang](https://shader-slang.org) | Khronos Group / NVIDIA and Slang contributors | Apache-2.0 with LLVM exception | 2026.23 | `@app/mise.toml:3` | Build-time shader compiler compiling `.slang` modules into embedded Metal MSL and DXIL bytecode |
| [RmlUi](https://mikke89.github.io/RmlUiDoc/) | Mikkel Hjortshoej and contributors | MIT | 6.3 | `@app/xmake.lua:22` | Native HTML/CSS-style HUD and pause/clock menus rendered directly on `SDL_GPU` (statically linked) |
| [FreeType](https://freetype.org) | The FreeType Project | FTL / GPLv2 | 2.14.1 | via `rmlui` | TrueType glyph rasterization for embedded HUD fonts (statically linked) |
| [GLM](https://github.com/g-truc/glm) | Christophe Riccio (G-Truc) | MIT | 1.0.3 | `@render/xmake.lua:5` | Header-only C++20 linear algebra for camera, shadows, and GPU uniform packing |
| [stb](https://github.com/nothings/stb) | Sean Barrett and contributors | MIT / Public Domain | 2026.03.18 | `@render/xmake.lua:6` | In-memory JPEG/PNG decoding (`stb_image`) and verification PNG capture (`stb_image_write`) |
| [libwebp](https://chromium.googlesource.com/webm/libwebp) | Google WebM Project | BSD-3-Clause | 1.3.0 | `@render/xmake.lua:7` | In-memory decoding of the embedded 8K Gaia DR2 Milky Way panorama (statically linked) |
| [libopus](https://opus-codec.org/) | Xiph.Org Foundation and contributors (Jean-Marc Valin, Timothy B. Terriberry, Koen Vos et al.) | BSD-3-Clause | 1.5.2 | `@audio/xmake.lua:6` | Royalty-free 48 kHz Opus audio codec decoding (statically linked) |
| [libopusfile](https://opus-codec.org/) | Xiph.Org Foundation and contributors | BSD-3-Clause | 0.12+20260328 | `@audio/xmake.lua:7` | In-memory Ogg Opus stream decoding (`op_open_memory`) of embedded CC0 natural sounds (statically linked, HTTP disabled) |
| [libogg](https://xiph.org/ogg/) | Xiph.Org Foundation and contributors | BSD-3-Clause | 1.3.6 | `@audio/xmake.lua:5` | Ogg container framing for `libopusfile` (statically linked) |
| [Inter](https://rsms.me/inter/) | Rasmus Andersson | SIL OFL 1.1 | variable | `@app/assets/fonts/Inter.ttf` | Embedded sans-serif UI typeface |
| [JetBrains Mono](https://www.jetbrains.com/lp/mono/) | JetBrains | SIL OFL 1.1 | Medium | `@app/assets/fonts/JetBrainsMono-Medium.ttf` | Embedded monospace telemetry and clock typeface |
| [Clipper2](https://github.com/AngusJohnson/Clipper2) | Angus Johnson | BSL-1.0 | 1.5.4 | `@simulation/xmake.lua:12` | Integer polygon union with holes (PolyTree64) of crust footprints in the planet's boundary band, `@simulation/src/geometry/fn/Union.cpp:126` |
| [CORE-MATH](https://core-math.gitlabpages.inria.fr/) | Paul Zimmermann, Alexei Sibidanov, Tom Hubrecht, Stéphane Glondu and contributors (Inria, CERN); A. Sibidanov, P. Zimmermann, S. Glondu, "The CORE-MATH Project", 2022 IEEE 29th Symposium on Computer Arithmetic (ARITH 2022, Lyon), 26–34, doi:10.1109/ARITH54963.2022.00014 | MIT | commit `b464d7d` (27 Nov 2026) | `@simulation/xmake.lua:27` | Correctly rounded `float` and `double` transcendental functions (`cr_*`), the same bits on macOS and Windows, behind `@simulation/src/core/fn/Exact.hpp`; checked by `testExact` |
| [JSON for Modern C++ (`nlohmann/json`)](https://github.com/nlohmann/json) | Niels Lohmann and contributors | MIT | 3.12.0 | `@simulation/xmake.lua:10` | Header-only JSON serialization for standalone `terra` CLI diagnostics (`terra probe --json`, `terra trace --json`); not linked into the game binary |
| [xmake](https://xmake.io) | ruki and xmake contributors (xmake-io) | Apache-2.0 | 3.1.2 | `@app/mise.toml`, `@simulation/mise.toml` | Native build of `@simulation`, `@engine`, `@render`, `@audio`, and `@app` |
| [mise](https://mise.jdx.dev) | Jeff Dickey (jdx) | MIT | (developer's install) | `mise.toml` | Tool versions and module tasks |
| [LLVM](https://llvm.org) (clang-cl, llvm-lib) | LLVM Developer Group and contributors | Apache-2.0 with LLVM exception | 23.1.5 | `@simulation/mise.toml` | C++ compiler on Windows ([Windows](../windows.md)); on macOS Xcode's clang |
| [Visual Studio 2022 Build Tools](https://visualstudio.microsoft.com/downloads/) (MSVC STL, Universal CRT, Windows SDK, `link.exe`) | Microsoft | Microsoft Software License Terms; the STL is Apache-2.0 with LLVM exception | 17.14, MSVC 14.44, SDK 10.0.22621 (developer's install) | — | Standard library, C runtime, platform headers and linker of the Windows build |

## Studied, not linked

| Project | Authors | Licence | What we took |
| --- | --- | --- | --- |
| [S2 Geometry](https://github.com/google/s2geometry) | Google (Eric Veach et al.) | Apache-2.0 | Face numbering, orientation and quadtree conventions, reimplemented in `@simulation/src/geometry`; no code copied, the library is not linked (`docs/handoff/geometry.md:55`) |
| [PROJ](https://proj.org) | PROJ contributors (OSGeo; originally Gerald Evenden, Frank Warmerdam) | MIT-style | The QSC projection was compared and not taken (`docs/handoff/geometry.md:97`) |
| [node-gyp](https://github.com/nodejs/node-gyp) | Node.js contributors | MIT | Its `win_delay_load_hook.cc` binds a delay-loaded `node.exe` to the host executable; `@napi/src/windows/HostImports.cpp` does the same in its own code |

No code from these projects is in the repository, so none of their licences binds the build; they are listed as credit.

## Platform documentation

| Document | Publisher | What it informs |
| --- | --- | --- |
| [Arm Neon Intrinsics Reference](https://arm-software.github.io/acle/neon_intrinsics/advsimd.html), part of the [Arm C Language Extensions](https://github.com/ARM-software/acle) | Arm Limited, 2014–2026, read 27 Nov 2026 | `vld1q`, `vextq`, `vfmaq` (FMLA) and `vst1q` in `f64` and `f32` in the arm64 kernels of the shared stiffness product, double and float32, `@simulation/src/atmosphere/fn/StencilNeon.hpp:21`, `:53` |
| [Clang Compiler User's Manual](https://clang.llvm.org/docs/UsersManual.html), `-ffp-contract` | LLVM Project, web edition read 27 Nov 2026 (Xcode's clang 21 here) | When clang fuses a multiply and an add: `on`, the default for C and C++, fuses them within one statement; the floating-point rule of [Windows](../windows.md#determinism), and why the arm64 kernel's fused sums equal the scalar ones (`@simulation/src/atmosphere/fn/StencilMatrix.hpp:134`, and why the seam and tail sums stay scalar (`:28`)) |
| [/arch (x64)](https://learn.microsoft.com/en-us/cpp/build/reference/arch-x64) | Microsoft | `/arch:AVX2` enables AVX2 and FMA3 code generation (`@simulation/xmake.lua`) |
| [Linker support for delay-loaded DLLs](https://learn.microsoft.com/en-us/cpp/build/reference/linker-support-for-delay-loaded-dlls) and [delay load hooks](https://learn.microsoft.com/en-us/cpp/build/reference/understanding-the-helper-function) | Microsoft | `/DELAYLOAD`, `__pfnDliNotifyHook2` and `dliNotePreLoadLibrary` in `@napi/src/windows/HostImports.cpp` |
| [GetLogicalProcessorInformationEx](https://learn.microsoft.com/en-us/windows/win32/api/sysinfoapi/nf-sysinfoapi-getlogicalprocessorinformationex) and [PROCESSOR_RELATIONSHIP](https://learn.microsoft.com/en-us/windows/win32/api/winnt/ns-winnt-processor_relationship) | Microsoft | Efficiency classes of cores, `@engine/src/threads/fn/Threads.cpp` |
| [WebGPU](https://www.w3.org/TR/webgpu/) and [WGSL](https://www.w3.org/TR/WGSL/), Candidate Recommendation drafts | W3C GPU for the Web Working Group (eds. Kai Ninomiya, Brandon Jones, Jim Blandy; Alan Baker, Mehmet Oguz Derin, David Neto), read 27 Nov 2026 | The map's device, textures, passes and shaders, `@game/src/map/service/ChartSurface.ts`, `@game/src/map/fn/chartShader.ts`; that `fwidth` works on 2×2 quads, needs uniform control flow unless its diagnostic is off, and `textureLoad` on unfilterable `rgba32float` ([map](../handoff/map.md)) |
| [app.getAppMetrics](https://www.electronjs.org/docs/latest/api/app#appgetappmetrics) and [ProcessMetric](https://www.electronjs.org/docs/latest/api/structures/process-metric) | Electron | The share of a core per app process since the last call, stamped on capture records, `@game/main/capture.mjs` |
| [Node-API](https://nodejs.org/api/n-api.html) | Node.js project | The addon's binary interface; on Windows its exports are imported from the host executable |

## Data & Algorithms

- **Yale Bright Star Catalogue (BSC5)** (`@render/assets/bsc5.bin`, 9,096 J2000 stars), **NASA/GSFC SVS #4851 / ESA Gaia DR2** Milky Way panorama (`@render/assets/milkyway.webp`), and **NASA LRO/CGI Moon** albedo (`@render/assets/moon.jpg`) are embedded directly into the native binary at build time.
- **AgX Tone Mapping** (Troy Sobotka / Blender 4.x, 16.5 EV inset/outset polynomial fit): `@render/shader/common/Common.slang:37`.
- **Proleptic Gregorian `civil_from_days`** (Howard Hinnant, 2013, `howardhinnant.github.io/date_algorithms.html`): `@app/src/calendar/fn/CalendarFormat.cpp:16`.
- **15-Axis Dynamic OBB-vs-AABB Separating Axis Test** (Christer Ericson, 2004, *Real-Time Collision Detection*, Morgan Kaufmann, §4.4.1 & §5.5.8, ISBN 978-1-55860-732-3): `@engine/src/game/fn/Game.cpp:75` (`sweptObbIntersectsAabb` for continuous swept rotated-voxel water-splash intersection).
