# DeRivean architecture

| Module | Ownership |
| --- | --- |
| [`@simulation`](../@simulation) | The natural world as a pure function of seed, age, and place, and the definition of every material |
| [`@engine`](../@engine) | Authoritative playable world: voxels streamed from the simulation, player edits, material behavior, structural failure, Jolt collision, far terrain, and frame projections |
| [`@render`](../@render) | Pure C++20 `SDL_GPU` + `Slang` hardware renderer: packed 4-word terrain & 4-cascade curved shadows, sky dome & 9,096 BSC5 stars & 8K Milky Way, 3D volumetric clouds, valley fog & rainbows, directional ocean waves, human-eye solar glare + AgX, and 3D orbital globe |
| [`@audio`](../@audio) | Pure C++20 physical & procedural audio engine (`SDL3` audio + `libopusfile`): 21 embedded CC0 48 kHz Opus natural recordings, lock-free real-time mixer, dual-playhead ambient beds, procedural wind/dust/tornado synthesis, ISO 9613-1 air absorption, speed-of-sound thunder propagation, and underwater low-pass filtering |
| [`@app`](../@app) | Pure C++20 `SDL3` + `RmlUi` desktop game shell: HiDPI window, input & polar parallel transport, Gregorian clock formatting, embedded HUD/menu overlay, and single-binary packaging |

DeRivean compiles into a single self-contained native binary (`DeRivean.app` on macOS arm64, `DeRivean.exe` on Windows x64) with zero runtime third-party dynamic libraries and zero external shader, texture, audio, font, or UI files. All third-party libraries (`SDL3`, `RmlUi`, `FreeType`, `libwebp`, `libopus`, `libopusfile`, `libogg`, `Jolt`, `core-math`, `Clipper2`) are linked statically, `slangc` compiles `.slang` stage shaders strictly at build time into Metal MSL or DXIL, and compiled shaders, audio clips, and runtime assets are embedded directly into read-only binary memory via C23 `#embed`.

A [game](../@engine/src/game/type/Game.hpp) is constructed asynchronously on a background thread while the native window immediately presents its embedded `RmlUi` loading card; after that `advance` runs directly in-process in fixed 120 Hz steps with zero IPC or serialization overhead, handing `Frame` directly by reference to [`WorldRenderer`](../@render/src/service/WorldRenderer.hpp).

## Material-first simulation principle

DeRivean models the world as stateful matter governed by physics, chemistry, and environmental exchange across both deep geological time (`@simulation`) and real-time player interaction (`@engine`):

- **Single physical truth:** Authoritative state owns where matter is, what it is made of, its phase/temperature, and its pore moisture. Rendering visualizes that state (and coarser LOD levels aggregate it) rather than faking matter with shader-only displacements or painted wetness.
- **Conservation under mixing and phase change:** Granular deposition, wetting, thawing, and erosion conserve mass and constituent properties — mixing snow with soil or wetting sand into mud retains each component's physical behavior (melt point, pore water, cohesion, albedo, acoustic response) instead of destructively overwriting an enum.
- **Simulation over noise:** Seeded RNG establishes initial physical and chemical heterogeneity; subsequent planetary evolution and local surface dynamics run from coupled physical laws, progressively replacing legacy procedural approximations.
- **Threaded & budgeted execution:** Real-time field solvers, streaming, meshing, and collider builds use worker pools and explicit per-step/spatial budgets so rich material physics scales smoothly on desktop hardware.

## World and support

The [voxel world](../@engine/src/world/type/VoxelWorld.hpp) uses sparse 4 m cubic chunks in all three axes. Only a chunk that holds matter is stored, with its 4 × 4 × 4 tiles of 1 m in one block, so loading or dropping a chunk is one entry. Each tile spans 8 × 8 × 8 voxels. A uniform tile stores its material once and expands to a 512-entry array when it contains mixed materials. Lookups remember the chunks they found and the ones they did not, in a small [cell cache](../@engine/src/voxel/type/CellCache.hpp) that every insert and erase updates. Even a const lookup writes that cache, so the voxel world and the water are read on the game thread only; workers get samples. Terrain masks, meshes, and colliders use local dense samples. Everything in it is ordinary material that can be excavated at any altitude.

The simulation defines the materials. The engine's [voxel view](../@engine/src/voxel/constant/Materials.hpp) uses their density, friction and face load capacity. After a cut, the [support check](../@engine/src/structure/fn/Collapse.cpp) finds connected pieces, checks weak bearings and defers decisions that depend on unloaded terrain. As the missing terrain becomes known, the game checks those pieces again. Detached solids enter Jolt with density-weighted mass properties. Loose voxels become grains of their original material. The [voxel solids contract](simulation/voxel-solids.md) documents the support, repose and debris rules. The build stock and excavated mass are reported separately.

The [voxel material byte](../@simulation/src/material/constant/Materials.hpp) carries rock lithology and a molten phase flag. Near and far meshes preserve both. Molten rock uses its lithology palette with thermal emission and is excluded from rigid terrain colliders.

[Surface cover](../@engine/src/game/fn/TerrainCover.cpp) stores up to fifteen sixteenths of a voxel above each exposed dry support. A sixteenth is 7.8125 mm. The terrain mesh draws the raised top and exposed lips, including across chunk borders. At sixteen units the engine writes an ordinary voxel and any remaining cover rests on its top. Partial cover survives chunk eviction and is stashed in ECEF when the world anchor changes. Removing a supporting voxel or placing matter into the covered space removes its exposed layer.

The [volcanic ground-flow projection](../@engine/src/game/fn/GroundFlows.cpp) publishes immutable snapshots of cooled lava, settled pyroclasts and thermal alteration. Intersecting voxel and horizon columns rebuild on the existing terrain worker queues, retaining current geometry until their replacement arrives. Voxel generation reapplies explicit edits and uses their actual material and contact accumulated after placement while retaining dug air. Each edit keeps its placement exposure across anchor changes. The flow solver resolves placements made during calendar catch-up before advancing past their dates. Natural replacements leave the edit record untouched and update affected collision and water terrain.

## Water and grains

[Water state](../@engine/src/water/type/Water.hpp) stores 256 integer volume units per full voxel, in bricks of one tile that also mark which of their cells are awake. A 30 Hz transfer step moves volume down openings and uses a shared snapshot of surface head for lateral flow. The [voxel water contract](simulation/voxel-water.md) describes settling, pressure resistance and surface exchange. A [connected backwater pass](../@engine/src/water/fn/Backwater.cpp) can move pressure head through a full, roofed passage. A gate or a newly placed solid blocks transfer across its occupied cells. Placing a solid in bulk water displaces the volume into available connected space before committing the edit.

A drop detaches an actual amount from a cell. [Airborne parcels](../@engine/src/water/fn/WaterParcels.cpp) use gravity, preserve that volume through flight and contact, and merge into the receiving water or terrain pool. Fast impacts emit short-lived foam cubes. [Sand](../@engine/src/granular/fn/Sand.cpp) detaches when support gives way or the neighboring slope exceeds its angle of repose. Grains settle back into voxels or remain in motion. Both types query static terrain and sweep against moving Jolt bodies, including the player's capsule.

Water, grains, and detached rock enter their escaped ledgers when their highest point falls below the simulation's world floor, and [one test](../@engine/src/world/type/VoxelWorld.hpp) decides that for all of them. The volume ledger includes bulk, airborne, stashed, pore, evaporated and escaped water along with boundary inflows. Sand grains and detached rock track their own losses. A player below the floor starts over at the spawn.

Voxel water is finite: a volume exists only because something seeded it. A future spring can release from a finite catchment or groundwater store using the head difference at a physical outlet, with the same volume debit. An impermeable dam can stop downstream flow until water finds an outlet or overtops it. Current fluid behavior approximates pressure and flow on the voxel grid, with a single gravity direction.

## Planet streaming

`@simulation/src/` is organized as a strictly acyclic micro-domain DAG (34 independent domains with zero strongly connected cycles; only the `planet/` composition root aggregates full planetary state). External modules (`@engine`, `@render`, `@app`) never include or access `IcoGrid`, `planet.grid`, `locateTriangle`, `icoLevel`, or internal `Planet` domain-struct fields directly — every read passes through semantic `@simulation/src/planet/` APIs (`WorldQuery`, `WorldSnapshot`, `PlanetSummary`, `QueryHint`, `BuildGlobeMesh`, `Checkpoint`).

### Multi-Scale Cascade Contract & Domain-to-Grid Ownership

Planetary state flows downward through an explicit semantic multi-resolution hierarchy whose grid resolutions are encapsulated inside `@simulation` behind [`grid::PlanetaryGridSpec`](../@simulation/src/grid/type/PlanetaryGrids.hpp) (`synopticLevel`, `tectonicLevel`, `catchmentLevel`, serialized in `.drvc` checkpoint headers alongside `PhysicsModelVersion`). External modules consume only the single production profile (`planet::productionGridSpec()`). Indicative spatial scales below are physical validity regimes, never hardcoded into physical constants:

| Layer / Grid | Indicative Scale | Authoritative Domain Ownership |
| --- | --- | --- |
| `MantleSpectrum` | Global spherical harmonics | Deep-mantle convection, dynamic topography, plumes, CMB heat flux (`mantle/`, `spectral/`) |
| `SynopticGrid` | ~223 km (L5; decoupleable from `TectonicGrid` via Jones 1999 + Leung & Ghan 1998 `SynopticClimate`) | Large-scale atmosphere (`weather::SpectralAir`), insolation, directional subgrid orography & IMEX climate (`radiation/`, `weather/`) |
| `TectonicGrid` | ~223 km `Standard` (`{5, 5, 7}`, meeting desktop 4.0 Ga & < 1 GB RSS SLO; ~111 km `fineTectonic()` `{5, 6, 7}` ready once L6 lid solver meets `<= 600 ms/Myr` & 0 halts over 4.0 Ga) | Viscoplastic plate mechanics (`tectonics/`, `rheology/`), flexural isostasy (`isostasy/`), crustal lithology & stratigraphy, per-basin ocean circulation + Godfrey island rule, global standing-water volume & carbon/calcium budgets (`ocean/`, `carbon/`, `hydrology/`), volcanic vents & impactors (`volcanism/`, `impacts/`, `glaciology/`) |
| `CatchmentGrid` | ~55.8 km (L7) | Drainage networks, river routing, deltas, coastal relief, and `RiverCrossingContract` outlet discharge & 4-class `(composition × grain-size)` sediment budgets (`landform/`, `channels/`, `coast/`) |
| Regional cascade (`Region` → `Local` → `Site` → `Voxel`) | ~1–5 km → ~50–500 m → ~1–10 m → `0.125 m` | Downscaled terrain, strata, fractures, local hydrology, volcanic flows, and interactive voxel world (`@engine`), consuming [`planet::WorldSnapshot`](../@simulation/src/planet/type/WorldSnapshot.hpp) and [`planet::RegionalFieldPatch`](../@simulation/src/planet/type/WorldSnapshot.hpp) |

### Three Memory Categories & Time-Coherent Snapshots

Every published [`planet::WorldSnapshot`](../@simulation/src/planet/type/WorldSnapshot.hpp) and [`planet::RegionalFieldPatch`](../@simulation/src/planet/type/WorldSnapshot.hpp) carries immutable `std::shared_ptr<const ...>` field blocks (zero `Planet` copies across rolling history ring buffers or async tile workers), explicit temporal provenance (`requestedTimeYears`, `committedGeologyTimeYears`, `atmosphericStateTimeSeconds`, `FieldValidityInterval` distinguishing `Instantaneous` vs `IntervalMean`, `snapshotRevision`, `physicsModelVersion`, `gridSpec`), and three distinct physical memory categories plus fluvial boundary contracts:

1. **Category 1 — Persistent Material Memory (`MaterialMemoryBlock`):** compact vertical [`StratigraphicColumn`](../@simulation/src/tectonics/type/Stratigraphy.hpp) stacks (lithology/composition, depositional/emplacement age, cementation, metamorphic $P\text{–}T$, hydrothermal/intrusive pulses), crustal lithology thicknesses, and primitive mantle silica fraction.
2. **Category 2 — Persistent Structural Memory (`StructuralMemoryBlock` + [`terrain::StructuralContract`](../@simulation/src/terrain/type/StructuralContract.hpp)):** multi-family fracture/foliation orientations with 3D dip, spacing, continuity, and mechanical competence, Lagrangian advected historical faults (`AdvectedFault`), dual-edge kinematics (`EdgeKinematics`), inherited suture weaknesses, and glacial flow memory (`GlacialHistory`).
3. **Category 3 — Short-Term Process Memory (`ProcessMemoryBlock`):** active climate (`temperature`, `precipitation`, `surfaceKelvin`, `co2Bar`), elevation, sea level, active uplift/subsidence & fluvial erosion exchange (`landformExchange`), and river runoff.
4. **Fluvial Boundary Contracts (`RiverCrossingContract`):** explicit `CatchmentGrid` / parent-basin crossing & marine-outlet discharge and 4-class `(felsic/basalt × coarse/fine)` sediment budgets, re-publishable via [`planet::republishRiverCrossing`](../@simulation/src/planet/fn/WorldSnapshot.hpp) when impoundment, damming, or breach alters downstream flow without mutating prior snapshots.

### Causal Weather/Geology Commit Contract & Future Fine-Scale Feedback

- **Causal commit splitting:** [`planet::advanceWorld`](../@simulation/src/planet/fn/WorldLifecycle.cpp) splits every calendar advance cleanly at every geological commit boundary (including `dt/2` adaptive/retry substeps). All complete 15-minute weather intervals ending at or before a geological commit evaluate on the **pre-commit** surface; if `maxAirSteps` runs out mid-catch-up, the geological commit is deferred until pre-commit weather catches up. Background weather workers check [`planet::geologyCommitDueBefore`](../@simulation/src/planet/fn/WorldQuery.hpp) and never step across a commit boundary. Smooth stepping, multi-interval jumps, and throttled/worker catch-up therefore produce bit-identical atmospheric states and snapshot metadata.
- **`AuthorizedDelta` rule for future fine-scale feedback:** Downstream layers (`CatchmentGrid` and the regional/voxel cascade) are strictly read-only consumers of upstream budgets (`riverWaterBudgetM3`, `sedimentBudgetM3`, ocean inventory, crustal mass). Any future fine-to-coarse intervention (e.g. player dams, channels, or breach events) may only enter coarse planetary state as an explicit mass- and water-conserving `AuthorizedDelta` validated and committed by the owning coarse domain, never by silently mutating coarse fields or withdrawing unbudgeted upstream water.

[WorldLoader](../@app/src/runtime/service/WorldLoader.hpp) evolves or seeks the global [planet](../@simulation/src/planet/fn/Planet.hpp) asynchronously via `planet::evolveStandardPlanet` / `planet::seekPlanet`, loading the nearest compatible [on-disk checkpoint](../@app/src/runtime/service/CheckpointStore.hpp) (`.drvc`) verified by `CheckpointSchemaVersion`, `PhysicsModelVersion`, and `PlanetaryGridSpec`, and streaming throttled [globe meshes](../@simulation/src/planet/fn/BuildGlobeMesh.cpp) with Voronoi-area-weighted telemetry (`planet::summarizePlanet`).

Once landed, [Nature](../@engine/src/nature/service/Nature.hpp) holds the active `World`, immutable `Planet` snapshots, and two engine worker pools. Voxel columns, far terrain, and collider shapes build on one pool (prioritizing voxels around the player ahead of far cubes); atmospheric weather steps on the other. The simulation thread (`SimThread`) runs fixed-step updates and hands immutable frames to the render thread with zero IPC.

The [terrain stream](../@engine/src/terrain/type/TerrainStream.hpp) keeps voxels around the player. Its unit is a column of 4 m chunks (`0.125 m` voxels): the band that holds the ground, chunks within a brush's reach of the player at any depth, and every chunk the player has edited. [Column](../@engine/src/terrain/fn/Column.cpp) samples [`planet::samplePlanetTerrain`](../@simulation/src/planet/fn/WorldQuery.hpp) through the encapsulated simulation boundary while downstream regional cascade layers will consume `WorldSnapshot` and `RegionalFieldPatch`.

The same background column task meshes chunks against the untouched world around them; a chunk next to edited ground is meshed on the game thread instead. Finished columns enter the world and the frame within a per-frame time budget.

The played [voxel world](../@engine/src/world/type/VoxelWorld.hpp) continues beyond its voxels. Rock that is not loaded reads as solid for collision and fluid barriers. The support check treats its load-bearing role as unresolved. Open sky above a column's band reads as air without being stored. A grain, a water parcel, or a detached body that reaches ground that is not loaded waits there unchanged and resumes when the ground arrives, so where it ends up does not depend on what happened to be loaded; none of that counts as escaped.

The spherical simulation owns the live tsunami catalogue, wet travel-time routes and signed wave phase at world calendar time. The engine admits finite tsunami water at loaded coastal boundaries using wet donors and the local terrain. The approximations and the limits of unvisited coast history are recorded in [planet credits](credits/planet.md#live-tsunami).

Every voxel write to a streamed world is journalled into [per-chunk edits](../@engine/src/terrain/type/Edits.hpp), reapplied on top of generated voxels whenever a chunk reloads. Persistent edit journals (`takeEdits`) feed back into coarse drainage and basins only through explicit `AuthorizedDelta` commits.

Terrain colliders around the player come from the same voxels. Their shapes are built in the background ahead of the player; an edited chunk and the chunks around a moving body get theirs at once. A player on foot whose surrounding chunks or colliders are not there yet [waits in place](../@engine/src/game/fn/Player.cpp) and the frame reports `streamingReady = false`. When voxels arrive around a body that overlaps them, it is lifted straight up, keeping its place on the map, to the first height at which it fits. Under a roof that is the floor of the pocket it is in, not the surface; a body caught sideways in a wall has no such height below the roof and comes out on top. Flight has no gravity, follows the view, collides where colliders exist, and never waits.

## Clock and weather

The [game](../@engine/src/game/type/Game.hpp) owns the world clock: the planet's age and the calendar seconds played since. Play always runs in real time; each command says how much calendar passes with it, from none to a year a second. [One function](../@engine/src/game/fn/Game.cpp) moves the natural world to the clock's date, and everything that lives on calendar time is advanced there.

The simulation owns the weather. The [game loop](../@engine/src/game/fn/Game.cpp) advances it toward the calendar with a bounded number of steps per call. The frame reports the backlog while the simulation catches up. The [spherical weather clock](simulation/sphere-surface.md#weather) defines when a step is due and how it interacts with geology. The frame carries the sun's direction and the weather at the player, and about once a second the clouds and the snowpack of the whole planet on the weather grid. The renderer draws from that and adds detail below a cell; it never makes weather up. Snow on the ground is the atmosphere's: it keeps snow per weather cell at a ladder of elevations, the frame passes the ladder and each cell's snow line on unchanged, and the renderer reads them at the height of the ground it draws. The engine invents none and bakes none into the far terrain, because snow moves with the calendar; glacier ice is ground.

## Live volcanic activity

The [volcanic site model](../@simulation/src/volcanism/fn/VolcanicEvents.cpp) fixes each vent to a crater in the same terrain sampled by the voxel stream and the far view. The [source model](../@simulation/src/volcanism/fn/VolcanicSource.cpp) computes when geological supply raises a chamber past its pressure threshold, then uses the discharged volume and flux for the onset pulse and the developing column. The [ash transport model](../@simulation/src/volcanism/fn/VolcanicAsh.cpp) owns airborne mass, wind transport, dry settling, rainout and cumulative ground dose. Local atmospheric queries see the vent's heat and moisture and the loss of direct light along a ray through ash.

The [game loop](../@engine/src/game/fn/GameVolcano.cpp) projects the uncurved vent and the ash volumes and sends a sound event when the pressure wave reaches the moving listener. The renderer applies curvature once and uses the same ash volumes to draw the cloud and reduce direct sunlight. The [ground integration](../@engine/src/game/fn/AshFall.cpp) converts cumulative received kilograms per square metre to cover in dry loaded voxel columns. It applies the incremental dose and retains the original ECEF stamps across anchor changes. The far view uses a coarser sample of the same settled dose for surface colour.

The [flow solver](../@simulation/src/volcanism/fn/VolcanicFlowStep.cpp) transports molten rock and dense pyroclasts in terrain-anchored cells, then publishes changed ground as immutable deposits. Lava carries the silica fraction of the [seeded mantle and crustal melt](../@simulation/src/petrology/fn/MagmaComposition.cpp) through every flux. The [vertical thermal calculation](../@simulation/src/petrology/fn/MeltHeat.cpp) assigns separate temperatures to the exposed skin, flow core and base. A single transported rock mixture therefore has a quenched surface over a moving interior. The base transfers heat into exposed soil, rock, ice or water. Primordial crust growth uses a conduction-limited front and keeps lithology separate from the molten phase.

The [lava renderer](../@render/src/weather/fn/FlowField.cpp) uses exposed faces of the simulated flow for both material shading and [local lighting](../@render/src/weather/fn/LavaLight.cpp). Primordial melt supplies emitting patches from the same terrain queries that generate the voxel ground. The terrain and water passes receive the resulting irradiance before post-processing.

The [globe inspector](../@app/src/ui/service/VolcanoInspector.cpp) reads the same chamber forecast used by the event solver. Choosing an onset sends the calendar an absolute forward target and pauses playback. Locate centres the globe on the vent and Visit queues the usual globe teleport.

## Water at play time

[Game water](../@engine/src/game/fn/GameWater.cpp) prepares tide, the local currents and the wave carriers before the fixed-step engine uses them. The astronomical tide and its current use calendar seconds. Carrier phase and splash age use the continuously running physics clock. The frame's waterline is sampled from the same field at the end of the last step, and the voxel water depths at the feet and the eye are separate observations.

When loaded terrain blocks projected voxel water and connected cells have insufficient room, the engine preserves its units and position in the ECEF stash for a later reanchor. Debris impacts use the exposed voxel-water surface shared with meshing and estimate contact between physics poses. The engine samples the spherical water surface through the same footing query used for the player.

[The current grid](../@simulation/src/water/fn/WaterFlowBuild.cpp) has local wet-component identifiers. Physical current interpolation respects wet connections and water medium. Grid curl measures rotation already present in those velocities. Fine voxel barriers also gate [coastal swash](../@engine/src/water/fn/CoastalWaves.cpp). Swash enters voxel accounting as an ocean boundary inflow only after an open path reaches an ocean column outside the loaded terrain. A traversable path that cannot be confirmed within the search bounds is deferred.

Terrain samples are cached over short moves. Tide and the derived local grid refresh immediately after anchor changes, explicit calendar jumps and material changes in tidal height.

The connected marine sheet carries an explicit flag for tide and swell. The [wave sampler](../@simulation/src/water/fn/WaveSample.cpp) and [surface shader](../@render/shader/common/WaterWaves.slang) use six linear directional carriers, a combined depth cap and radial event packets. Wind sea uses local wind fetch. The incoming fair-weather swell is a prescribed basin boundary, independent of local wind. Eight traces estimate how exposed the water is, with 8 m sampling through nearby shelter and coarser sampling offshore. The coherent boundary carrier fades when opposing sectors cancel. Dispersion uses an offshore forcing depth and holds depth locally constant for carrier slopes. The mesh samples the 8 m bathymetry near the camera and fades carrier displacement with distance. Inland event packets use nearby sampled inland depth and are drawn within the extent of that grid. The engine samples detailed terrain for physical water contact.

Water's optical properties belong to the visible medium. The brown or light colour of the bed is rendered through the water and attenuated along the incident and outgoing paths. The water-grid column supplies stable optical thickness where there are enough wet samples. Screen depth locates the refracted bed and supplies thickness where the grid is unavailable. Refraction blends out near incompatible depth hits and silhouettes. World-space plume and stirred sediment modify absorption and scatter. Bed-sediment entrainment is a limited optical proxy for loose material under sufficient stress. The shallow seabed uses patches of actual rock, sand and silt in the terrain classification. Patches are fixed in world space so the bed seen through water shares the same substrate as the exposed voxel world.

Inland wind ripples grow to longer scales with connected upwind reach. The shader blends fixed fine and coarse structures as river speed increases and advects them in two phases with a 3 m/s visual speed cap. Foam uses the open-channel Froude number in rapids. It also forms where resolved incoming flow impinges on an impermeable freshwater bank. That signal comes from the removed normal component, so stationary water and tangential flow produce no impact foam. This grid approximates terrain at 8 m. It does not resolve individual voxel obstacles. Offshore foam and shore breaking use crest and wind strength. The sky and celestial highlights share the Fresnel reflection budget.

## Far terrain

The far terrain is cubes.

### Cubes

Beyond the voxels the world is shown [at coarser cube sizes](../@engine/src/horizon/type/CubeChunk.hpp): levels `1..14` hold cubes from `0.25 m` up to `2048 m` horizontal edge with vertical anisotropy (`yEdgeOf`) preserving slope fidelity. [CubeChunk](../@engine/src/horizon/fn/CubeChunk.cpp) samples [`planet::samplePlanetTerrain`](../@simulation/src/planet/fn/WorldQuery.hpp) in ECEF through the encapsulated simulation boundary; a cube is solid if the world is solid at its centre, the top cube carries surface cover, and steeper risers expose bedrock. Columns hold no overhangs, which only the voxels have. Chunks are 32 cubes along every horizontal edge and meshed with per-corner ambient occlusion.

[FarCubes](../@engine/src/horizon/type/FarCubes.hpp) maintains nested rings of chunks centred on the eye so each cube stays a few pixels wide across the horizon out to hundreds of kilometres. The renderer draws each level inside its box and outside the next finer one; missing finer chunks fall back cleanly to the next coarser level so no hole appears. Coarse levels build first, and levels too fine for the eye's altitude or speed rest.

Standing water is emitted as top faces over wet columns so discrete cube rounding neither floods adjacent dry land nor lifts a lake bed above its waterline.

All geometry passed from `@engine` to `@render` is anchored relative to the local ENU frame near the camera so shaders, shadows, and uniforms only operate on small single-precision coordinates while planetary positions stay double-precision ECEF.

## Display

[`WorldRenderer`](../@render/src/service/WorldRenderer.hpp) draws the scene directly via `SDL_GPU` using build-time compiled `Slang` shaders (Metal MSL on macOS arm64, DXIL on Windows x64) with reversed-Z floating-point depth so one view holds `0.125 m` voxels at the camera and horizon terrain hundreds of kilometres away.

Voxel chunks and every far-cube level share one [`TerrainRenderer`](../@render/src/cubes/service/TerrainRenderer.hpp): faces are [packed](../@render/src/cubes/fn/PackFaces.cpp) into four 32-bit words per quad relative to a batch anchor and expanded on the GPU (`Cube.vert.slang` applies spherical curvature drop). Plain shading (`L`) drops albedo and most air effects for judging pure geometry.

### What the ground's look is made of

| Part | Where it comes from |
| --- | --- |
| Shape, material, standing water, sun direction, snow | Simulated; `@render` draws what the `Frame` carries. |
| Colour of a place | The palette colour of the simulated material. Nothing colours ground by height or slope. |
| Micro-variation within a cube | World-anchored procedural grain/mottling modulated by cube scale so each cube stays visually coherent without inventing geometry. |
| Light & Shadows | Flat per-face lighting with corner occlusion, 4-cascade curved sun shadow maps, and [`SkyLight`](../@render/src/sky/fn/SkyLight.cpp) bounce + twilight; coarse cubes blend in column-slope shading below 45°. |
| Snow | Rendered from the simulation's snowpack elevation ladder on cube tops and gentle stairs (40°–45°); steep rock faces stay bare. |
| Sky, Air & Clouds | [`SkyRenderer`](../@render/src/sky/service/SkyRenderer.hpp), [`CelestialPass`](../@render/src/sky/service/CelestialPass.hpp) (BSC5 stars & Milky Way), [`AtmospherePass`](../@render/src/atmosphere/service/AtmospherePass.hpp) (aerial perspective, valley fog, rainbows, volumetric clouds marched from simulated weather bands with GPU [`NoiseVolumes`](../@render/src/clouds/fn/NoiseVolumes.hpp) sub-cell structure), and [`StormFxPass`](../@render/src/weather/service/StormFxPass.hpp) (rain, snow, lightning). |
| Water & Lava | [`WaterFlowGpu`](../@render/src/water/service/WaterFlowGpu.hpp) (directional wave carriers, optical bed attenuation, foam) and [`VolcanicFlowPass`](../@render/src/weather/service/VolcanicFlowPass.hpp) (emissive molten rock & [`LavaLight`](../@render/src/weather/fn/LavaLight.cpp)). |
| Post-processing | [`ComposePass`](../@render/src/post/service/ComposePass.hpp) + [`OcularUpdate`](../@render/src/post/fn/OcularUpdate.cpp) (human-eye exposure adaptation, solar glare, AgX tone mapping) followed by [`OverlayRenderer`](../@render/src/fx/service/OverlayRenderer.hpp) and `RmlUi` HUD via [`RmlGpuBackend`](../@app/src/ui/service/RmlGpuBackend.cpp). |

## Orbital globe and map

[`GlobeRenderer`](../@render/src/map/service/GlobeRenderer.hpp) renders the planet both as an interactive 3D orbital globe and as a 2:1 equirectangular flat map (`P`), with GPU topographic contour lines and atmospheric/weather overlays driven by [`BuildGlobeMesh`](../@simulation/src/planet/fn/BuildGlobeMesh.cpp) and [`GlobeWeatherSummary`](../@app/src/ui/fn/GlobeWeatherSummary.cpp).

[`GameUi`](../@app/src/ui/service/GameUi.hpp) splits the navigation overlay into **Player Map (`M`)** and **Planet Inspector (`I`)** (including [`VolcanoInspector`](../@app/src/ui/service/VolcanoInspector.cpp)), supporting orbital inspection, live deep-time evolution preview, and click-to-land / teleport directly onto the `planet::Planet`.

## Diagnostics and verification

- **`terra` CLI (`@simulation/tool/`):** standalone headless diagnostics built by `xmake`, including `terra sphere-audit` (deep-time planetary evolution, conservation budgets, ETOPO1-on-L5 Earth-reference macro-geomorphology diagnostics, and `profile::StepProfile` stage timing), `terra initial-audit` (CHILI Earth magma-ocean benchmark), and `terra approx-check` (exhaustive ULP verification of deterministic `core::approx::` math).
- **Automated tests:** `simulation-tests` (`cd @simulation && mise run test`) and `derivean-tests` validate physical invariants, mass/energy/water/carbon/calcium conservation, seek determinism, and engine subsystems.
- **In-app telemetry:** [`FrameBench`](../@app/src/runtime/fn/FrameBench.hpp) and the `F3` performance HUD report live frame, simulation, and GPU timings.
