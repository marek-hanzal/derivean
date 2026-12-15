# DeRivean architecture

DeRivean is a standalone C++23 desktop voxel physics sandbox shipping as a single self-contained native binary (`DeRivean.app` on macOS arm64, `DeRivean.exe` on Windows x64) with zero non-system runtime dependencies and zero Boost dependencies.

## Module ownership

DeRivean uses a strict 6-module linear dependency stack with zero cycles:

`@core` ← `@world` ← `@simulation` ← `@engine` ← `@render` ← `@app`

| Module | Ownership and active responsibilities |
| --- | --- |
| [@core](../@core) | **Frozen bedrock.** Zero-dependency C++23 infrastructure: domain-agnostic compile-time calculation-graph DAG (`calculation-graph` parameterized via `QuantityTraits<QuantityType>`), reusable multi-threaded `WorkQueue` (`work-queue`), OS thread quality-of-service hints (`threading`), 3D double vectors & spherical geometry (`vector`), and Knuth TwoSum compensated arithmetic (`arithmetic`). Zero includes from upward modules and zero third-party packages. |
| [@world](../@world) | **Frozen bedrock.** Authoritative spherical planetary geometry and SoA matter representation: Lloyd-relaxed Spherical Centroidal Voronoi Tessellation (`voronoi-sphere`) with Delaunay walk location, 4-ary Sphere-BVH (`sphere-bvh`) for exact ray casting and spatial overlap queries, and finite radial columns + central core stored in Structure-of-Arrays `MaterialFields` (`matter`). Zero named geological entities and zero third-party packages. |
| [@simulation](../@simulation) | Authoritative CPU physical laws and dimensionless time: planetary `QuantityTraits` bindings (`calculation-quantities`), universal data-driven equation-of-state thermodynamics (`thermodynamics`) and blackbody radiance (`material`), Equivalent-Sphere Barnes-Hut self-gravity (`gravity`), hydrostatic radial initialization with seeded compositional mixing (`planet-initialization`), exact rational `ExactSeconds` / `SampleTime` and `Interval` algebra (`sample-time`, `interval`, `interval-execution`, `time`), joint physical transfer settlement (`physical-transfer`), and reference Earth–Sun–Moon astronomy, insolation, solar corona, eclipses, tidal spin, and geographic calendars (`astronomy`, `solar-orbit`, `lunar-orbit`, `tidal-orbit`, `kepler-orbit`, `solar-corona`, `solar-eclipse`, `lunar-eclipse`, `lunar-observation`, `insolation`, `geography`, `chronology`, `planet-chronology`, `planet-horizon`, `planet-calendar`, `solar-calendar`). |
| [@engine](../@engine) | Simulation runtime, views, persistence, and 3D surface exploration: background `PlanetRun` / `RunController` (`planet-run`), `PlanetGraph` and direct CPU sample execution (`calculation-execution`), atomic snapshot publication and `MaterialColumn` retention, planetary light evaluation (`planetary-light`), CPU inspection views (`planet-view`), archive v3 serialization (`planet-archive`, `planet-restoration`, `planet-storage`, `planet-file`), interval diagnostics (`planet-diagnostics`, `planet-interval`), orbital/surface cameras (`camera`), and 3D regional surface exploration with adaptive `SurfaceChunkStream`, continuous Voronoi `SurfaceRelief`, Jolt double-precision collision tiles, and player flight/ground physics (`surface-chart`, `surface-chunk-stream`, `surface-collision-tile`, `surface-destination`, `surface-explorer`, `surface-flight-speed`, `surface-player-collision`, `surface-relief`, `jolt`). |
| [@render](../@render) | Pure C++23 SDL_GPU + Slang hardware renderer (compile-time Metal/DXIL compilation embedded via C23 `#embed`): GPU device & swapchain lifecycle (`device`, `resource`), `pre-astra` thermal/daylight globe & 2:1 flat equirectangular map (`thermal-globe`, `planet-surface-map`, `globe-axis`, `surface-location-marker`), procedural `space-sky` with optical Sun, coronal volume, starfield, and lunar phases/eclipses (`space-sky`, `coronal-density-texture`, `eclipse-light`, `lighting`), and `terrain-v4` reversed-Z 3D surface renderer with parallel `core::WorkQueue` chunk geometry packing (`planet-surface`, `regional-surface-geometry`, `regional-surface-walls`, `world`). |
| [@app](../@app) | Desktop entry point (`main.cpp`), SDL3 window/event loop (`desktop`), shared `PlanetControl` coordinator (`planet`), RmlUi HUD & keyboard/pointer controls (`ui`, `input`), asynchronous PNG frame capture (`frame-capture`), local Unix/Winsock MCP socket server & stdio bridges (`mcp`, `mcp-socket`), and embedded application resources (`resource`). |

## Frozen bedrock and v6 simulation contracts

1. **Frozen Bedrock (`@core` and `@world`):** `@core` and `@world` are frozen foundation libraries. Do not modify them during physics, rendering, or gameplay tasks unless explicitly approved with concrete justification.
2. **100% Data-Driven Materials:** Never write material-specific C++ or Slang code branches (no `if (isIron)`, `if (isLava)`, `if (isWater)`, no bespoke per-chemical EOS or shader paths). Materials are data rows of physical and optical properties evaluated by uniform general laws.
3. **Zero Named Geological Entities in `@world` and `@simulation`:** Never introduce `TectonicPlate`, `Lava`, `Crust`, `Mantle`, `Core`, `Ocean`, `Mountain`, or `Biome` structs, enums, or simulation branches. Every macroscopic feature is purely an emergent projection of conserved matter state (`components`, `internalEnergyJoules`, `momentum`, geometry) and derived continuous properties (`temperature`, `pressure`, `meltFraction`, `density`, `viscosity`, `yieldStrength`).
4. **Isolated Worktree Workflow:** Execute implementation work in an isolated git worktree under `.out/worktrees/<task>` branched from local `main`, verify all checks there, fast-forward merge into local `main`, and delete the temporary worktree and branch so local `main` stays clean, buildable, and playable at all times.

## Desktop lifecycle

[`main.cpp`](../@app/src/main.cpp) validates command-line arguments before starting local control or opening a window. The game starts cleanly on the Home screen without an active planet. **Play** or **Enter** initializes the [default configuration](../@engine/src/planet-run/schema/Configuration.hpp) paused at step zero with solar daylight enabled by default and displays the free 360-degree trackball globe at a 32-degree orbital telephoto field of view.

**Custom planet** opens the setup form for seed, Voronoi subdivision resolution, compositional mixing amplitude, positive Deep Time step count, and target step. **Load** opens a saved `.drvplanet` archive paused. From orbital view, clicking or double-clicking the planet selects or lands on a site, **Tab** toggles the cover-fit 2:1 equirectangular flat map, **I** toggles the inspector, **F1** toggles controls help, and **Esc** closes overlays or opens the Home menu.

### Run and view ownership

[`runDesktop`](../@app/src/desktop/fn/RunDesktop.cpp) serializes player input and local MCP commands on the desktop thread through one [`PlanetControl`](../@app/src/planet/service/PlanetControl.hpp). Its [engine run](planet-run.md) initializes the SCVT Voronoi grid and radial columns (`MaterialFields`) and advances toward the requested target on a background worker using `core::WorkQueue`. No camera, query, redraw, or wait advances physical time. The game keeps showing the last committed snapshot while a calculation runs.

An invalid start preserves the existing run, camera, and selection. Until a new run publishes its first complete snapshot, `worldAvailable` is false and no measurements or clock are exposed. A step failure retains the last complete snapshot. Relative jumps require a paused boundary; local MCP commands supply the run identity and revision they observed.

### Saving and restoring a run

Player controls and [local MCP](planet-control.md#saving-and-loading) submit storage requests through `PlanetControl` to the [engine storage worker](planet-storage.md). Archives use format v3 (`planet-archive`) under SDL3's per-user preference directory (`planet.drvplanet` for the default slot and `mcp-planets/slot-<name>.drvplanet` for named MCP slots). The codec stores the fixed configuration, exact committed `SampleTime`, Voronoi grid parameters, SoA radial-column `MaterialFields`, and CRC-32 integrity checksum; legacy formats are rejected cleanly. [Planet restoration](planet-restoration.md) validates the decoded state and rebuilds the Sphere-BVH, recovered thermodynamic states, Equivalent-Sphere Barnes-Hut gravity mechanics, and surface reference before atomic publication.

### Frame ownership

- The [CPU view](planet-view.md) borrows committed matter, recovered `MaterialColumn`, gravity mechanics, and [surface reference](surface-height.md) from one retained [`Snapshot`](../@engine/src/planet-run/schema/Snapshot.hpp). A [`PlanetFrame`](../@app/src/planet/schema/PlanetFrame.hpp) binds camera state, view mode (orbital globe, 2:1 flat map, or 3D local surface), selection reading, and inspector visibility to that exact snapshot.
- [`drawDesktop`](../@app/src/desktop/fn/DrawDesktop.cpp) reuses the prepared frame until snapshot, run status, view, surface state, or drawable layout changes. The [globe](globe-render.md) or 3D surface and RmlUi overlay render into the same offscreen texture before presentation and optional PNG capture. Only a complete submission publishes the submitted handle.

### Local terrain view

Landing on a planetary site opens the 3D local surface view (`terrain-v4`) anchored at the chosen surface direction. `SurfaceExplorer` manages first-person grounded walking (with Jolt double-precision collision tiles via `SurfacePlayerCollision`), flight mode with altitude-scaled cruise speed (`SurfaceFlightSpeed`), flashlight lighting (`F`), and continuous surface coordinates across the Voronoi planetary relief (`SurfaceRelief`). `SurfaceChunkStream` maintains a quadtree of surface chunks around the player and `PlanetSurfaceRenderer` packs roof, gap, and wall GPU buffers in parallel using `core::WorkQueue` with bit-for-bit deterministic output order. Returning to orbit or replacing the run discards local surface state cleanly without mutating committed simulation matter.

## MCP control

Run `mise run play` for the regular game or `mise run inspect` for the desktop inspector. Both enable local [MCP](credits.md#third-party-libraries--fonts). The binary itself requires `--mcp` to listen. The client can connect, disconnect, and reconnect without owning the window.

In a trusted checkout, `mise run mcp` runs the local stdio bridge (`@app/tools/derivean_mcp.py`). Call `game_instances` to discover live process IDs and unique instance names, then pass the chosen `instance` to `game_call`. For other stdio hosts, use `python3 @app/tools/mcp_bridge.py --list` or `--pid <pid>`. All connections use newline-delimited UTF-8 JSON-RPC over a private local socket (macOS `/tmp/derivean-<uid>-<pid>-<random>/mcp.sock` with peer identity verification; Windows AF_UNIX under `%LOCALAPPDATA%\derivean-<pid>-<random>`). There is no network listener.

`derivean --mcp --headless` opens no window and initializes video/GPU lazily on the first screenshot request. Discover supported calls with `tools/list`. [Planet control](planet-control.md) defines arguments and response fields. `game_screenshot` returns an absolute local PNG path; open it before reading state. Pair queries, state, and screenshots by `runIdentity`, `revision`, `step`, `mode`, and exact elapsed seconds.

## HUD GPU uploads

RmlUi geometry and textures retain their source bytes until the command buffer containing their copy pass is submitted. If staging fails, the HUD draws resident resources and retries pending uploads on a later frame; failed allocations invalidate capture and rebuild font resources cleanly on retry. Deferred releases keep resources referenced by an in-flight frame alive through submission or cancellation.

## CPU simulation contract

Physical state belongs to C++ on the CPU. Derive observations, collisions, and rendered surfaces from the same committed state. Verify replay, independent analytic expectations, controlled perturbations, and physical balances. Measure the actual workload before optimizing.

### Causality and time

Derive each change from valid physical state, boundary conditions, or an explicit physical input with an effective simulation time. Use randomness only to initialize physical conditions. Fix seed, planetary parameters, Voronoi resolution, radial layer count, main step count, and accuracy rules at run creation. Keep frame duration and machine speed out of physical decisions.

Require bitwise reproducible physical state and continuation on the same supported platform with the same simulation version, run configuration, timed physical inputs, and ordered sequence of physical root intervals. Preserve bitwise equality across worker count or work order, machine speed, camera and UI use, passive MCP reads, pauses, and restoration. In Deep Time, `+5` and five `+1` steps traverse the same five physical root intervals and must produce bitwise-identical state. In Day Time, each `game_advance_day_time` supplies one exact rational physical root interval (`ExactSeconds`). Follow [intervals](intervals.md) and [`computeBoundary`](../@engine/src/planet-run/fn/ComputeBoundary.hpp).

### Physical balances

Declare the system boundary, reference frame, and origin for angular momentum. Account for mass by conserved constituent, total energy including kinetic and internal energy, linear momentum, and angular momentum, including external fluxes, sources, and work. Check both physically distinct subintervals and the complete interval. Derive tolerances from numerical error and physical scales in SI units; reject the entire candidate and retain the last valid committed state when any required balance fails.

### Numerical findings

Aim for physically credible planetary and terrain evolution at reasonable cost. Assess errors in physical units at the local scale of the process. Measure or bound drift over the relevant duration using the actual frequency, sign, and persistence of contributions. Separate model uncertainty from numerical error and weigh the physical benefit of refinement against time and memory costs. The 0.125 m local voxel grid is a projection only and sets no physical tolerance.

A numerical blocker requires a reproduction or proof that the error causes instability, significant cumulative drift, violation of a justified balance, physically incorrect motion, creation or loss of matter, failure to advance within the supported regime, or a material change to terrain in a supported run. Document representation error alone as an advisory limit. Never relax tolerances across the board or discard small contributions. Causality, bitwise replay on the same platform, and rejection of unbalanced steps remain mandatory.

### Material equilibrium and self-gravity

- **Universal data-driven thermodynamics (`@simulation/src/thermodynamics`):** Component laws are table-driven material parameter rows evaluated by uniform equation-of-state routines (`ComponentLaws`, `EvaluatePressureTemperature`, `RecoverMaterialStates`, `RecoverVolumeEnergy`, `Isentrope`, `MixtureComposition`). The mixture solver derives pressure, temperature, density, and solid/liquid phase amounts from component masses, occupied volume, and internal energy without material-specific code branches. See [thermodynamics](thermodynamics.md) and [thermal rendering](thermal-rendering.md).
- **Self-gravity (`@simulation/src/gravity`):** [Gravity](gravity.md) reads one immutable `MaterialFields` inventory and evaluates point fields and per-volume acceleration, force, torque, and self-binding energy via the Equivalent-Sphere Barnes-Hut tree (`BuildBarnesHutTree`, `EvaluateBarnesHutTree`, `SphereKernel`, `GravityMechanics`). It leaves committed matter and clock unchanged.
- **Hydrostatic initialization (`@simulation/src/planet-initialization`):** `initializePlanet` builds a hydrostatically balanced radial profile across the Voronoi columns + central core from the data-driven component laws and applies seeded zero-net-mass compositional mixing (`SeededSphericalField`) before publishing step zero.

### Compiled calculation graph

[`CompileGraph.hpp`](../@core/src/calculation-graph/fn/CompileGraph.hpp) in `@core` exposes the domain-agnostic compile-time DAG library (`derivean::core::graph`). Any domain specializes `core::graph::QuantityTraits<QuantityType>` to bind its units, value types, shapes, and balance/wake predicates without touching `@core`. [`PlanetaryGraph.hpp`](../@simulation/src/calculation-quantities/fn/PlanetaryGraph.hpp) in `@simulation` supplies the planetary `QuantityTraits<Quantity>` specialization and re-exports the graph primitives into `derivean::simulation::graph`.

A `Graph<Entries...>` is checked completely during `consteval` compilation before exposing `Graph::plan`:

- `Field<name, quantity, scope, origin>` declares a typed port with unique name, unit, shape, scope (`point`, `volume`, `region`, `interval`), and origin (`committed`, `intermediate`, `proposal`, `previous`).
- `Source<Input>` binds a committed input; `Node<name, subgraph, function>` binds a pure free function taking `const Field&` inputs and returning a `Field` or `std::tuple` of `Field`s by value; `Publish<Output>` exposes an output across subgraph boundaries.
- `Request<name, Stock>` and `Balance<name, subgraph, function, Stock>` enforce that competing transfer proposals on a stock enter its single joint balance node exactly once.
- `Iteration<Previous, Initial, Next>` and `Wake<Change, recipient>` declare cross-pass feedback and event notifications while rejecting direct same-pass cycles via Kahn's topological sort (`Order.hpp`).
- `diagnose<Entries...>()` and the `validGraph` concept report exact compile-time diagnostics (`Problem`, node name, field name).

The production [`PlanetGraph`](../@engine/src/planet-run/fn/PlanetGraph.hpp) wires `recoverPlanetMaterial`, `assemblePlanetGravity`, and `integratePlanetGravity` over immutable `MaterialFields` and cancellation tokens.

### CPU sample execution

[`beginSample<Graph>`](../@engine/src/calculation-execution/fn/ExecuteSample.hpp) binds an immutable base, a prepared `SampleTime` transition, law bindings, activations, and limits. [`SampleStore`](../@engine/src/calculation-execution/service/SampleStore.hpp) publishes a single handle to committed `MatterView`, exact clock, and continuation.

#### Requests and publication

1. Choose the exact [physical time mapping](intervals.md#physical-time-of-a-sample) (`deepTimeTarget` or `prepareDayTimeSample`) and run one or more samples through [`beginSequence`](../@engine/src/calculation-execution/fn/ExecuteSequence.hpp).
2. `validateActivation` verifies first-pass reachability before the store checks the exact base under lock and issues a unique lease.
3. `executeSample` evaluates ready DAG levels in parallel over the immutable interval start, projects accepted outputs in deterministic plan order onto a private candidate, and validates the combined state and continuation.
4. Only after every subinterval succeeds does publication swap the new snapshot, exact end time, and continuation atomically under lock. Any failure or cancellation discards the trial and retains the previous committed state.
5. `SpatialFieldBindings` ([`SpatialFieldBindings.hpp`](../@engine/src/calculation-execution/fn/SpatialFieldBindings.hpp)) checks full spatial read/apply/validate/publication contracts at compile time.

#### Transfer ownership and balances

Within a sample, internal interval boundaries belong to the ending interval so simultaneous claims at one boundary enter a single joint decision. [`OwnBoundary.hpp`](../@engine/src/calculation-execution/fn/OwnBoundary.hpp) removes identical boundary replays before balance evaluation and rejects conflicting claims. [`resolveTransfers`](../@simulation/src/physical-transfer/fn/ResolveTransfers.hpp) orders positions deterministically, checks debits before simultaneous credits, mixes parcels in the heaviest participant's rest frame ([`TransferArithmetic.cpp`](../@simulation/src/physical-transfer/fn/TransferArithmetic.cpp)) with FMA-compensated relative momentum, and checks component mass, total energy, and momentum residuals within 32 binary64 ulps ([`ComputeBalance.cpp`](../@simulation/src/physical-transfer/fn/ComputeBalance.cpp)).

#### Work queue

[`WorkQueue`](../@core/src/work-queue/service/WorkQueue.hpp) in `@core` owns reusable worker threads (`std::jthread`). The thread count includes the caller and defaults to one (zero throws `std::invalid_argument`). Synchronous `runBatch(count, evaluate)` invokes every index in `[0, count)` exactly once on success with dynamic chunk claims (`targetClaimsPerThread = 4`, bounded by `maximumClaim = 16`). Callbacks share read-only inputs and write distinct output slots; callers collect outputs in deterministic index order after return. Nested or concurrent submissions throw `std::logic_error`. On exception, new claims stop, active calls finish, and the lowest failing index's exception propagates cleanly. See [C++ synchronization references](credits.md#sample-execution-and-transfers).

## Standalone reference calculations

Reference Earth–Sun–Moon orbits, split clocks, and calendar dates supply astronomical boundary conditions for insolation, illumination, and sky rendering without prescribing planetary evolution.

### Earth–Sun motion

The reference orbit supplies Sun position in metres, Earth–Sun distance, axial tilt, solar irradiance, and lunar geometry aligned to December solstice at the La2004 epoch (`earthSolarOrbit`, `EvaluateLunarOrbit`, `EvaluateLunarTidalTrajectory`, `TidalSpin`). IMCCE La2004 tables are interpolated with an eight-sample stencil over −40 Myr to +20 Myr (clamping elements continuously outside that range), Kepler's equation gives apparent solar longitude and radius, and Gough's secular luminosity model scales 1 AU irradiance. See [astronomy credits](credits.md#planetary-astronomy-tidal-spin-evolution--insolation).

### Dry silicate at local pressure

For standalone dry silicate reference checks (`0–140 GPa`), specific energy $u$ in J/kg relates temperature $T$ in K and melt mass fraction $f$ by

$$u = c T + L f, \qquad f = \operatorname{clamp}\left((T - T_s)/(T_l - T_s), 0, 1\right),$$

with $c = 1000\text{ J/(kg K)}$, $L = 400000\text{ J/kg}$, and piecewise solidus/liquidus anchors from Hirschmann, Fiquet et al., and Nikolaou et al. (see [silicate thermodynamics credits](credits.md#silicate-thermodynamics)).

## Microdomains and zero-abbreviation naming

Two structural rules apply across every module without exception:

- **One responsibility per microdomain:** Place every unit of code under `src/<microdomain>/{schema,constant,fn,service}` (and matching domain directories under `@render/shader/`). Keep data in plain structs under `schema/` (one primary struct per header, one owner), physical/geometric constants with explicit units under `constant/`, pure free functions under `fn/`, and classes under `service/` exclusively for real RAII/lifecycle/resource invariants. Never create catch-all `util`/`common`/`helpers` buckets. Examine any handwritten C++ or Slang file above 250 lines and split mixed responsibilities or document cohesion and line count at its top.
- **Zero abbreviations in code:** Always write full, explicit English words — with physical units where applicable — for every C++ type, struct, field, function, parameter, local variable, Slang symbol, and UI identifier (e.g., `temperatureKelvin`, `stepDeltaSeconds`, `minimumCoordinateZ`, `cellIndex`, `velocityMetersPerSecond`, `configuration`, `buffer`, `performanceBadge` — never `temp`, `dt`, `minZ`, `idx`, `pos`, `vel`, `cfg`, `buf`, `perf`).
