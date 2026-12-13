# DeRivean architecture

DeRivean is a desktop voxel game. [V5 #463](https://github.com/marek-hanzal/derivean/issues/463) and its native sub-issues own the terrain plan, dependencies and acceptance cases. Compare each selected issue with current local `main` and agree on its scope before implementation.

## Desktop lifecycle

`@app/src/main.cpp` validates arguments before starting local control or opening a window. The application currently has no planet. There is no seed input, simulation worker, save format, map, collision surface, planetary clock or CPU world query. Both checkpoint options fail before any file access. No input, shader or camera provides a substitute world.

`runDesktop` owns the event loop. The status screen reports the missing simulation. Click the inspector button or press **I** to show the graphics driver and whether the local listener is enabled. Click Quit, press **Esc** or close the window to exit. The inspector starts open with `--inspect`. Both window modes use the same process, input and rendering path. The static window redraws on events and retries incomplete frames. Local control stays responsive between redraws.

## Module ownership

| Module | Active responsibilities |
| --- | --- |
| [@app](../@app) | SDL process, window, events, RmlUi interface, frame capture, private socket, stdio bridges and resource packaging. |
| [@render](../@render) | SDL_GPU device, swapchain, shader and pipeline loading, upload helpers and the two interface shaders. The device allocates depth only on explicit request. The separate section library projects queried material polygons for diagnostics. |
| [@engine](../@engine) | Native thread scheduling hints used by the PNG writer. The engine tests exercise independent camera matrices, rays and Jolt type registration. The application creates no Jolt world or player. |
| [@world](../@world) | [Finite material fields, spatial index, point, volume and section queries](matter.md), vectors, spherical geometry and error-free summation. |
| [@simulation](../@simulation) | [Compiled calculation graph](#compiled-calculation-graph), [dimensionless intervals](intervals.md), validation and handoff of explicit material inventories, standalone split clock, calendars, reference astronomy, geographic coordinates, illumination geometry and isolated material relations. The CPU and section tests supply the inputs. The desktop target has no dependency on this library or its reference ephemeris. |

## MCP control

Run `mise run play` for the regular game or `mise run inspect` for the desktop inspector. Both enable local [MCP](credits.md#third-party-libraries--fonts). The binary itself requires `--mcp` to listen. The client can arrive after the game starts, disconnect, and reconnect without owning the window. Closing the window or stopping the game normally closes the listener and removes its files.

In a trusted checkout, [Codex project configuration](../.codex/config.toml) starts `mise run mcp`. This small local stdio process never starts a game. It can start before any game exists. Call `game_instances` to obtain the current process IDs and unique instance names. Pass the chosen name as `instance` to `game_call`. Omit `name` for native tool schemas, or set it to a game tool with optional `arguments`. Each call opens its own connection to the selected endpoint. The bridge never redirects a stale instance name.

For other stdio hosts, `python3 @app/tools/mcp_bridge.py --list` lists paths and process IDs. Run `python3 @app/tools/mcp_bridge.py --pid 12345` with the chosen process ID for a transparent session exposing the native tools directly. Omitting `--pid` requires exactly one instance. On Windows use `python`. Hosts with socket support can use the listed path directly. All game connections use newline-delimited UTF-8 JSON-RPC with one MCP initialization per connection.

- macOS creates `/tmp/derivean-<uid>-<pid>-<random>/mcp.sock` under a private directory and checks peer identity. Windows uses a Winsock AF_UNIX pathname under `%LOCALAPPDATA%\derivean-<pid>-<random>` with a protected, inheritable access list for the current user. The server fails closed if private setup or binding fails. There is no network listener. Forced process termination can leave files behind. Discovery skips dead processes. A reused process ID can leave a stale listing after a crash. A stale instance name never routes to a different game. Never reuse or remove a different process's directory.
- `derivean --mcp --headless` opens no window. Only an image request initializes video, a GPU device and the offscreen interface. A graphics failure leaves state queries available. Stop with Ctrl+C, SIGTERM on macOS or Ctrl+Break on Windows. Bare `--headless` fails before video initialization.

`tools/list` advertises two tools, both without arguments. Calls requiring a world return an explicit error and no readings.

- `game_get_state` reports `worldAvailable: false`, `headless` and `inspectorVisible`. In headless mode the last field selects the interface shown on capture.
- `game_screenshot` returns the absolute local PNG `path`, pixel `width` and `height`, and the submitted frame's `inspectorVisible`. Open the file before reading state. The private directory retains the last eight images until exit. A worker saves a temporary PNG and renames it before replying. Pixels stay local.

Windowed capture retains the submitted interface target and blits it to the write-only swapchain. A pending redraw or failed upload makes the capture unavailable until the next complete frame. Headless capture renders at 1440 × 900 on demand without interactive controls. The desktop uses the drawable size and window density to size RmlUi and convert pointer input. The [SDL3](credits.md#third-party-libraries--fonts) event queue preserves logical and drawable resize order. A command buffer with an acquired swapchain image must be submitted even on draw failure.

## HUD GPU uploads

RmlUi geometry and textures keep their source bytes until the frame containing their copy pass is submitted. The same command buffer can draw the copies after that pass. If staging fails, the HUD draws its resident resources and retries live pending uploads in a later frame. Failed geometry or glyph texture allocations also invalidate the capture. After a glyph allocation failure the HUD releases [RmlUi font resources](credits.md#third-party-libraries--fonts) so the failed callback is rebuilt on retry. Deferred releases keep resources referenced by that frame alive through submission or cancellation. Any retry drops the released resources and their source bytes. See the [SDL3 credits](credits.md#third-party-libraries--fonts) for the upload and release contracts.

## CPU simulation contract

Physical state belongs to C++ on the CPU. Seed only physical initial conditions. Derive observations, collisions and voxel appearance from the same confirmed state. Keep physics independent of the camera, loaded geometry and GPU layouts. A missing sample has no measured value. Verify replay, independent analytic expectations, controlled perturbations and mass and energy balances with physically justified tolerances. Record the source and validity range of each approximation and measure the actual workload before optimizing.

### Continuous physical state contract

Authoritative planetary physics in `@simulation` is governed by continuous physical state — material mass and composition, enthalpy and temperature, pressure and gravity, density and buoyancy, stress, strain rate, damage, velocities, fluxes, and time — rather than artificial activation switches.

- **Continuous authority across boundaries.** Keep continuous physical state authoritative across every subsystem boundary. Diagnostic labels, display enums, and historical milestones (such as `isContinentalCrustCell`, `magmaOceanLockupAgeYears`, geological eon labels, or display boundary categories) must remain read-only projections unless an explicit constitutive or topological contract justifies a regime transition and documents its physical basis.
- **Locality of physical laws.** Do not disable, reset, or toggle a local mechanical, thermal, or chemical process using a planetary global average or global evolutionary phase flag unless a derived global field enters the governing equations explicitly (such as Boussinesq $l = 0$ spherical-mean removal for convective buoyancy or global no-net-rotation rigid-plate projection).
- **Justified discrete physical regimes and numerical clamps.** Genuine discrete physical transitions, critical instabilities, phase changes, topological events (polarity selection, plate nucleation/merging), and conservation bounds are legitimate. Every discrete physical regime must document its physical cause, validity range, one-sided behavior across the boundary (including any hysteresis), and time-integration rule; every hard numerical clamp must document its numerical rationale and verify that its impact remains within declared tolerances.
- **Algorithmic guards and experimental switches.** Input validation, finiteness checks, atomic rejection and cancellation are legitimate. Set controlled experimental switches at initialization. Keep them fixed throughout the run. Only skip negligible fluxes after verifying equivalence to the continuous law within the declared tolerance.
- **No mechanical smoothing or aesthetic tuning.** Never replace a boolean with a `float` mechanically, interpolate mutually exclusive enums, insert arbitrary `smoothstep` transition widths, or tune constants to force Earth-like geography. Earth is an empirical reference, never a mandatory simulation outcome; every model change must be physically or numerically defensible and conservative.
- **Validation of physical transitions.** Validate new or modified physical transitions with independent tests appropriate to the regime: one-sided sweeps immediately below and above critical thresholds, local-state invariance under remote planetary perturbations, forward/reverse hysteresis checks, timestep and spatial-resolution sensitivity, and multi-seed long-term integration verifying conservation invariants without forcing identical geography.

### Compiled calculation graph

[`CompileGraph.hpp`](../@simulation/src/calculation-graph/fn/CompileGraph.hpp) exposes `derivean::simulation::graph`. A `Graph<Entries...>` is a C++ type. Constant evaluation checks every declaration before exposing `Graph::plan`. It holds the same immutable wiring for Deep Time and Day Time. Runtime areas, material points, work items, revisions, interval choices and scratch values stay outside the plan. The CPU and section targets supply the current graphs. No control calculation runs in the desktop.

#### Fields and operations

- `Field<name, quantity, scope, origin>` identifies a port. Use a unique field name throughout the graph, including private fields. The [quantity definition](../@simulation/src/calculation-graph/fn/Measure.hpp) fixes the unit, shape and C++ value type. A component has a key and kilograms. A mixture is a sequence of those components. Internal energy uses joules and momentum uses the [world vector](matter.md#committed-inventory) in kg·m/s. Point, volume, region and interval scopes are distinct.
- `Source<Input>` declares a committed input. Bind the real point or integrated volume values from one retained `@world` revision. The caller supplies the identity of the area and revision. The compiler checks the declared contracts and cannot verify runtime provenance.
- `Node<name, subgraph, function>` binds a free function. Each parameter is a const reference to a declared field. The function returns one field by value or a `std::tuple` of fields. Intermediate results are private to the producing subgraph until `Publish<Output>` permits access by another subgraph. Incoming ports are derived from the consuming signatures. Operations have no world writer, global field lookup or scheduling handle.
- `Request<name, Stock>` carries a source and recipient identity together with a `world::ComponentMass` in one proposal. `Balance<name, subgraph, function, Stock>` reads that stock and receives every matching request exactly once in signature order. A scalar `requestedMass` can report a sum as an intermediate. A proposed mass transfer requires both endpoints. Stock identity here is the declared field, so the caller must bind simultaneous claims on the same inventory to the same stock. Runtime endpoint validity, allocation, carried energy and momentum, and single accounting of accepted transfers belong to the joint calculation and commit.

#### Reading the plan

`plan.nodes` is in [topological order](credits.md#calculation-graph). Each level contains the entire independent ready set in name order. Keep the actual input dependencies when deciding what can run. Every `plan.inputs` entry indexes a node and a field. Entries are contiguous per node and follow the function parameters. Follow `plan.fields[index].producer` back to its node. A producer of `noIndex` denotes a committed input or a previous iteration value, distinguished by `origin`. The same field table exposes the unit, quantity, shape, scope, visibility and stock index. A balance node and each of its contributions refer to the same stock index.

[The execution layer](https://github.com/marek-hanzal/derivean/issues/467) can instantiate a typed call for each constant index in `[0, plan.nodes.size())`. For example, [the structural control](../@simulation/test/calculation-graph/GraphTests.cpp) binds the balance at index 3.

```cpp
using Calculation = Control::Operation<3>;
const auto [total, initial] = Calculation::calculate(stock, west, east);
constexpr auto destinations = Control::outputFields<3>;
```

Return element `k` belongs to `plan.fields[destinations[k]]`. This example returns field 7 followed by field 1. A single result has one destination. Both the function pointer and result order come from the bound declaration. `Control::evaluate<"combine">(...)` selects that same operation by compile-time name. The execution layer can specialize calls with `std::make_index_sequence` without maintaining a table of names or inspecting a runtime type registry.

#### Feedback and event positions

- `Iteration<Previous, Initial, Next>` yields three field indices in `plan.iterations`. Initialize the previous slot from the committed or derived initial field. A derived initial field contributes a dependency in the first pass. Only a later iteration can read the next result through the previous slot. Retain the same interval on repetition. Direct cycles within a pass fail compilation.
- `Wake<Change, recipient>` adds a change field index and a receiving subgraph name to `plan.wakes`. The field has quantity `change` and region scope. Its value carries the affected area and an `interval::IntervalPosition`. Bare `LocalCoordinate` values stay within one subgraph. A wake route conveys neither an input nor a step. Reuse it for each occurrence, including feedback into the source and arrivals in unvisited areas.
- Bind and transfer [dimensionless positions](intervals.md) on the runtime interval handles. Keep the original position for feedback and distinguish simultaneous occurrences by origin and area. Time assignment, wake delivery, iteration control, invalidation and atomic publication stay outside the graph compiler.

`diagnose<Entries...>()` returns the problem, node and field during translation. The `validGraph` constraint exposes those values in a failed instantiation. The rejection suite checks both the exact diagnostic and the absence of a usable plan. Run `mise run test-core` for the CPU contracts and `mise run test-sections` for the two-layer control. The latter follows the same plan back to both branches and the source fields beside the corresponding material section.

## Standalone reference calculations

The CPU tests supply explicit inputs to these calculations. Their reference Earth parameters, split clocks, labels and calendar dates have no authority over game state.

### Earth–Sun motion

The reference orbit supplies the Sun position in metres, Earth–Sun distance, axial tilt, solar irradiance and lunar geometry. At the generation boundary the calendar starts at the December solstice. We align that boundary to zero of the [La2004 time series](credits.md#planetary-astronomy-tidal-spin-evolution--insolation) to select modern orbital elements. This is a seasonal reference. Reference year 0000 has no correspondence to a particular historical year or eclipse.

- The IMCCE tables give orbital eccentricity, obliquity and heliocentric perihelion longitude relative to the moving equinox at intervals of 1,000 Julian years. `earthSolarOrbit` interpolates tilt and both components of the eccentricity vector using eight adjacent samples. This avoids angular wrap and keeps the perihelion contribution small as eccentricity approaches zero. The tables resolve climatic precession relative to the seasons.
- The model uses the nominal solution from 40 million years before the calendar boundary to 20 million years after it. Phase confidence declines within this interval, particularly for tilt and precession because of tidal uncertainty. Outside it the orbit retains the nearest supported elements. The orbit and planetary spin continue, with no phase reset. Holding the elements keeps the position continuous but drops their secular derivatives. Early tilt, apsides and seasonal contrast are scenario assumptions, with no claim to a reconstruction at 4.568 billion years.
- The semimajor axis is one astronomical unit. The period of mean longitude is a constant 365.2422 days. We invert Kepler geometry at the December solstice and advance mean longitude on the split clock. The local mean solar calendar uses that uniform progression. To compute the apparent annual motion, add half a turn to Earth's perihelion longitude, solve Kepler's equation, apply the true-minus-mean correction to the solar longitude and evaluate the radius. The Sun and Moon use the same obliquity and planetary spin at that instant. The approximations omit individual planetary perturbations, Earth’s monthly displacement about the Earth–Moon barycentre and light travel time. The nominal lunar tidal trajectory is independent of the La2004 series.
- Gough's secular model supplies the stellar reference flux at one astronomical unit. Short-term variability and the early pre-main-sequence phase are unresolved. Irradiance normal to the beam scales with inverse squared distance, applied once at Earth and independently at the Moon.

For a reproducible check, compare `solarOrbit` at the USNO event offsets from the December 2000 solstice using the independent [2001 distances](credits.md#planetary-astronomy-tidal-spin-evolution--insolation). The tolerances of 0.0001 AU (about 15,000 km) and 0.0003 rad in equinox declination (about an hour of seasonal motion) are engineering budgets for a mean ellipse. They allow for missing perturbations and the idealised phase anchor. To test sensitivity to the early assumption, hold the mean longitude, spin and stellar reference fixed and substitute the J2000 elements for the oldest row using `fixedSolarOrbit`. Compare the declination range (±obliquity) and the near/far irradiance ratio ((1 + eccentricity)/(1 − eccentricity))². This tests the effect of the chosen boundary values without assigning historical dates to individual seasons.

### Dry silicate at local pressure

The isolated dry peridotite relation takes specific energy $u$ in J/kg and pressure in the range 0–140 GPa. Temperature $T$ in K and melt mass fraction $f$ are derived together. At fixed pressure the equilibrium approximation is

$$u=cT+Lf,\qquad f=\operatorname{clamp}\left((T-T_s)/(T_l-T_s),0,1\right).$$

Use $c=1000$ J/(kg K) and $L=400000$ J/kg from the [magma ocean models](credits.md#silicate-thermodynamics). Assume constant specific volume across fusion. Then $\Delta u=\Delta h-p\Delta v=\Delta h$ at fixed pressure, the heat capacities coincide and the melt volume and mass fractions agree. Integrate from the common solid zero at 0 K. There is no pressure offset or conversion through potential temperature. Below $cT_s$ divide by $c$, above $cT_l+L$ subtract $L$ first. Between them interpolate both $T$ and $f$ linearly in energy. Heating and cooling follow the same curve. It neglects compressibility, changing heat capacities, kinetics, chemical segregation and vaporization. Values near 0 K and far above melting are mathematical continuations.

Use $P$ in GPa, natural logarithms and the [experimental constraints and fits](credits.md#silicate-thermodynamics). Temperatures in the following table are kelvin. Linear joins are model choices that keep both thresholds continuous with possible changes of slope.

| $P$ | Solidus $T_s$ | Liquidus $T_l$ |
| --- | --- | --- |
| 0–2.7 | $1393.81061+132.899012P-5.1404654P^2$ | $2014.497+37.743P-0.472P^2$ |
| 2.7–5 | Join previous endpoint to next start | Same quadratic |
| 5–22.5 | $1359.15-5.7P+390\ln P$ | Same quadratic |
| 22.5–36 | Join to 2800 | Join to 3850 |
| 36–61 | Join to 3050 | Join to 4200 |
| 61–140 | Line through (61, 3050) and (135, 4180) | Continue slope 14 K/GPa from 61 |

Use Hirschmann's full recommended coefficient column. The abstract and paragraph 39 differ from the table. Using Nikolaou A1 instead lowers the 2.7 GPa endpoint by 5.57 K. A direct switch to the logarithm there would raise it by 15.96 K. At 22.5 GPa a switch from Nikolaou A4 to A5 would raise the liquidus by about 228 K. The joins avoid both artificial steps. Above 61 GPa the liquidus is a secant extrapolation. The 135 GPa solidus anchor is itself an extrapolation by Fiquet et al.

**Independent checks and sensitivity.** Withhold the 112 GPa onset reported by Fiquet et al. The line gives 3828.8 K against 3910 K, about 81 K low, which can exaggerate deep melting. At 24.5 GPa the model interval is 2225–2533 °C. The separate Trønnes and Frost runs show solid at 2130 °C, incipient melt at 2230 °C and partial melting at 2270 and 2400 °C. Temperature gradients limit this comparison to phase classes. These checks do not establish exact fractions or calibrate heat capacity. At 61 GPa and 4 MJ/kg evaluate $f=(u-cT_s)/(c(T_l-T_s)+L)$. The nominal 0.613 becomes 0.875 or 0.387 with $c$ multiplied by 0.9 or 1.1, and 0.629 or 0.597 with the same changes to $L$ alone. These are perturbations for [the dry silicate approximation](https://github.com/marek-hanzal/derivean/issues/449), without statistical error bounds.

## Microdomains and zero-abbreviation naming

Two structural rules apply across every module without exception:

- **One responsibility per microdomain.** Place every unit of code under `src/<microdomain>/{schema,constant,fn,service}` (and matching domain directories under `@render/shader/`). Give each microdomain a single, narrow responsibility — even when it holds only one source file. Keep data in plain structs under `schema/` (one primary struct per header, one owner), physical/geometric numbers with explicit units under `constant/`, pure free functions under `fn/`, and classes under `service/` exclusively for real RAII/lifecycle/resource invariants (threads, GPU handles, third-party bindings). Never create catch-all `util`/`common`/`helpers` buckets. Examine any handwritten C++ or Slang file above 250 lines and split mixed responsibilities.
- **Zero abbreviations in code.** Always write full, explicit English words — with physical units where applicable — for every C++ type, struct, field, function, parameter, local variable, Slang symbol, and UI identifier (e.g., `temperatureKelvin`, `stepDeltaSeconds`, `minimumCoordinateZ`, `cellIndex`, `velocityMetersPerSecond`, `configuration`, `buffer`, `performanceBadge` — never `temp`, `dt`, `minZ`, `idx`, `pos`, `vel`, `cfg`, `buf`, `perf`, or unit shorthands like `Myr`/`kyr` in identifiers).
