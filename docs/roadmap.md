# DeRivean Simulation & World Roadmap

Master roadmap for evolving DeRivean from its material-first global planetary core (`0 → 12.2 Gyr`) into a fully coupled, multi-scale physical world: interactive planetary genesis, sub-55 km landforms and volcanism, natural caves and groundwater, live global-to-voxel weather and disaster materialization, and evolving skeletal flora.

> **Scope & ownership:** Cross-module architectural contract spanning `@simulation`, `@engine`, `@render`, `@audio`, and `@app`. Detailed physics and reference targets remain with their existing owners: [Architecture](architecture.md), [Spherical Surface](simulation/sphere-surface.md), [Reference Landscapes](reference-landscapes.md), and [Life Brief](handoff/brief/life.md).

---

## 1. Core Architectural Invariants

Every phase below must uphold six non-negotiable invariants:

1. **Two Temporal Regimes, One Shared Reality:**
   - **Deep-Time** advances geological, climatic, hydrological, and evolutionary state over fixed, deterministic committed steps (`1 yr` during rapid condensation up to `0.1–8 Myr` in mature eras; regional detail over the trailing multi-Myr window).
   - **Day-Time** advances live gameplay (seconds → years) on fixed step quanta (`WeatherStepSeconds`, `LavaTick`, `30 Hz` voxel water, `120 Hz` physics) anchored to the committed geological state.
2. **Exact Time & Order Determinism:**
   - Reaching age `T` via `0 → 500 Myr → 1 Gyr` must produce the exact same geological state as jumping directly `0 → 1 Gyr` or fast-forwarding through the same committed steps.
   - Regional/local terrain tiles are pure deterministic functions of `(seed, committedEpoch, tileKey)` derived top-down from parent global history plus an apron — never dependent on player travel or teleport order.
3. **Persist Physical State, Never Raw Voxels:**
   - Disk caches store versioned, compressed physical fields (`SpherePlanet` checkpoints + regional/local strata, volcanic piles, sediments, aquifers, runoff, biomass) — never raw voxel grids.
   - Voxels around the player are materialized deterministically on demand; disk persistence for gameplay edits stores only sparse player/live deltas.
4. **Physical Active-Set Gating (No Arbitrary Epoch Gates):**
   - Subsystems skip work based on actual physical state (`lithosphereM <= 0`, `surfaceWater <= 0`, `ice == 0`, `biomass == 0`, dry/bare masks) rather than hardcoded age thresholds.
5. **Global Fields → Local Voxel Materialization:**
   - Planetary-scale events (transoceanic tsunamis, distant supereruption ash/aerosol clouds, hurricanes/supercells, seismic/acoustic waves) propagate continuously on the global sphere as lightweight physical fields and materialize into authoritative voxel matter, water, thermal state, and forces when intersecting the player's active zone.
6. **Material-First Conservation:**
   - Every mountain face, volcanic cone, fissure, lava lake, waterfall, cave, and plant arises from simulated matter, conservation laws, and mechanical limits — zero painted noise or shader-only cheats.

---

## 2. Implementation Phases

Each phase is independently playable, verifiable against real Earth references, and establishes clean coupling seams for the next phase without requiring rewrites of earlier layers.

### Phase 0 — Global Planetary Core *(implemented on `main`)*
- Material-first planetary evolution (`0 → 12.2 Gyr`): coupled thermal/radiative/volatile ODE with explicit Fe–Ni core reservoir and dynamo, continuum viscoplastic mobile-lid tectonics (`LidMomentum` + `LidMultigrid` on `TectonicGrid`, `Standard` `PlanetaryGridSpec` `{5, 5, 7}`, ~223 km spacing, with `fineTectonic()` `{5, 6, 7}` ready once L6 SLOs are met), subduction, MASH/TTG crust differentiation, elastic flexure, abiotic carbon cycle, dynamic ice-albedo / Snowball bistability, Fill–Spill–Merge oceans/lakes, `SpectralAir` weather on `SynopticGrid`, and `landform::Landform` on `CatchmentGrid` (~55.8 km decoupled catchment mesh).

---

### Phase 1 — Deep-Time / Day-Time Backbone: Live Globe, Disk Checkpoints & Event Ledger *(implemented on `main`)*
*Goal: Replace static loading screens with interactive planetary genesis and establish deterministic disk-backed time travel.*

- **Live-Evolving Interactive 3D Globe (`@app`, `@render`, `@engine`):**
  - When starting a world or seeking a distant age, immediately open the interactive orbital globe (3D globe and 2:1 flat map projection, Player Map `M` vs Planet Inspector `I`, live planetary telemetry).
  - Publish throttled `GlobeMesh` updates from committed geological steps so the player watches magma oceans cool, oceans condense, continents assemble/rift, and mountain belts rise in real time.
  - Support **"Stop & Land Here"** (`PausedOnGlobe`) at any committed step, finishing the current step cleanly, running surface/atmosphere spin-up, and letting the player pick a landing site on the globe.
- **Versioned Disk Checkpoints (`@simulation`, `@app`):**
  - `CheckpointStore` + `planet::Checkpoint` store versioned, compressed `.drvc` physical snapshots keyed by `(seed, gridSpec, schemaVersion, physicsModelVersion, committedAge)`.
  - Seeking `500 Myr → 1 Gyr` or resuming across sessions continues directly from the nearest prior checkpoint with bit-identical history.
- **Global `EventLedger` (`@simulation`):**
  - Record major planetary shocks (supereruptions, Large Igneous Provinces, M8+ megathrust quakes, large impacts, extreme storms) with coordinates, time, energy, and emitted mass so both Deep-Time teleconnections and Day-Time tracking read one authoritative source.

---

### Phase 1.5 — Global Continental Structure: Hypsometry, Lowlands, Sub-Zero Basins & Mountain Belts
*Goal: Turn smooth high continental domes (`1.2–4.5 km`) into Earth-like continental architecture (coastal shelves, lowlands, dry sub-sea-level basins, sharp linear mountain belts, and rift valleys) before bridging into local terrain.*

- **Continental Freeboard, Lowlands & Shelves (`SphereColumnLoad`, `SphereCrust`, `SphereCrustTransport`, `SphereRivers`):**
  - Scope depleted `cratonKeel` formation to genuinely old/cold continental shields rather than saturating 100% of continental crust `>= 26 km`, align asthenospheric mantle density (`~3200 kg/m³`), and avoid double-counting retained unfoundered mafic basement beneath `FelsicDensity`.
  - Soften artificial cliff-sharpening at passive margins and account for Airy isostatic rebound (~7× rock-to-elevation ratio) plus cover shielding in coarse fluvial erosion so rivers bevel broad coastal plains (`0–300 m`) and shelves (`0 to -200 m`).
  - Add a `SpherePlanet` hypsometry & relief verification gate in `terra` targeting [Reference Landscapes](reference-landscapes.md) (*Earth as a whole*: `<200 m: ~29%`, `200–500 m: ~28%`, median land `~400–600 m`, plains/lowlands/plateaus/mountains mix, endorheic share).
- **Linear Mountain Belts, Continental Faulting & Foreland / Sub-Zero Basins (`SphereRheology`, `LidStrength`, `SphereSurface`, `SphereSubduction`):**
  - Enable brittle-plastic fault damage nucleation along hydrated continental margins, collision sutures, and extensional rifts (resolving the intact continental strength ceiling where `F_int >> driving force`) so shortening localizes into narrow cordilleras and collision belts rather than diffuse central domes.
  - Couple orogenic thrust loading as downward flexural load on adjacent foreland lithosphere with realistic weakened orogenic `Te` (`~15–25 km`), creating sharp linear ranges, deep foreland flexural moats, and dry sub-sea-level (`< 0 m`) rift/endorheic basins.
  - Surface `landform::Landform` (`CatchmentGrid`, ~55.8 km) valley networks on the globe/flat map (vertex-aligned 1:1 with `CatchmentGrid`'s `DetailGrid` at Nyquist half-spacing without sub-Nyquist aliasing, and avoiding hard-zeroing coastal/lake-margin landform relief).

---

### Phase 2 — The Sub-55 km Bridge: Multi-Scale Cascade, Strata, Landforms & Volcanism
*Goal: Close the resolution gap between the `~55 km` global detail sphere and `0.125 m` voxels — eliminating flat barycentric ground facets — with background E-core computation and disk caching.*

- **On-Demand Hierarchical Cascade (`@simulation`, `@engine`):**
  - Lazily simulate a deterministic 4-level cascade (`~1 km` Region → `~64 m` Local → `~4 m` Site → `0.25 m` Ground + volumetric `Form`) over the trailing geologically active window (e.g., last 10–30 Myr) around the landing/teleport zone, and wire it directly into `@engine`'s `Column` voxel generator and `FarCubes` horizon LODs.
  - Prioritize the player's immediate column on performance workers; precompute surrounding tiles on low-priority background threads (macOS `QOS_CLASS_BACKGROUND` / E-cores) and offload completed physical fields to disk cache.
  - Strict top-down mass, crust, and river discharge conservation against `SpherePlanet`; teleportation simply reprioritizes the background queue.
- **Stratigraphy, Rock Mass & Ore (`strata/`, `rockmass/`, `ore/`):**
  - Port layered sedimentary beds (sandstone, limestone, shale, chalk, marl), dipping strata (cuestas/hogbacks C2–C4), unconformities, plutons, tectonic joint sets (sandstone rock cities/arches C1, granite domes/tors B2–B3), and ore veins/pipes onto `SpherePlanet` crust/basin histories (expanding beyond `SphereTerrain`'s current 5 bedrock / 2 cover materials).
- **Mountains, Canyons, Waterfalls & Ground Micro-Relief (`landscape/`, `ground/`, `relief/`):**
  - Port and unify proven relief mechanics from `@simulation/src/landscape/`, `@simulation/src/ground/`, and `@simulation/src/relief/` (Culmann wedge rock stability, scree/talus repose, bedded rock strength contrasts, `0.25 m` clasts/boulders, step-pool mountain cascades, frost-sorted circles/solifluction lobes, and volumetric overhangs/ledges/arches) targeting [Reference Landscapes](reference-landscapes.md) A1–C6, K.
  - **Natural waterfalls** emerge directly from resistant-over-weak rock strata (caprock undercutting) and hanging glacial tributary valleys.
- **Coasts, Drylands & Glacial Landscapes (`coast/`, `aeolian/`, `icesheet/`):**
  - **Coasts & Beaches:** wave-cut cliffs and shore platforms, longshore drift, sorted gravel/sand beaches, spits, barrier islands, and lagoons (G3–H2).
  - **Drylands & Closed Basins:** sand seas/ergs, Werner slab dunes, loess plateaus, stone pavement/hamada, and evaporite salt pans/playas in sub-zero endorheic basins (I1–J1).
  - **Glacial Landforms:** alpine U-troughs, cirques, arêtes, and continental ice-sheet fjords, moraines, eskers, and outwash plains (F1–F4).
- **Deep-Time Volcanism, Fissures & Lava Lakes (`volcanic/`):**
  - Port and extend `@simulation/src/volcanic/` onto `SpherePlanet`'s `volcanicFeed` and tectonic stress fields (replacing the fixed 24-vent cap in `GeoSites.cpp` with regionally resolved centres and epochs):
    - **Subduction arcs:** chains of concave stratovolcanoes (`1–3 km`), summit/collapse calderas (`2–20 km`), lava domes, pyroclastic aprons, and eroded volcanic necks from older epochs.
    - **Extensional rifts & shield flanks:** **lava fissures** (linear multi-cell vent segments oriented perpendicular to extensional stress) evolving from curtain-of-fire eruptions into rows of spatter/cinder cones and flood-basalt plateaus.
    - **Hotspots & depressions:** broad shield volcanoes (`2–10°`), **ponded lava lakes** (slow-cooling thick sheets beneath insulating crusts yielding columnar basalt when incised), and **persistent convective lava lakes** in open low-viscosity basaltic craters feeding `@engine`'s 1/16 thermal `ViscousLava`.

---

### Phase 3 — Subsurface Hydrology, Springs, Caves & Coarse Reactive Interventions
*Goal: Make rivers arise from physical catchments + groundwater, generate natural underground voids without procedural noise, and feed persistent player terrain edits back into coarse simulation.*

- **Groundwater & Springs:**
  - Connect `@simulation/src/groundwater/` and `@simulation/src/ground/fn/Springs.cpp` onto the Phase 2 regional/local strata and topography.
  - Model infiltration, multi-storey aquifers, contact springs, karst risings, geothermal fault/volcanic hot springs (depositing travertine/sinter), and persistent baseflow feeding surface streams.
- **Physical Caves (Zero Noise Carvers):**
  - **Karst caves:** dissolution conduits along tectonic joints in carbonate strata (limestone/chalk), sinking streams, dolines, multi-level passages, and daylight openings into voxels.
  - **Volcanic caves:** **lava tubes** formed where basaltic flow cores drain beneath solidified roofs, plus drained vent conduits and gas blisters from Phase 2 emplacement.
  - **Coastal & glacial voids:** wave-cut sea caves along fractured cliffs (`SeaVoid`) and subglacial meltwater tunnels beneath active ice.
- **Coarse Reactive World & Player Interventions (`intervention/`, `hydrology/`):**
  - Wire `@engine`'s `Edits` / `takeEdits` journal back into `@simulation` so persistent player excavations (dug channels, dams, breached basin rims, or straits into dry sub-zero basins / Zanclean floods) propagate into coarse drainage, lake/sea levels, and calendar time jumps prior to Phase 5 ecology.

---

### Phase 4 — Live Day-Time Coupling: Global Events & Weather into Voxel Matter
*Goal: Turn planetary-scale events and live weather into tangible, material-first forces inside the player's voxel bubble.*

- **Global Event Materialization (`@simulation`, `@engine`):**
  - **Tsunamis:** couple global `Tsunami` oceanic wave fronts (`10,000+ km` propagation) as coastal boundary forcing driving authoritative 1/16 voxel water run-up, inundation, and sand/gravel scour.
  - **Far-Field Volcanic Plumes:** couple global `VolcanicAsh` transport from distant eruptions into local sky optics, solar dimming, and real voxel/1/16 ash-fall deposition (later reworked by rain and wind).
  - **Acoustic & Seismic Waves:** propagate pressure and ground waves at physical speeds into audio, camera/structural response, and slope destabilization.
- **Storm & Surface Coupling (`SpectralAir` + `StormSystems` → `@engine`):**
  - Expose a unified atmospheric forcing interface `(wind, precip rain/snow/hail, pressure, temperature, humidity, lightning, irradiance)` at every point.
  - **Hurricanes & Cyclones:** inverse-barometer + wind-driven storm surge and coastal waves.
  - **Heavy Rain & Pore Moisture:** flash-flood runoff in local channels; pore-water saturation lowering slope cohesion to trigger **landslides** and volcanic **lahars**.
  - **Surface Wind:** saltation and drift of loose sand, snow, dust, and fresh ash across dunes and ridges.
  - **Lightning:** physical strike generation from convective supercells (ready to ignite dry fuel in Phase 5).

---

### Phase 5 — Evolving Flora, Invisible Fauna Guilds & Skeletal Plants in Wind
*Goal: Populate the bare physical world with co-evolving life that shapes the terrain and responds mechanically to weather (building on [Life Brief](handoff/brief/life.md)).*

#### 5a — Deep-Time Ecology, Nutrients & Invisible Fauna
- **4-Resource Physical Economy:**
  1. **Light** (vertical canopy shading driving understory vs. pioneer competition),
  2. **Soil/pore water** (shallow vs. deep root trade-offs),
  3. **Mineral nutrients (`P/K/Ca` stock)** released by rock weathering and **volcanic ash/basalt** (making volcanic slopes and river deltas naturally fertile),
  4. **Nitrogen & organic carbon (humus)** cycled through litterfall and decomposition.
- **Physics-Bounded Plant Genomes:**
  - Continuous trait vectors (height, wood density/modulus, leaf area/thickness, root depth, branching geometry, phenology, drought/frost/shade tolerance, dispersal mode) bounded by hydraulic, structural, and energy trade-offs so lineages naturally converge on plausible trees, shrubs, grasses, succulents, and mosses — with continental endemism via plate tectonics.
- **Invisible Fauna as Ecological Services (Guilds):**
  - Biomass fields for **pollinators**, **seed dispersers**, **decomposers**, and **herbivores/pests** — delivering full ecological feedback (coevolution, nutrient cycling, outbreaks, forest soundscape hooks in `@audio`) without rendering individual animals.
- **Terrain Feedback:** root cohesion stabilizes slopes and shifts braided rivers toward meandering channels; vegetation alters albedo, evapotranspiration, soil depth, and global $\text{O}_2/\text{CO}_2$.

#### 5b — Procedural Skeletal Plants & Mechanical Wind
- **Hierarchical Bone Skeletons:**
  - Deterministically generate branch graphs ("bones": root collar → trunk → primary limbs → twigs + foliage clusters) from each individual's genome and age, skinned with voxel / `1/16` micro-voxel clusters to preserve DeRivean's voxel aesthetic.
  - Each bone carries real mechanical properties from its genome: radius $r$, length $L$, elastic modulus $E$ (bending stiffness $EI \propto E r^4$), and fracture strength $\sigma_{\max}$.
- **Real-Time Bending & Structural Failure:**
  - **Normal wind (GPU):** vertex-level cantilever deflection driven directly by `SpectralAir` wind vectors and each bone's physical $EI$ — massive trunks barely sway while slender trees bend and grasses flatten.
  - **Fracture & Uprooting (CPU/Jolt on demand):** when wind gusts, volcanic blast waves, wet snow loads, bank erosion under roots, or player cuts push $\sigma > \sigma_{\max}$, only the failing branch or tree detaches into a dynamic Jolt body, falls, and becomes decaying deadwood.

#### 5c — Live Day-Time Ecosystem Dynamics
- **Succession & Seasons:** seasonal phenology, pioneer colonization of fresh lava flows, ash blankets, and landslide scars.
- **Natural Wildfires:** lightning strikes from Phase 4 supercells ignite dry biomass/deadwood → fire spreads by wind and fuel moisture → emits smoke into `SpectralAir`, leaves nutrient-rich ash, and temporarily exposes slopes to post-fire erosion.
