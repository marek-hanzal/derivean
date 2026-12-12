# DeRivean world model

**Design reference · 12 December 2026.** The target is an independent `@world` with one [adaptive cubed-sphere grid](#grid-decision), material-first state, [coupled calculations at different resolutions](#coupled-calculations), headless execution and immediate in-game inspection. Number formats for materials, inventory storage layout and the numerical methods for each process remain open. [Architecture](architecture.md) describes the running game. [World authority](world-authority.md) is an archived GPU design.

**For a fresh session.** The [running spatial query](architecture.md#spatial-queries) covers the geometry portion of the [first acceptance case](#first-acceptance-case). The physical inventories still belong to `@simulation`. A virtual refinement transfers no matter. Persistent portions, local transactions and material evolution on this geometry remain open. Keep the scope on world data until it works. The user accepts regressions in unrelated features during the transition. Replace incompatible solvers, material partitions and geometry assumptions at their owners. Avoid maintaining a second world for compatibility. Preserve the CPU, [atomic tick](architecture.md#atomic-simulation-ticks), astronomy and inspection contracts.

## Authority and ownership

The world has one physical state at each confirmed instant. The same place, extent and version must yield consistent answers for simulation, digging, collision, inspection and rendering. One inventory owns each share of matter. A summary, map, cached voxel or solver work array cannot spend it again.

| Owner | Contract |
|---|---|
| `@world` | Owns spatial addresses, geometry, material state, contacts, inventories, provenance, significant events, queries and versioned changes. It can be built and queried without a solver, window, GPU or game loop. |
| `@simulation` | Creates the physical initial state, selects equations and numerical resolution, evolves coupled processes and supplies proposed changes. Owns integrator continuation data. Seed use ends in the formation history before year zero. The scenario spans approximately 4.568 billion Julian years. |
| `@engine` | Schedules work and supplies physical player actions. Gameplay, collision and terrain streaming use the confirmed world. Input and camera motion must remain responsive while the planet computes. |
| Game, inspector, MCP and command line | Use the same initialization, evolution and query functions. The renderer projects confirmed data. A read, a camera move or a page fault never advances physics. |

**Geometry at startup.** For a new planet, `@simulation` supplies the chosen resolution and physical extents from formation, including the radial domain needed for the gas envelope. Given explicit extents and partition parameters, `@world` alone builds and validates the topology, addresses and geometry without invoking a solver. `@simulation` then assigns the initial material state through that geometry. A geometry-only query requires no material assignment. Record the source of each extent and distinguish computational clearance from the extent occupied by matter.

Store enough physical state to change solver at a completed physical boundary. An exact restart inside an open interval additionally needs the matching continuation state, input cursor, time, numeric schema and versions of the geometry, material catalog and algorithms. A read-only snapshot may omit continuation if it declares that limitation.

## Space, matter and scale

Cover the full three-dimensional domain from the centre through the gas envelope, including voids and room for changes in surface elevation. Account for anything crossing the outer boundary. Core, mantle, crust, ocean and atmosphere are interpretations of local matter. A tube of gas inside rock and a rock above the surface obey the same storage rules as elsewhere. Material boundaries can move through cells.

Keep four choices independent.

1. **Addressable space.** Use planet-fixed locations and physical extents. A gameplay voxel currently spans 0.125 m. Give every region a stable address within its topology and deterministic boundary ownership. Use actual overlaps for finite volumes. A change of viewing origin must preserve identity.
2. **Stored detail.** The finest authoritative representation at a location may be a uniform region, a material distribution with explicit interfaces, or a finer partition. A query may evaluate that description without allocating children. Unresolved data, a genuine mixture, and empty space are three different answers.
3. **Calculation scale.** Each process may group volumes or request more detail as its error and the local state require. A hot front may need refinement from the first moment. A distant eruption can remain active after the player leaves. If a coarse update cannot be assigned physically to the underlying portions, solve more finely.
4. **Residency.** Stream blocks and their neighbours where useful. Preserve all independent information needed to reconstruct a block, including edits and active processes. Coupled global solves may require multiple coordinated passes. Memory pressure may slow simulated time. It must not choose physical results.

**Bottom-up queries.** Derive stocks by summing disjoint contributions or integrating their stored representations. Derive a mass fraction from summed masses and a volume fraction from occupied volumes. Compute temperatures from a stated material law and energy reference. Preserve extrema and conservative bounds for spatial searches so that a small hot pocket can survive pruning. A region can be refined in any location, including an empty one.

For example, one central band and two symmetric outer bands can have exactly the same material fractions and centroids. A probe at the centre encounters different matter. [Volume and centroid reconstruction](credits.md#world-model-design-references) constrains simple interfaces. Retain the additional geometry or finer records that distinguish these cases. Evaluate direct and nested queries from the same authoritative description. A deterministic guess from a mean cannot restore forgotten geometry. Coarsening computation can leave that geometry intact.

**A gameplay check for detail loss.** Take a one-metre cube of uniform material with 8 × 8 × 8 voxels indexed from zero. Remove the eight voxels at (3, 3, z) for z = 0 through 7. In a second copy, remove only z = 1 through 6 there, plus (3, 2, 3) and (3, 4, 4). Both retain 504 solid voxels, the same mass and the same centres of volume for both solid and void. Only the first has an open path through the cube. A face-neighbour query must still distinguish them after coarsening and reloading. A 64-byte occupancy mask suffices for this binary example. Real mixtures may need additional geometry.

Record significant events by physical time, affected region and material provenance. A query about a place and one about the matter that passed through it follow different histories. A historical state requires a saved state or replay from a checkpoint and the intervening inputs.

## Grid decision

**Use a single adaptive cubed sphere.** Six equiangular gnomonic panels extend through graded radial intervals and transition to a central cube. The cube is a coordinate block. Its boundary has no material significance. The same volume, face and inventory rules apply on both sides. The [full-sphere mesh and tree references](credits.md#world-model-design-references) support the geometry and connectivity separately. The [transport check](#transport-evidence) tested feasibility. Production accuracy and cost remain open.

Start with 42 × 42 cells per panel (10,584 across the surface). The coarser input alongside the seed uses 21 × 21 (2,646). Both use the same parent boundaries. Neither count specifies the number of depth samples. Subdivide a local panel volume into four horizontally, two in depth or both. Preserve the same spatial identity for equivalent cuts in either order. The central block uses local Cartesian directions where radial direction is undefined. A small underground change must not force refinement of an entire column.

Give each shared face or disjoint part of a face a unique identity and orientation. Compute one accepted transfer per part and apply it with opposite signs to its two neighbours. Check all panel seams, the eight three-panel corners, partial faces, the central transition, the origin and a moving material surface. Verify positive volumes, closure of oriented face areas and consistency of local and global queries. Resolve point ties deterministically. Contacts of zero area carry no finite face flux.

Keep the domain fixed in planet coordinates as the material surface moves. A 0.125 m gameplay cube has a metric extent and an orientation. A curved panel cell has a position-dependent shape. Resolve the cube's overlaps across block boundaries, independent of the player's moving tangent frame. The gameplay cube and the tree leaf may differ in size and shape.

**Replacement boundary.** Retire the Voronoi and Delaunay world grid at cutover, including its lookup, fixed neighbour tables, geometry-dependent pressure operator, map picking, overlays and resolution controls. Replace affected consumers directly or withdraw unavailable features until they use `@world`. Keep historical implementations in Git only. Exclude compatibility grids, shadow solvers and transfers between two world models. Preserve geometry-independent physical laws, astronomy, the atomic tick and the inspection contracts.

## Grid comparison

**Horizontal geometry measured on macOS arm64 at `6c66a934`.** Compute solid angles on a unit sphere. For each nested candidate compare the sum of child areas with the parent area. Counts below describe the comparison only.

| Construction | Coarse → fine cells | Largest / smallest fine area | Maximum relative area mismatch per parent (rounded up) |
|---|---:|---:|---:|
| Current Voronoi, 16 Lloyd passes per grid | 2,562 → 10,242 | 1.498 | Requires intersections |
| Freeze each coarse Voronoi polygon, join generator to arc midpoints to form five or six quadrilaterals | 2,562 → 15,360 | 1.319 | 1.41 × 10⁻¹⁴ |
| Divide each planar icosahedron edge into 11 equal parts, project triangles, bisect spherical edges | 2,420 → 9,680 | 1.805 | 7.22 × 10⁻¹⁵ |
| Six equiangular panels, 21 → 42 intervals per axis | 2,646 → 10,584 | 1.388 | 1.26 × 10⁻¹⁴ |

Clip each fine Voronoi polygon against the great-circle bisectors of candidate coarse cells. Count overlaps above 10⁻⁹ of the fine area. Exactly 2,562 fine cells meet one coarse cell, 3,780 meet two, 3,000 meet three and 900 meet four. The pieces recover each fine and coarse area within 6 × 10⁻¹⁴ relative error. Assigning each whole fine cell to its largest overlap would misplace 34.03% of the sphere by area, or 37.71% without relaxation. The game currently selects one resolution at initialization. This measures a hypothetical parent lookup. The existing triangle search tree supplies no such ownership.

**Trade-offs.** Fixed Voronoi roots and nested triangles allow geometric subdivision. Six panels give regular block addresses and a direct match to the six faces of the central block. [HEALPix and Yin–Yang](credits.md#world-model-design-references) would require handling non-geodesic cell boundaries or ownership in overlapping regions respectively. A Cartesian octree simplifies metric cube edits. For any grid, a 1.5 km thick shell at outer radius 6,709 km has the volume of about 251 million cubes of side 1.5 km. Independent depth refinement or sparse storage with internal profiles can avoid resolving the entire shell at that isotropic scale.

**Physics checks.** Validate against analytic fields and conservation laws. On the 42-interval panel the maximum departure from orthogonality at interior edges was 28.16° using angular cell midpoints. This angle describes geometry. A pressure operator must reconstruct the normal gradient using the actual face geometry. Even on a flat 2:1 interface normal to x, the field p = y gives a false normal gradient of ±1/3 if centre differences are divided by normal spacing (offset ±h/4, spacing 3h/4 for coarse width h). Check every subface before cancellation. Verify a resting hydrostatic column, a linear field and a transported tracer across refinement boundaries, panel corners and the central transition. Compare CPU time and memory at matched error.

**Voxel precision check.** Centre a 0.125 m tangent square at each of the 10,242 fine generators using the grid's east and north axes at radius 6,709 km. Project the vertices radially and sum two triangles along the northwest–southeast diagonal. For half-width divided by radius a, integrating the solid angle gives 4 atan(a² / √(1 + 2a²)). With Apple Clang 21 at `-O3` the current solid-angle helper reached 11.1% maximum relative error at this hypothetical scale. Replacing the numerator |A · (B × C)| with the equivalent |A · ((B − A) × (C − A))| reduced the maximum to 1.04 × 10⁻⁸. This tests cancellation in projected areas. Volume intersections need their own checks.

### Transport evidence

Using the initial radius for seed 42 (6,708,910 m, rounded), a passive Gaussian profile made one prescribed revolution in a 1.5 km shell through two opposite panel corners. The profile was exp(−d²/(2σ²)) with d the chord distance between unit directions and σ = 0.15. The exact solution preserves its shape. The [numerical method](credits.md#transport-check) used quadratic weighted least squares on two rings of neighbours, six-point Gauss–Legendre quadrature and a three-stage third-order Runge–Kutta update.

| Cells in the shell | Time steps per revolution | Final relative volume-weighted L₂ error in the profile |
|---|---:|---:|
| 10,584 | 608 | 11.79% |
| 10,584 | 1,216 | 11.75% |
| 20,052 with a fixed band refined along the known path | 1,224 | 2.33% |
| 42,336 | 1,224 | 2.08% |

The absolute relative change in total stock stayed below 10⁻¹³ at all eight sampled phases in each run. These are measurements of one smooth transport problem on macOS arm64. They give no error bound for deforming rock, dynamic refinement or geological time.

The separate 604,317-volume geometry check with horizontal and vertical refinement found 196 shared face parts where the projection of the displacement between volume centroids onto the oriented normal was zero or negative (minimum −3,217 m). Use actual face geometry and verify the reconstructed normal response. Taking the absolute value of the projected spacing cannot repair a two-point gradient.

Local evidence at revision `e520ad8c` lives under `.out/world-design/sphere-check/` outside Git. The driver was `bash run.sh` with the stored radii. The input digest from `shasum -a 256 *.cpp *.hpp radii.txt *.sh | shasum -a 256` was `cf91464c8ab5923fe4f73e3d4d6ac1520abcc88bfb0ac52663ccf7bdeb7ab773`. A fresh checkout contains only this summary.

## Coupled calculations

**Parallel physics means a common physical interval and a consistent result.** An estimate of motion can precede expensive calculations. Independent work may run concurrently. Dependencies determine which calculations must wait or repeat. Thread scheduling, tick frequency and the order in which jobs finish have no physical meaning.

### One space, several numerical views

`@world` records where matter is, its extent, composition, energy, momentum and any history needed for subsequent motion or reactions. A portion can move inside a cell. Crossing a cell boundary alone cannot mix it with its neighbours. Keep a coherent piece's internal geometry as it moves. For deforming interfaces, require enough detail to distinguish transport from physical mixing. The choice of geometric records, moving samples or a combination needs verification for each use.

`@simulation` may select different partitions of that same spatial hierarchy for each calculation. Start with a shared partition wherever possible. A calculation can group cells or subdivide them locally without changing ownership. Each view identifies its input version, physical interval, trial, geometry and units. Working arrays may be discarded when their inputs suffice to reproduce them. Retain anything that affects continuation.

| Calculation | Example of what it reads and returns |
|---|---|
| Material laws and chemistry | Use the actual interacting portions. Derive temperature, density and phase from their physical state. Return local reaction and energy changes. |
| Heat transport | Resolve gradients and contacts. Return energy exchanged across each contact, including heat transfer when matter is stationary. |
| Flow | Couple pressure and velocity. Evaluate normal mass transport through shared face parts. |
| Mechanics | Resolve stresses and contact geometry where needed. Return impulses, work, deformation and changes to contacts. |

Use actual overlaps to sum extensive quantities. Preserve separate portions when averaging would change their response, for example when only one is melting. Resolve vectors in a common planet-fixed frame. For every proposed change identify its affected portions and the physical rule that distributes it. If that rule needs missing detail, refine before applying it. Reading or rebuilding a view alone must leave every portion unchanged.

### Motion estimate and correction

For convection, moving material carries its composition, momentum and energy. Temperature and composition affect density and buoyancy. Pressure and the surrounding material influence where the displaced mass can go. The [numerical references](credits.md#coupled-calculations) motivate the following contract. They do not prescribe a flow law for molten rock.

1. **Start from one immutable physical boundary.** Gather forcing and external inputs for the interval. Use local properties, unresolved variation, contacts and sources as well as previous motion to identify where detail is needed. A cold start, zero mean flow or a coarse average can hide opposing currents or an instability.
2. **Estimate motion cheaply.** A coarse solve over the coupled domain may predict velocities, pressure and likely motion paths. Preserve the influence of connected surroundings and boundary conditions. The estimate can prioritize work and supply an initial guess. It cannot disable physics, spend inventory or advance time. Determine refinement from physical state, inputs and reproducible error estimates. Resource budgets can change task order and completion time only.
3. **Resolve the coupled response.** Evaluate dependent processes against the same trial state at matching physical times. Include effects beyond the initially predicted region. Recompute affected estimates if pressure, heating, phase, contact or composition changes the motion. Where feedback matters, correct the same interval until the coupled equations and transfer balances satisfy the process's documented accuracy criteria. Each trial replaces earlier proposals from that interval's starting state. Zero velocity alone cannot rule out conduction, reaction, loading or new motion.
4. **Account once.** Reconcile each [physical transfer](#numbers-and-physical-transfers) across all participating views. A moving portion and the face flux describing its passage count once. Carry its energy with it once, separately from conduction and mechanical work. When several fine faces or internal time intervals cover a coarse transfer, their disjoint contributions replace the coarse estimate. Feed corrections back into any affected balance before accepting the interval.
5. **Validate and advance privately.** Check local and global balances, nonnegative stocks, interface consistency and the effect of spatial and temporal error on the relevant observables. A small pressure residual alone says nothing about transport accuracy. On inadequate resolution or failed convergence, discard the trial and retry from the same boundary with more detail or a shorter internal interval as appropriate. Bound retries deterministically. On exhaustion reject the entire tick. Only a successful physical interval may feed the next internal interval.

Before coupling a new law, define its residuals, units, tolerances, refinement and retry criteria against an independent check. Include sensitive transitions such as melting or fracture. A global balance can hide a locally missed transition.

Adaptive refinement chooses where to resolve physical detail. Refine early enough to capture an approaching front and retain evidence of small features when grouping. Multigrid can accelerate a pressure solve by correcting errors on coarser levels. Those levels own no matter or time. Either technique can be used independently. Compare cost at matched error before adding either optimization.

### Checks for a coupled calculation

- **Surroundings affect motion.** Use a closed loop with a prescribed pressure rise Δp (Pa) and four identical links of linear resistance R (Pa·s/kg). Continuity gives one steady mass flow through every link. Balancing the pressure rise against all four drops gives Δp/(4R) kg/s. Doubling a remote link's resistance changes the flow everywhere to Δp/(5R) kg/s. This checks coupling only.
- **Motion can be hidden.** Start from rest with unequal temperatures across a conducting contact. Also prescribe equal opposing streams with different compositions across distinct face parts. Verify heat transfer at rest and constituent exchange at zero net mass flow. Repeat with coarse and fine views interchanged. A second correction must never move the material twice.
- **Accuracy has several observables.** Check equilibrium without spurious flow, then a controlled perturbation. Compare direct and staged solutions at matched resolution against an independent reference. Track profile shape, peak, position, interface width and mixing alongside local stocks. Check refinement before and during passage through a panel seam. Keep long evolution checks outside the fast tests.
- **Scheduling has no authority.** Repeat with different worker orders, an intermediate observation and a restart. Require the same later physical state and continuation on the same backend. Force failure after an internal interval and verify the previous published world, including pending transfers and history.

## Player changes from one voxel to a mountain range

Locality describes where the action touches the world. The amount may be large enough to change an entire region. Digging, carrying, placing, sliding and eroding all change the same material inventory. A player edit exists in `@world` even while that location has no loaded terrain mesh.

1. **Select by actual intersected volume.** Cut through the material geometry at the boundary. For a solid piece, preserve the internal arrangement of its constituents, cavities, damage and pore contents. Crushing or mixing requires an explicit physical change. Splitting a portion preserves the origin of its descendants.
2. **Move ownership with the matter.** A detached block, loose debris or carried stock has a physical holder and location between extraction and placement. Include it once in the world inventory. Re-encode local palette references by material identity. Carry composition, phase history, energy and momentum. Record the work and impulses of moving matter, including changes in gravitational potential and any external player input. Resolve occupied space at the destination by physical displacement, permitted mixing or rejection.
3. **Update both places.** The source loses support and may admit gas or water. The destination gains load and may obstruct a channel or displace existing material. Recompute the affected contacts, surface geometry, collision data, spatial summaries and map projections from the new version. Pressure, temperature and phase respond to actual local conditions. Keep evolving the consequences outside the view.
4. **Scale the representation.** Start sparse for isolated cuts. When edits become dense, compact them into owned blocks or explicit geometry. Reuse unchanged interiors where possible and split at intersections. Avoid an ever-growing replay list or expanding an entire mountain into gameplay voxels. Compaction must preserve the cavity, material placement and transfer history needed for future queries. Invalidate stale derived data at the source, destination and their affected neighbours.

One tick may span many blocks. Publish it atomically even if those blocks are processed separately. An action spanning multiple ticks has a valid intermediate physical state after each commit. Failed placement leaves the carried material with its previous owner.

**Scale check.** Move a heterogeneous ridge containing a distinct vein and a passage across a block and resolution boundary. Confirm the original gap, the location and orientation of the vein, and the passage in the moved piece before further deformation. Compare a rigid move in one batch and the equivalent grouped moves with identical physical inputs and no intervening evolution. After compaction, eviction and restart, verify local and regional stock changes, the global balance including carried stock, and the same before/after terrain and composition in the command line, MCP and map. Then allow collapse or flow to evolve from the changed geometry. This is a separate large acceptance case outside the fast tests.

## Extensible materials

**Separate physical constituents, material definitions and local portions.** Elements constrain inventories. Chemical species, phases, mineral proportions and structure distinguish states with the same elemental totals. A catalog entry can identify a named material, define a composition and reference applicable physical laws. An actual portion carries its own quantities and evolving state. A rock name can also be a derived classification. Do not book a rock's mass again under the minerals that make it up.

- Use stable, versioned identities in saves and transfers. Reordering the catalog cannot change existing meaning. Store the required definitions or pin their exact versions. On load, resolve them, perform an explicit migration or report the missing definition. Unknown matter cannot silently turn into vacuum.
- A cell can contain any number of distinct portions within available resources. Gas species may mix in one volume, water can fill pores and a solid vein can cross a cell. Store the spatial arrangement, contact or mixing state needed to distinguish them. Keep energy and momentum separate where the constituents have not equilibrated. Preserve irreversible damage, stress history or phase history when future behaviour depends on them.
- A block can use a [local palette](credits.md#world-model-design-references) of shared definitions. With a reserved empty code, 20 distinct entries need 5 bits, 51 need 6, 255 need 8 and 256 need 9. These are storage examples. Grow, repack or switch to direct references locally. A membership mask answers presence only. Store actual quantities and a variable-length range of contributions for mixtures. Migrate references through stable identities when crossing a block boundary.
- A new material using existing properties is a data change. A new physical law may need a new property and an equation. Neither requires widening every cell in the world. Check the transition at palette boundaries, a new material added to an old save, same composition with different structure, and a transfer between blocks whose local codes mean different things.
- Prefer contiguous fields for calculations. Shared compositions with a local multiplier can represent uniform regions. Use explicit constituents as mixing requires. Changing storage mode must preserve the state exactly under its declared numerical contract. Never deduplicate distinct compositions by an arbitrary rounding threshold.

## Numbers and physical transfers

**Recommendation for evaluation.** Use integers for addresses, identifiers and exact counts. Evaluate scaled integers for conserved material amounts. Keep local equations, geometry, pressure solves and thermodynamics in floating point where they require that range. [OpenMM's precision choices](credits.md#world-model-design-references) illustrate separating accumulation from force evaluation. DeRivean must establish its own units, tolerances and performance.

**Precision follows the operation.** Moving a voxel into a player's inventory changes the source and destination. The total mass of a closed world is unchanged. Record the transfer locally. For global gravity, use a derived mass distribution at the accuracy the calculation needs. A rounded regional total must never overwrite the underlying stocks. Verify conservation at transfer boundaries and track external sources and sinks separately.

| Quantity | Decision to validate |
|---|---|
| Location | Integer cell coordinates or a hierarchical path plus a local position. At a 6,709 km radius and 0.125 m spacing, a full diameter needs 27 bits per axis. A single 64-bit interleaved index cannot hold the full three-axis address. |
| Time | Keep a split representation. A candidate is whole seconds plus a bounded fraction with a documented rounding rule. 4,568,000,000 × 31,557,600 s is 144,155,116,800,000,000 s. Even an unsigned 64-bit count of 1/128 s units falls short. The external pulse carries a target, never a choice of internal step size. |
| Mass | Select units against the smallest consequential transfer, trace species and the largest stock at that scale. For unchanged homogeneous matter, transfers can share a composition and move a local amount. Separating a constituent requires its own amount. Prove a safe range for each local integer representation or widen exactly. |
| Energy and momentum | Give each quantity an independent range and precision budget, including signed changes and long cumulative fluxes. Keep small local increments separate from large baselines. Compare scaled accumulators with compensated floating-point sums. Declare the reference frame and its source terms. Account for kinetic energy when opposite momenta cancel. |

Specify conversion, tie breaking, sign, overflow, byte order and residuals for each persisted quantity. Widen intermediate products before division and check before publication. Never silently wrap, saturate or cast a large exact stock to a double to subtract a small transfer. Use a portable encoding on macOS arm64 and Windows x64. Benchmark before claiming speed. A 128-bit quantity per element doubles the dense storage of 64-bit values.

**One physical transfer.** Evaluate coupled fluxes from the same interval, resolve competing outgoing requests against available matter, and compute one accepted amount for both sides. Retain the composition, energy and momentum of each direction, even when net mass flow is zero. At a coarse face, sum the integrated transfers through its disjoint pieces once. [Berger and Colella](credits.md#planetary-geometry--numerical-methods) motivate the conservation check across resolutions.

Quantize only the accepted change. Debit and credit the same amount. Where storage scales differ, use a common exact transfer unit and retain any unmatched fine detail at the destination. Carry sub-quantum remainders with the correct component, direction and physical interface, including across restart and remeshing. A pending transfer remainder represents rounding information, never extra spendable matter. Revalidate availability before release. If a face disappears, transfer its history with a defined mapping or retain the detail. Keep coupled constituents consistent with chemical balances. A split must apportion indivisible units deterministically, preserve their sum and avoid repeatedly favouring one recipient.

**Arithmetic checks.** Sixteen equal quarter-unit increments have 32,768 ordered groupings. Truncating each group independently gives totals from zero to four. Carrying the exact remainder gives four in every grouping. This checks accounting only. Repeat with signed flows, scarce donors, competing outlets, a trace species, save and reload, a changed mesh and a halved quantum. Validate physical sensitivity separately from arithmetic conservation.

## Publication and observation

One admitted tick publishes the complete target or leaves the previous version intact. Include topology, inventories, pending transfers, event records, time and the associated solver continuation in this transaction. Numeric failure, cancellation, an unavailable dependency or a stale write cannot leak partial changes. Internal refinement decisions follow physical state at solver boundaries. Keep reduction order reproducible across worker schedules.

Reading a confirmed snapshot never schedules a tick or publishes a state. Advancing to a requested observation time is an explicit tick. If its target lies inside a physical interval, publish the state at the target and retain continuation from the same physical boundary. The intermediate target must not change later integration or refinement decisions.

For a live edit such as digging, `@engine` records the targeted world version and assigns the exact planetary split time at the start of the next unreserved tick. Never backdate a live input into a published or already reserved interval. Validate the target before applying the action. Record input order for deterministic tie breaking and resolve competing requests for the same stock jointly. Synchronize affected processes at that instant and invalidate incompatible predictions. A [manual jump](architecture.md#player-motion-and-pause) can leave the player's motion clock unchanged. Verify that a stale pre-jump edit is rejected and a fresh edit uses the new planetary instant.

**Every slice reaches the real planet in both interfaces.** A separate CPU command-line target calls the same production functions without starting SDL, rendering, MCP, a player or the game loop. Support a seed and initial resolution or a compatible checkpoint, exact absolute target times, regional probes and machine-readable balances. Report progress separately and identify the last confirmed state on failure. Long histories stay outside the fast tests. The existing game's `--mcp --headless` remains a separate integration path.

For each new spatial capability, expose its actual values in the game's existing Map layers and through MCP in that same change. The same confirmed snapshot must be available to the inspector. Use a matching run, revision, exact clock, location, depth, field and units for comparison. Across independent runs compare inputs and physical content, allowing different runtime identifiers. Verify the numeric probe and the visible map. Keep derived display data read-only. No second simulator or synthetic planet is needed.

## First acceptance case

Start with a **read-only spatial query on the real planet**. Select a location and radial extent, list adjacent volumes and the shared faces, and report actual volume, depth and resolution. A depth-selectable cell-volume layer on the globe, its probe, MCP and the command line must agree. Include both gas and metal regions in the topology. If a physical profile is unavailable, show the measured geometry and explicitly mark the missing material field. Add the required physics before claiming material coverage.

The decisive material check is then to extract one voxel-sized portion, cross a coarse–fine boundary, coarsen the calculation, unload, reload and locate it again. The donor loses it once and the recipient gains it once. Account locally for each constituent, energy, momentum and any external work. Verify the map and command-line result, repeat without intermediate observations and with reordered block loads, and interrupt the transfer before commit. The failed run must leave both sides and their history unchanged.

## Evidence from the earlier CPU run

Observed on macOS arm64 with the simulation library built for `eead6b01` on `codex/surface-cooling`, seed 42. This is a numerical reference, with no requirement to preserve that implementation.

- Calling `initializePlanet` and `advancePlanet` without the game loop reached 4 s directly and via 2 s. The selected fields agreed bit for bit across both paths within each grid, covering 2,280,038 values at 2,562 columns and 12,146,822 at 10,242 columns. These were short checks of the earlier library. These measurements predate the current standalone command and map layer.
- The previous upper silicate cells had a 32 kg spacing between adjacent binary64 total masses on the finer grid and 128 kg on the coarser one. A 0.125 m cube at the local reference density weighed about 4.615 kg. Direct subtraction from the total rounded back to the original value in every upper cell. Check the local debit even when a global relative tolerance passes.
- **Local scale check.** Using the top reference density and the initial elemental mass fractions of column 0 at 10,242 columns, a homogeneous 1 m³ sample weighs 2,362.96 kg. Binary64 spacing there is about 4.55 × 10⁻¹³ kg. The practical risk here is rounding each constituent independently. The 0.125 m cube contains about 0.238 mg of nitrogen, so rounding every voxel to whole milligrams loses all 121.84 mg in the cubic metre. Compare a bulk transfer with 512 individual transfers. Use the same composition until it changes, and retain any residual when a constituent separates. This is a calculation from simulated initial conditions, not a measured rock sample.
- The finer run held 327,744 portions with 25 nonzero elemental masses each. Reusing the original composition vector and the exact initialization multiplier reproduced all 8,193,600 masses at 0 and 4 s. The dense elemental field used 62.51 MiB. A single shared 200-byte vector plus a 4-byte index and 8-byte multiplier per portion would need 3.75 MiB before overhead. The latter is a storage estimate for this homogeneous state. Mixing, wider arithmetic, working sets and checkpoint memory need separate measurements.
