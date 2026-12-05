# Credits: landscape and erosion

Part of [Credits](../credits.md); the entry format is explained there. Erosion by ice is under [ice](ice.md), dunes under [aeolian](aeolian.md), the water balance that drives the rivers under [hydrology](hydrology.md).

### Shields 1936: the critical shear stress of a grain
Shields, A. (1936). *Anwendung der Ähnlichkeitsmechanik und der Turbulenzforschung auf die Geschiebebewegung*. Mitteilungen der Preußischen Versuchsanstalt für Wasserbau und Schiffbau, Heft 26, Berlin. English translation by W. P. Ott and J. C. van Uchelen, U.S. Soil Conservation Service (1936).
- **Model:** a grain moves once the dimensionless bed shear exceeds a critical value (0.045 used); the largest stone a stream moves on a bed of a given fall.
- **Used in:** `@simulation/src/ground/constant/Ground.hpp:24`, `@engine/src/water/fn/VoxelWaveField.cpp`, `@simulation/src/water/fn/WaterFlow.cpp`, `@simulation/src/sphere/fn/SphereErosion.cpp`; held in `.out/coast/mirror/src/coast/fn/Mouth.cpp:42`; `docs/simulation.md:44`.
- **Note:** the value 0.045 is a common reading of Shields' curve for gravel; which later fit it comes from is not stated ([gaps](../credits.md#gaps)).

### Hack 1957: stream length against drainage area
Hack, J. T. (1957). *Studies of Longitudinal Stream Profiles in Virginia and Maryland*. U.S. Geological Survey Professional Paper 294-B. doi:10.3133/pp294B
- **Model:** L = 1.4·A^0.6 (miles, square miles); the length of channel above a point that carries a given flow.
- **Used in:** `@simulation/src/ground/constant/Ground.hpp:27`; the flow-duration lag in [hydrology](hydrology.md).

### Budyko 1974: runoff from rain and warmth
See [hydrology](hydrology.md#budyko-1974-the-mean-water-balance); used by the landscape's `runoffOf` in `@simulation/src/landscape/fn/Forcing.hpp:51`.

### Barnes, Lehman and Mulla 2014: priority flood
Barnes, R., Lehman, C., Mulla, D. (2014). Priority-flood: an optimal depression-filling and watershed-labeling algorithm for digital elevation models. *Computers & Geosciences* 62, 117–127. doi:10.1016/j.cageo.2013.04.024
- **Model:** cells taken in rising order of water level from the open rim (Algorithm 2 with a FIFO pit queue for shortest-path depression breaching), so every depression fills to its spill point and drains continuously to its marine or endorheic-lake outlet without dropping discharge; the bucket queue of the integer case.
- **Used in:** `@simulation/src/landscape/fn/Flood.cpp:11`, `@simulation/src/landscape/fn/Drainage.cpp:58`, `@simulation/src/landscape/fn/TrunkFlow.hpp:19`, `@simulation/src/sphere/fn/SphereSea.cpp`, `@simulation/src/sphere/fn/SphereRivers.cpp`, `@simulation/src/sphere/fn/SphereLandformFlow.cpp`; `docs/simulation.md:71`.

### Barnes, Callaghan and Wickert 2020 — depression hierarchies

Barnes, R., Callaghan, K. L., Wickert, A. D. (2020). Computing water flow through complex landscapes – Part 2: Finding hierarchies in depressions and morphological segmentations. *Earth Surface Dynamics* 8, 431–445. doi:10.5194/esurf-8-431-2020

- **Model**. Local drainage assigns cells to depressions. Adjacent depressions connect through their lowest shared sill.
- **Used in** `@simulation/src/sphere/fn/SphereWaterBasins.cpp`. The solver uses these relationships on a closed spherical grid with stored liquid in each catchment.

### Barnes, Callaghan and Wickert 2021: Fill–Spill–Merge
Barnes, R., Callaghan, K. L., Wickert, A. D. (2021). Computing water flow through complex landscapes – Part 3: Fill–Spill–Merge: flow routing in depression hierarchies. *Earth Surface Dynamics* 9, 105–121. doi:10.5194/esurf-9-105-2021
- **Model:** a depression has its own storage and stage. It spills at its sill, and reservoirs merge once sufficient water connects them.
- **Used in** `@simulation/src/sphere/fn/SphereWaterBasins.cpp`, `SphereSea.cpp` and `SphereLake.cpp`. The [spherical surface contract](../simulation/sphere-surface.md#water-storage-and-routing) gives the closed-globe adaptation and the timing approximation for inland spills.

### Kruskal 1956: minimum spanning tree for depression merge hierarchies
Kruskal, J. B. (1956). On the shortest spanning subtree of a graph and the traveling salesman problem. *Proceedings of the American Mathematical Society* 7(1), 48–50. doi:10.1090/S0002-9939-1956-0078686-7
- **Model:** union-find over non-decreasing saddle edges builds the unique minimum spanning tree (binary merge tree) along which every lowest-sill spill and basin join occurs by the cut property.
- **Used in** `@simulation/src/sphere/fn/SphereWaterBasins.cpp` to construct the Barnes et al. (2020, 2021) Fill–Spill–Merge depression hierarchy without per-basin event heaps.

### Spherical stream power and sediment transport
Howard, A. D. (1994). A detachment-limited model of drainage basin evolution. *Water Resources Research* 30(7), 2261–2285. doi:10.1029/94WR00757

Whipple, K. X., Tucker, G. E. (1999). Dynamics of the stream-power river incision model: Implications for height limits of mountain ranges, landscape response timescales, and research needs. *Journal of Geophysical Research* 104(B8), 17661–17674. doi:10.1029/1999JB900120

Davy, P., Lague, D. (2009). Fluvial erosion/transport equation of landscape evolution models revisited. *Journal of Geophysical Research: Earth Surface* 114, F03007. doi:10.1029/2008JF001146

Stock, J. D., Montgomery, D. R. (1999). Geologic constraints on bedrock river incision using the stream power law. *Journal of Geophysical Research: Solid Earth* 104(B3), 4983–4993. doi:10.1029/98JB02139

Sklar, L. S., Dietrich, W. E. (2001). Sediment and rock strength controls on river incision into bedrock. *Geology* 29(12), 1087–1090. doi:10.1130/0091-7613(2001)029<1087:SARSCO>2.0.CO;2

Sklar, L. S., Dietrich, W. E. (2004). A mechanistic model for river incision into bedrock by saltating bed load. *Water Resources Research* 40(6), W06301. doi:10.1029/2003WR002496

Trenberth, K. E., Smith, L., Qian, T., Dai, A., Fasullo, J. (2007). Estimates of the global water budget and its annual cycle using observational and model data. *Journal of Hydrometeorology* 8(4), 758–769. doi:10.1175/JHM600.1

Wentworth, C. K. (1922). A scale of grade and class terms for clastic sediments. *The Journal of Geology* 30(5), 377–392. doi:10.1086/622910

Blum, M. D., Törnqvist, T. E. (2000). Fluvial responses to climate and sea-level change: a review and look forward. *Sedimentology* 47(s1), 2–48. doi:10.1046/j.1365-3091.2000.00008.x

Baldwin, J. A., Whipple, K. X., Tucker, G. E. (2003). Implications of the shear stress river incision model for the timescale of postorogenic decay of topography. *Journal of Geophysical Research: Solid Earth* 108(B3), 2158. doi:10.1029/2001JB000550

Ahnert, F. (1970). Functional relationships between denudation, relief, and uplift in large mid-latitude drainage basins. *American Journal of Science* 268(3), 243–263. doi:10.2475/ajs.268.3.243

Milliman, J. D., Syvitski, J. P. M. (1992). Geomorphic/tectonic control of sediment discharge to the ocean: The importance of small mountainous rivers. *The Journal of Geology* 100(5), 525–544. doi:10.1086/629606

Syvitski, J. P. M., Milliman, J. D. (2007). Geology, geography, and humans battle for dominance over the delivery of fluvial sediment to the coastal ocean. *The Journal of Geology* 115(1), 1–19. doi:10.1086/509246

van Rijn, L. C. (1984). Sediment transport, Part II: Suspended load transport. *Journal of Hydraulic Engineering* 110(11), 1613–1641. doi:10.1061/(ASCE)0733-9429(1984)110:11(1613)
- **Model:** stream-power bedrock incision $E = K A_{\text{eff}}^{m} S^{n}$ ($m = 0.45$, $n = 1.0$, Stock & Montgomery 1999 Table 2 $K_{\text{basalt}} = 0.70 \times 10^{-6}\text{ m}^{0.1}/\text{yr}$, Trenberth et al. 2007 ice-free mean continental runoff $\bar{r} = 0.30\text{ m/yr}$), lithologic abrasion ratios $K \propto \sigma_T^{-2}$ (Sklar & Dietrich 2001 Table 1 across granite 10 MPa, metamorphic 9.5 MPa, basalt 9.0 MPa, volcanic arc 8.5 MPa, sedimentary cover 5.5 MPa, marine mudstone 2.0 MPa), Airy isostatic rebound ($f_{\text{iso}} = 1 - \rho/\rho_a$), steady-state SPACE equilibrium active alluvial cover shielding (Shobe et al. 2017 Eqs. 2, 7–8; `FluvialCoverShieldingM = 100 m` macro-grid alluvial valley-fill thickness, Blum & Törnqvist 2000; cell-averaged `FluvialSettlingMPerYear = 1.85 m/yr` from Davy & Lague 2009 Table 1), and Ferguson & Church (2004) + Rouse (1937) / van Rijn (1984) §3 / Davy & Lague (2009) §4.1 depth-averaged suspended concentration ratio $d^*(P) = 1 / \left(\beta + \int_\beta^1 \left(\frac{1-\xi}{\xi}\frac{\beta}{1-\beta}\right)^P d\xi\right)$ at $\beta = z_a/h = 0.05$ ($1 \le d^* \le 20$) for Wentworth (1922) $1/32\text{ mm}$ medium silt over Manning bed shear velocity $u_* = \sqrt{g h S}$.
- **Used in:** `@simulation/src/hydrology/constant/Fluvial.hpp`, `@simulation/src/hydrology/fn/RiverSettling.cpp`, `@simulation/src/hydrology/fn/FluvialEntrainment.cpp`, and `@simulation/src/hydrology/fn/ErodeRivers.cpp`. The [spherical surface contract](../simulation/sphere-surface.md#erosion-and-isostasy) gives the game's coefficients and approximations.

### Shobe, Tucker and Barnhart 2017 — SPACE

Shobe, C. M., Tucker, G. E., Barnhart, K. R. (2017). The SPACE 1.0 model: a Landlab component for 2-D calculation of sediment transport, bedrock erosion, and landscape evolution. *Geoscientific Model Development* 10, 4577–4604. [DOI](https://doi.org/10.5194/gmd-10-4577-2017)

- **Model.** The thickness of mobile sediment controls bedrock exposure and entrainment of the cover. Deposition depends on transported concentration and settling velocity.
- **Used in** `@simulation/src/sphere/fn/SphereRivers.cpp` for Eqs. 7–8 and a constant-coefficient reach integration of Eqs. 3 and 11. `SphereLandformFlow.cpp` uses the same exposure law and cell-scale settling weights.

### Quinn et al. 1991 — downslope flow partition

Quinn, P., Beven, K., Chevallier, P., Planchon, O. (1991). The prediction of hillslope flow paths for distributed hydrological modelling using digital terrain models. *Hydrological Processes* 5(1), 59–79. [DOI](https://doi.org/10.1002/hyp.3360050106)

- **Model.** Effective contributing area follows multiple downslope paths, with the partition proportional to facing contour width and slope.
- **Used in** `@simulation/src/sphere/fn/SphereLandformFlow.cpp`. The almost equilateral mesh approximates facing widths as equal. Discharge in this solve weights the placement of rock and sediment.

### Palmer 1991: karst cave origin and climatic control
Palmer, A. N. (1991). Origin and morphology of limestone caves. *Geological Society of America Bulletin* 103(1), 1–21. doi:10.1130/0016-7606(1991)103<0001:OAMOLC>2.3.CO;2
- **Model:** dissolution caves in soluble carbonate rocks (limestone and chalk) require meteoric water recharge above local base level; humid climates develop extensive passages while hyper-arid regions dissolve minimal karst void space.
- **Used in:** `@simulation/src/sphere/fn/SphereQuery.cpp` (`stratifiedRock`).
- **Checked by:** `checkLithologyAndKarst` in `@simulation/test/SphereFirst.cpp`.

### Heimsath et al. 1997: lithologic soil production and cover thickness
Heimsath, A. M., Dietrich, W. E., Nishiizumi, K., Finkel, R. C. (1997). The soil production function and landscape equilibrium. *Nature* 388, 358–361. doi:10.1038/41056
- **Model:** soil and regolith cover thickness balances bedrock conversion against slope-driven erosion; resistant crystalline rocks (granite, gneiss, quartzite) maintain thinner scree/gravel mantles and bare rock at lower slopes than rapidly weathering argillaceous shales and mudstones.
- **Used in:** `@simulation/src/sphere/fn/SphereQuery.cpp` (`sampleSphereTerrain`).
- **Checked by:** `checkLithologyAndKarst` in `@simulation/test/SphereFirst.cpp`.

### Stream-power incision
`@simulation/src/landscape/fn/Process.hpp:50`, `@simulation/src/landscape/fn/Fluvial.cpp:50` and `@simulation/src/landscape/fn/Trunks.cpp:18` use stream-power incision with transport-length deposition and coefficients by rock (sandstone 3 × 10⁻⁶, gneiss 1 × 10⁻⁶ m^(1−2m)/yr). No paper is named for the law, the transport-length term or the coefficients ([gaps](../credits.md#gaps)).

The landscapes the relief is compared with are under [reference data](reference-data.md).

### Voxel support and granular relaxation

Livesley, R. K. (1978). Limit analysis of structures formed from rigid blocks. *International Journal for Numerical Methods in Engineering* 12(12), 1853–1871. [DOI](https://doi.org/10.1002/nme.1620121207)

- **Model:** `@engine/src/structure/fn/Collapse.cpp` uses the distinction between a verified bearing and a finite contact capacity. The voxel rule uses rigid face connectivity and columns of weak contacts, as specified in the [voxel solids contract](../simulation/voxel-solids.md).

Cundall, P. A., Strack, O. D. L. (1979). A discrete numerical model for granular assemblies. *Géotechnique* 29(1), 47–65. [DOI](https://doi.org/10.1680/geot.1979.29.1.47)

Matuttis, H. G., Luding, S., Herrmann, H. J. (2000). Discrete element simulations of dense packings and heaps made of spherical and non-spherical particles. *Powder Technology* 109(1–3), 278–292. [DOI](https://doi.org/10.1016/S0032-5910(99)00243-0)

- **Model:** downward bearing is required for stable deposition in `@engine/src/granular/fn/Sand.cpp`. Heap relaxation and the dependence of repose on the grain material motivate the stencil in `@engine/src/granular/fn/Slope.cpp`. The voxel model does not track inter-grain forces as a discrete element solver would.

Mirtich, B. (1996). Fast and accurate computation of polyhedral mass properties. *Journal of Graphics Tools* 1(2), 31–50. [DOI](https://doi.org/10.1080/10867651.1996.10487458)

Rouwe, J., et al. (2026). *Jolt Physics 5.7.0*, `OffsetCenterOfMassShape` and `EOverrideMassProperties`. [Jolt documentation](https://jrouwe.github.io/JoltPhysicsDocs/5.7.0/)

- **Model:** `@engine/src/physics/fn/DebrisMass.cpp` integrates the rigid-body mass moments directly over constant-density cubes. `@engine/src/physics/service/JoltRuntime.cpp` supplies those moments and offsets the shape's center of mass while retaining the geometry origin.

### Fredlund and Rahardjo 1993; Mitarai and Nori 2006; Warren and Wiscombe 1980: unsaturated granular moisture, capillary cohesion, and impure snow melt

Fredlund, D. G., Rahardjo, H. (1993). *Soil Mechanics for Unsaturated Soils*. John Wiley & Sons, New York. doi:10.1002/9780470172759

Mitarai, N., Nori, F. (2006). Wet granular materials. *Advances in Physics* 55(1–2), 1–45. doi:10.1080/00018730600626065

Warren, S. G., Wiscombe, W. J. (1980). A model for the spectral albedo of snow. II: Snow containing atmospheric aerosols. *Journal of the Atmospheric Sciences* 37(12), 2734–2745. doi:10.1175/1520-0469(1980)037<2734:AMFTSA>2.0.CO;2

- **Model:** unsaturated capillary liquid bridges strengthen damp sand against wind entrainment and raise its angle of repose while oversaturation softens soil/mud toward liquefaction; pore ice binds wet ground below freezing; dark soil/ash mixed into snow lowers albedo and accelerates solar thawing into wet mud.
- **Used in:** `@engine/src/granular/fn/LooseCover.cpp`, `@engine/src/voxel/fn/Cover.cpp`, `@engine/src/game/fn/Player.cpp`.

### Brune 1953 & Gill 1979: lake sediment trapping

Brune, G. M. (1953). Trap efficiency of reservoirs. *Transactions, American Geophysical Union* 34(3), 407–418. [DOI](https://doi.org/10.1029/TR034i003p00407)

Gill, M. A. (1979). Sedimentation and useful life of reservoirs. *Journal of Hydrology* 44(1–2), 89–95. [DOI](https://doi.org/10.1016/0022-1694(79)90148-3)

- **Model:** lake outlets trap incoming fluvial sediment according to the Gill (1979) analytical fit to Brune's (1953) median curve `E = tau / (0.012 + 1.02 * tau)` (`passFrac = (0.012 + 0.02 * tau) / (0.012 + 1.02 * tau)`) using total basin storage while passing fine washload; mesh-independent hydraulic unit discharge `q_ch = Q / W_c(Q)` (`W_c = 4 sqrt(Q_s)`, Leopold & Maddock 1953) drives stream power (Whipple & Tucker 1999 above, concavity `theta = 0.45`) and Manning depth rating curve.
- **Used in:** `@simulation/src/hydrology/fn/FluvialEntrainment.cpp`.

### Paola et al. 1992; Parker 2004: bankfull flood intermittency in fluvial sediment transport

Paola, C., Heller, P. L., Angevine, C. L. (1992). The large-scale dynamics of grain-size variation in alluvial basins, 1: Theory. *Basin Research* 4(2), 73–90. [DOI](https://doi.org/10.1111/j.1365-2117.1992.tb00145.x)

Parker, G. (2004). *1D Sediment Transport Morphodynamics with Applications to Rivers and Turbidity Currents* (Chapter 16: Flood intermittency). University of Illinois Urbana-Champaign. https://hydrolab.illinois.edu/people/parkerg/morphodynamics_e-book.htm

- **Model:** weights instantaneous bankfull Rouse/Ferguson–Church suspended-silt settling velocity (`channelEffectiveSettlingMYr`) by bankfull flood intermittency `BankfullFloodIntermittency = 0.005` (~1.8 days/yr of active bankfull transport), yielding physical mountain transport lengths (`L_s ~ 600–1600 km`, Davy & Lague 2009 §4.1) while retaining strong alluvial trapping on flat coastal deltas.
- **Used in:** `@simulation/src/hydrology/constant/Fluvial.hpp`, `@simulation/src/hydrology/fn/FluvialEntrainment.cpp`.

### Schmidt and Montgomery 1995; Carson and Kirkby 1972; Burbank et al. 1996: Culmann cohesive rock-wall stability and talus repose aprons

Schmidt, K. M., Montgomery, D. R. (1995). Limits to relief. *Science* 270(5236), 617–620. [DOI](https://doi.org/10.1126/science.270.5236.617)

Carson, M. A., Kirkby, M. J. (1972). *Hillslope Form and Process*. Cambridge University Press, Cambridge. ISBN 978-0-521-08234-1.

Burbank, D. W., Leland, J., Fielding, E., Anderson, R. S., Brozovic, N., Reid, M. R., Duncan, C. (1996). Bedrock incision, rock uplift and threshold hillslopes in the northwestern Himalayas. *Nature* 379(6565), 505–510. [DOI](https://doi.org/10.1038/379505a0)

- **Model:** Culmann cohesive wedge stability $H_c(\beta) = \frac{4 c}{\rho g} \frac{\sin\beta \cos\phi}{1 - \cos(\beta - \phi)}$ (reducing to $H_c = \frac{4 c \cos\phi}{\rho g (1 - \sin\phi)}$ for vertical rock walls) with lithology-dependent macro-scale rock-mass cohesion $c$, internal friction $\phi$, and density $\rho$; strong granite/quartzite/basalt holds sustained $> 60^\circ$ rock faces while weak shale and loose regolith collapse mass-conservingly into $32\text{--}38^\circ$ talus/scree repose aprons.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeStability.hpp`, `@simulation/src/geomorphology/fn/CascadeStability.cpp`.
- **Checked by:** `testCulmannRockStabilityAndScree` and `testCollisionalHighRangeA1` in `@simulation/test/CascadeReliefContracts.cpp`.

### Roering, Kirchner and Dietrich 1999: nonlinear hillslope creep on crystalline uplands

Roering, J. J., Kirchner, J. W., Dietrich, W. E. (1999). Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. *Water Resources Research* 35(3), 853–870. [DOI](https://doi.org/10.1029/1998WR900090)

- **Model:** nonlinear slope-dependent hillslope sediment flux $q_s = -D \nabla z / (1 - (|\nabla z|/S_c)^2)$ smoothing old worn crystalline uplands into convex summit swells and gentle $8\text{--}18^\circ$ slopes.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeRelief.cpp`.
- **Checked by:** `testOldCrystallineUplandB1B3` in `@simulation/test/CascadeReliefContracts.cpp`.

### Petit et al. 2009: normal-fault range fronts, triangular facets, and coalescing alluvial fans

Petit, C., Gunnell, Y., Gonga-Saholiariliva, N., Meyer, B., Séguinot, J. (2009). Faceted spurs at normal fault scarps: Insights from numerical modeling. *Journal of Geophysical Research: Solid Earth* 114(B5), B05403. [DOI](https://doi.org/10.1029/2008JB005955)

- **Model:** perpendicular mountain-front catchments spaced along straight normal-fault range fronts incise V-shaped canyons leaving triangular faceted spurs between canyon mouths and coalescing alluvial fans on the subsiding basin floor.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeRelief.cpp`.
- **Checked by:** `testFaultBlockRangeFrontA4` in `@simulation/test/CascadeReliefContracts.cpp`.

### Haviv et al. 2010: resistant caprock waterfalls and vertical knickpoints

Haviv, I., Enzel, Y., Whipple, K. X., Zilberman, E., Matmon, A., Stone, J., Fifield, K. L. (2010). Evolution of vertical knickpoints (waterfalls) with resistant caprock: Insights from numerical modeling. *Journal of Geophysical Research: Earth Surface* 115(F3), F03028. [DOI](https://doi.org/10.1029/2008JF001187)

- **Model:** differential fluvial incision across a resistant caprock-over-weak-shale lithologic contact pins sharp waterfall knickpoints at the resistant lip while undercutting the downstream weak-shale gorge without spurious debris spikes.
- **Used in:** `@simulation/src/geomorphology/fn/CascadePasses.cpp`, `@simulation/src/geomorphology/fn/CascadeRelief.cpp`.
- **Checked by:** `testCaprockOverShaleWaterfall` in `@simulation/test/CascadeReliefContracts.cpp`.
