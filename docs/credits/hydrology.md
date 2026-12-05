# Credits: hydrology and groundwater

Part of [Credits](../credits.md); the entry format is explained there. River sediment transport at a mouth is under [coasts](coasts.md); measured lakes the evaporation is checked against are under [reference data](reference-data.md).

## Evaporation and the water balance

The shared evaporation (`hydrology/fn/Evaporation.cpp`) is held in a patch and not yet in the tree: `.out/groundwater/evap/patched/@simulation/src/hydrology/fn/Evaporation.cpp`, described in `docs/handoff/groundwater.md:124`. Line numbers in this section are in that patched file.

### Allen et al. 1998 (FAO-56): net radiation and vapour pressure
Allen, R. G., Pereira, L. S., Raes, D., Smith, M. (1998). *Crop evapotranspiration: guidelines for computing crop water requirements*. FAO Irrigation and Drainage Paper 56. FAO, Rome. ISBN 92-5-104219-5. https://www.fao.org/3/X0490E/X0490E00.htm
- **Model:** net radiation from top-of-atmosphere sunshine, the Ångström–Prescott fraction and the net longwave (eq. 39); saturation vapour pressure (eq. 11); the psychrometric constant with height (eq. 7, probed, not written).
- **Used in:** `Evaporation.cpp:10`, `:39` (held); `docs/handoff/groundwater.md:50`, `:124`.
- **Approximations:** γ at sea level for every caller. The hand-over says a lake at 3.8 km then evaporates about 22 % short (`docs/handoff/groundwater.md:124`), the patched code says a lake at 3 km about a third short (`Evaporation.cpp:24`); one of them is wrong ([gaps](../credits.md#gaps)).

### North 1975: annual sunshine by latitude
North, G. R. (1975). Analytical solution to a simple climate model with diffusive heat transport. *Journal of the Atmospheric Sciences* 32(7), 1301–1307. doi:10.1175/1520-0469(1975)032<1301:ASTASC>2.0.CO;2
- **Model:** annual-mean insolation at the top of the atmosphere as the second Legendre term in the sine of latitude, coefficient 0.482.
- **Used in:** `Evaporation.cpp:11` (held).
- **Note:** North's "Theory of energy-balance climate models" (J. Atmos. Sci. 32(11), 1975) 32(11), 2033–2043, carries the same form; the code does not say which of the two (unverified which).

### Ångström 1924 and Prescott 1940: sunshine reaching the ground
Ångström, A. (1924). Solar and terrestrial radiation. *Quarterly Journal of the Royal Meteorological Society* 50(210), 121–126. doi:10.1002/qj.49705021008

Prescott, J. A. (1940). Evaporation from a water surface in relation to solar radiation. *Transactions of the Royal Society of South Australia* 64. (unverified: issue and pages)
- **Model:** the share of top-of-atmosphere radiation reaching the ground as a + b × sunshine fraction (a 0.25, b 0.5).
- **Used in:** `Evaporation.cpp:11`, `:18` (held).

### Priestley and Taylor 1972: evaporation of wet ground and open water
Priestley, C. H. B., Taylor, R. J. (1972). On the assessment of surface heat flux and evaporation using large-scale parameters. *Monthly Weather Review* 100(2), 81–92. doi:10.1175/1520-0493(1972)100<0081:OTAOSH>2.3.CO;2
- **Model:** equilibrium evaporation times α = 1.26 for wet land and large lakes.
- **Used in:** `Evaporation.cpp:25`, `:72` (held); `docs/handoff/groundwater.md:124`.

### Fu 1981 and Zhang et al. 2004: land evaporation against rain and demand
Fu, B. P. (1981). On the calculation of the evaporation from land surface. *Scientia Atmospherica Sinica* 5(1), 23 (in Chinese). (unverified: end page and English title)

Zhang, L., Hickel, K., Dawes, W. R., et al. (2004). A rational function approach for estimating mean annual evapotranspiration. *Water Resources Research* 40(2). doi:10.1029/2003WR002710
- **Model:** E = P + PET − (P^ω + PET^ω)^(1/ω), tending to P in dry and to PET in wet country; ω = 2.6 from Zhang's global fit.
- **Used in:** `Evaporation.cpp:28`, `:75` (held); `docs/handoff/groundwater.md:56`, `:124`.

### Bouchet 1963 and Morton 1983: the complementary relationship
Bouchet, R. J. (1963). Évapotranspiration réelle et potentielle, signification climatique. *IAHS Publication* 62, 134–142. (pages from citing papers; original not seen)

Morton, F. I. (1983). Operational estimates of areal evapotranspiration and their significance to the science and practice of hydrology. *Journal of Hydrology* 66(1–4), 1–76. doi:10.1016/0022-1694(83)90177-4
- **Model:** a lake in dry country takes part of the gap between the wet rate and the land's, because the air the dry land heats and dries passes over it; share 0.2, calibrated on Lake Mead and Lake Nasser.
- **Used in:** `Evaporation.cpp:31` (held); `docs/handoff/groundwater.md:124`.
- **Approximations:** asymmetric share instead of the symmetric relationship (k = 1 gives 4.1 m/yr at Nasser, rejected).

### Budyko 1974; Peixoto and Oort 1992: the mean water balance
Budyko, M. I. (1974). *Climate and Life*. International Geophysics Series 18. Academic Press, New York. ISBN 0-12-139450-6.

Peixoto, J. P., and Oort, A. H. (1992). *Physics of Climate*. American Institute of Physics, New York. ISBN 0-88318-711-6.
- **Global closure:** steady annual land runoff cannot exceed available open-water potential evaporation across unfrozen marine and freshwater surfaces (`SphereClimate.cpp`).
- **Model:** how much rain is left after evaporation from the ratio of demand to rain.
- **Used in:** `@simulation/src/landscape/fn/Forcing.hpp:51` (cited by name; the closed form there is the code's own); `docs/handoff/groundwater.md:123`.

## Flow, routing and ground water

### Manning 1891; Dalrymple and Benson 1967: friction and slope-area open-channel flow
Manning, R. (1891). On the flow of water in open channels and pipes. *Transactions of the Institution of Civil Engineers of Ireland* 20, 161–207.

Dalrymple, T., and Benson, M. A. (1967). Measurement of peak discharge by the slope-area method. *U.S. Geological Survey Techniques of Water-Resources Investigations*, Book 3, Chapter A2, 12 pp. doi:10.3133/twri03A2
- **Model:** depth-averaged open-channel flow speed against friction slope, hydraulic radius $R_h = A / P$, and bed roughness $n = 0.035$ for natural gravel/cobble channels; asymmetric triangular cross-sections invert $Q = (1/n)\,A\,R_h^{2/3}\,S^{1/2}$ for bankfull-clamped depth and speed.
- **Used in:** `@simulation/src/hydrology/constant/Water.hpp:9`, `@simulation/src/hydrology/fn/Surge.cpp:21`, `@simulation/src/sphere/fn/RiverSection.cpp:25`, `@simulation/src/sphere/fn/SphereRiverWater.cpp:157`, `@simulation/src/sphere/fn/SphereChannelFlow.cpp`, `@simulation/src/sphere/fn/SphereChannelEvolution.cpp`.
- **Checked by:** `testSphereRiverWater` in `@simulation/test/SphereRiverWater.cpp` (exact asymmetric wetted-perimeter inversion, bankfull clamping, affine prism volume integral, and incised subgrid channel routing).

### Leopold and Maddock 1953: downstream channel width
Leopold, L. B., and Maddock, T., Jr. (1953). *The Hydraulic Geometry of Stream Channels and Some Physiographic Implications*. U.S. Geological Survey Professional Paper 252. [doi:10.3133/pp252](https://doi.org/10.3133/pp252)
- **Model:** downstream hydraulic channel width scaling as $W_c = c\,Q^{0.5}$ (Eq. 1, pp. 13–16), unified across regional fluvial routing and persistent subgrid channel cuts with $c = 4.0\text{ m}/(\text{m}^3/\text{s})^{0.5}$ (`FluvialChannelWidthCoeff`).
- **Used in:** `@simulation/src/sphere/constant/Fluvial.hpp`, `@simulation/src/sphere/fn/SphereRivers.cpp`, `@simulation/src/sphere/fn/SphereChannelEvolution.cpp` (`sphereChannelWidth`).
- **Checked by:** `testSphereRiverWater` in `@simulation/test/SphereRiverWater.cpp`.

### Darcy 1856: seepage through porous ground
Darcy, H. (1856). *Les fontaines publiques de la ville de Dijon*. Victor Dalmont, Paris. (Note D, the sand-column experiments)
- **Model:** seepage through a gravel barrier proportional to head gradient; named as a secondary, not modelled, outflow.
- **Used in:** `docs/handoff/coast.md:186` (reasoning only, no code).

### Bellman 1958; Ford 1956: relaxed shortest paths
Bellman, R. (1958). On a routing problem. *Quarterly of Applied Mathematics* 16(1), 87–90. doi:10.1090/qam/102435
Ford, L. R., Jr. (1956). *Network flow theory*. RAND Corporation, Paper P-923, Santa Monica.
- **Model:** the stand of each ground-water storey as a least envelope from its outlets, relaxed by synchronous sweeps over every cell's eight neighbours as Bellman–Ford relaxes paths, so a sweep carries an outlet's stand one cell farther (the lower storey takes the stand of the drain it rises least from and every stand is clamped to floor and ground, so it is not a plain shortest path). A cell none of whose neighbours changed in a sweep keeps its value in the next, and the sweeps end early once one changes nothing; both give the values of the full count to the bit.
- **Used in:** `@simulation/src/groundwater/fn/Levels.cpp:75` (`spreadLevels`).
- **Limits:** the sweeps stop at `LevelSweeps` = 36 on purpose, so that every tile computes its shared cells alike (`@simulation/src/groundwater/constant/Hydraulics.hpp`); a cell farther than that from any outlet holds no converged stand.

### Dijkstra 1959: label-setting search
Dijkstra, E. W. (1959). A note on two problems in connexion with graphs. *Numerische Mathematik* 1, 269–271. doi:10.1007/BF01386390
- **Model:** the head of the regional ground water, spread from its outlets so that every cell is settled once, at its least head; cells are settled in order of rising head, which is also the order, read backwards, in which the regional flow sums what each way down carries.
- **Used in:** `@simulation/src/groundwater/fn/Regional.cpp:131` (`solveRegional`).

### Torricelli 1644; Kirchhoff 1869; Lienhard and Lienhard 1984: flow through a strait's throat
Torricelli, E. (1644). *Opera geometrica*. Florentiae: typis Amatoris Massae & Laurentii de Landis. https://archive.org/details/operageometrica00torr (the section *De motu gravium naturaliter descendentium* and its appendix on the motion of water; the page of the efflux statement not checked)

Kirchhoff, G. (1869). Zur Theorie freier Flüssigkeitsstrahlen. *Journal für die reine und angewandte Mathematik* 70, 289–298. doi:10.1515/crll.1869.70.289 (the value 0.611 is the standard result of this theory, not read from the paper)

Lienhard (V), J. H., Lienhard (IV), J. H. (1984). Velocity coefficients for free jets from sharp-edged orifices. *Journal of Fluids Engineering* 106(1), 13–17. doi:10.1115/1.3242391
- **Model:** water leaves an opening at √(2gH) under the head H over it (Torricelli); the jet of a sharp-edged opening contracts to π/(π+2) ≈ 0.61 of its area (Kirchhoff, free streamlines); the velocity coefficient of such jets is close to 1 (Lienhard and Lienhard), so the discharge coefficient is the contraction, C = 0.6. A strait passes Q = C·A·√(2gH); with the lower surface over the bed the same law runs submerged under the difference of the two surfaces.
- **Used in:** `@simulation/src/hydrology/fn/Strait.cpp:55`, `@simulation/src/hydrology/constant/Water.hpp:10`.
- **Checked by:** `testVerticalWalls` in `@simulation/test/HydrologySea.cpp` (free and submerged outflow against the closed form, 1e-9).
- **Approximations:** Kirchhoff's value is for a two-dimensional slot; measured round sharp-edged orifices give 0.60–0.62. A dug channel is not an orifice: its friction and length are not modelled, and the submerged case uses the same coefficient.

### Garcia-Castellanos et al. 2009: a strait floods a basin below sea level
Garcia-Castellanos, D., Estrada, F., Jiménez-Munt, I., Gorini, C., Fernàndez, M., Vergés, J., De Vicente, R. (2009). Catastrophic flood of the Mediterranean after the Messinian salinity crisis. *Nature* 462(7274), 778–781. doi:10.1038/nature08555
- **Reference data:** the Zanclean flood, the Atlantic refilling a drawn-down Mediterranean through the Strait of Gibraltar: Earth's case of the planet's acceptance scenario, a strait into a dry basin below sea level.
- **Used in:** `docs/handoff/interventions.md` (the acceptance scenario); the design review that asked for it (`.out/review-mailbox/from-codex/DREV-CLAUDE-003-01.txt`, V8).

### Fournier 1977: silica held by water against quartz
Fournier, R. O. (1977). Chemical geothermometers and mixing models for geothermal systems. *Geothermics* 5(1–4), 41–50. doi:10.1016/0375-6505(77)90007-4
- **Model:** quartz solubility log₁₀ C = 5.19 − 1309 / T, the silica a spring brings up from hot rock.
- **Used in:** `@simulation/src/groundwater/fn/Chemistry.hpp:13`.

## Daily flow over the year

The flow-duration model is held in the coast stream's mirror and not yet in the tree: `.out/coast/mirror/src/hydrology/fn/FlowDuration.{hpp,cpp}`, described in `docs/handoff/coast.md:24`. Line numbers in this section are in those files.

### Wolman and Miller 1960: effective discharge
Wolman, M. G., Miller, J. P. (1960). Magnitude and frequency of forces in geomorphic processes. *The Journal of Geology* 68(1), 54–74. doi:10.1086/626637
- **Model:** what a year of flows does to sediment is not what the mean flow would do, so transport is integrated over the year's flows.
- **Used in:** `FlowDuration.hpp:10` (held); `docs/handoff/coast.md:25`.

### Vogel and Fennessey 1994: lognormal daily flow
Vogel, R. M., Fennessey, N. M. (1994). Flow-duration curves. I: New interpretation and confidence intervals. *Journal of Water Resources Planning and Management* 120(4), 485–504. doi:10.1061/(ASCE)0733-9496(1994)120:4(485)
- **Model:** while a stream runs, its daily flow is lognormal.
- **Used in:** `FlowDuration.hpp:12` (held); `docs/handoff/coast.md:24`.

### Rodriguez-Iturbe et al. 1999; Laio et al. 2001: storms as marked Poisson rain
Rodriguez-Iturbe, I., Porporato, A., Ridolfi, L., et al. (1999). Probabilistic modelling of water balance at a point: the role of climate, soil and vegetation. *Proceedings of the Royal Society A* 455(1990), 3789–3805. doi:10.1098/rspa.1999.0477

Laio, F., Porporato, A., Ridolfi, L., Rodriguez-Iturbe, I. (2001). Plants in water-controlled ecosystems: active role in hydrologic processes and response to water stress. II. Probabilistic soil moisture dynamics. *Advances in Water Resources* 24(7), 707–723. doi:10.1016/S0309-1708(01)00005-7
- **Model:** storms at random times with exponential depths, mean 1 cm (0.5–2 cm measured).
- **Used in:** `FlowDuration.hpp:14`, `FlowDuration.cpp:11` (held).

### Botter et al. 2007: shot-noise streamflow
Botter, G., Porporato, A., Rodriguez-Iturbe, I., Rinaldo, A. (2007). Basin-scale soil moisture dynamics and the probabilistic characterization of carrier hydrologic flows: slow, leaching-prone components of the hydrologic response. *Water Resources Research* 43(2). doi:10.1029/2006WR005043
- **Model:** a basin as a linear reservoir of residence τ fed by λ storms a day gives CV² = 1/(λτ), joined to the daily-rain limit 2/λ.
- **Used in:** `FlowDuration.hpp:16` (held); `docs/handoff/coast.md:24`.
- **Note:** the base-flow paper of the same group (Botter et al. 2007, WRR 43(6), doi:10.1029/2006WR005397) may be the one meant; the code does not say (unverified which).

### Nash 1957; Snyder 1938; Hack 1957: the basin's lag
Nash, J. E. (1957). The form of the instantaneous unit hydrograph. *IASH Publication* 45(3), 114–121.

Snyder, F. F. (1938). Synthetic unit-graphs. *Transactions, American Geophysical Union* 19(1), 447–454. doi:10.1029/TR019i001p00447

Hack, J. T. (1957). *Studies of Longitudinal Stream Profiles in Virginia and Maryland*. U.S. Geological Survey Professional Paper 294-B. doi:10.3133/pp294B
- **Model:** the residence time of a single linear reservoir (Nash) as Snyder's lag t = Ct·(L·Lc)^0.3 h with Ct = 2, and the main stream's length from basin area by Hack's law L = 1.4·A^0.6 (miles, square miles).
- **Used in:** `FlowDuration.hpp:25`, `:26`, `:28`, `FlowDuration.cpp:19`, `:21` (held). Hack's law in the tree: see [landscape](landscape.md).
- **Approximations:** no slow ground-water store between storms (`FlowDuration.hpp:29`).

### Leopold, Wolman and Miller 1964; Dury 1973: the bankfull flood
Leopold, L. B., Wolman, M. G., Miller, J. P. (1964). *Fluvial Processes in Geomorphology*. W. H. Freeman, San Francisco.

Dury, G. H. (1973). Magnitude-frequency analysis and channel morphometry. In: Morisawa, M. (ed.), *Fluvial Geomorphology*, 91–121. Publications in Geomorphology, SUNY Binghamton. (unverified: 1973 imprint)
- **Model:** the bankfull flood is the 1.5-year flood, the largest flood of the year exceeded two years in three.
- **Used in:** `FlowDuration.hpp:40` (held); `docs/handoff/coast.md:24`.

### Martinec 1975: degree-day snowmelt
Martinec, J. (1975). Snowmelt-runoff model for stream flow forecasts. *Nordic Hydrology* 6(3), 145–154. doi:10.2166/nh.1975.0010
- **Model:** positive-degree-day snowpack melt rate (`~3.5 mm / °C / day`) transferring snowpack SWE into soil infiltration and surface runoff.
- **Used in:** `@simulation/src/sphere/fn/SpectralAir.cpp` (DREV-014).

### USGS Water Science School: global water cycle
U.S. Geological Survey. *The Water Cycle*. https://www.usgs.gov/special-topics/water-science-school/science/water-cycle
- **Model:** closed planetary reservoir transfer among ocean, atmospheric vapour, snowpack, soil moisture, and surface water runoff.
- **Used in:** `@simulation/src/sphere/type/SpectralAir.hpp`, `@simulation/src/sphere/fn/SpectralAir.cpp`, `@simulation/src/sphere/fn/SphereSurface.cpp` (DREV-014).

### Voxel water at play time

Penman, H. L. (1948). Natural evaporation from open water, bare soil and grass. *Proceedings of the Royal Society A* 193(1032), 120–145. [DOI](https://doi.org/10.1098/rspa.1948.0037)

Allen, R. G., Pereira, L. S., Raes, D., Smith, M. (1998). *Crop evapotranspiration*. FAO Irrigation and Drainage Paper 56. [FAO](https://www.fao.org/4/x0490e/x0490e06.htm)

- **Model:** `@engine/src/water/fn/SurfaceExchange.cpp` uses Penman's open-water combination and tank wind law. The wind law takes miles per day and the vapour pressure deficit in mmHg and gives mm/day. The saturation pressure curve, pressure-dependent psychrometric constant and latent heat conversion follow FAO-56.

Green, W. H., Ampt, G. A. (1911). Studies on Soil Physics. I. The Flow of Air and Water through Soils. *The Journal of Agricultural Science* 4(1), 1–24. [DOI](https://doi.org/10.1017/S0021859600001441)

- **Model:** `@engine/src/water/fn/SurfaceExchange.cpp` takes the role of hydraulic conductivity and finite pore volume in ponded infiltration. The engine uses a unit-gradient Darcy flux into the top voxel.

Bates, P. D., Horritt, M. S., Fewtrell, T. J. (2010). A simple inertial formulation of the shallow water equations for efficient two-dimensional flood inundation modelling. *Journal of Hydrology* 387(1–2), 33–45. [DOI](https://doi.org/10.1016/j.jhydrol.2010.03.027)

Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., Perthame, B. (2004). A fast and stable well-balanced scheme with hydrostatic reconstruction for shallow water flows. *SIAM Journal on Scientific Computing* 25(6), 2050–2065. [DOI](https://doi.org/10.1137/S1064827503431090)

- **Model:** shared face transfers and a level still-water equilibrium guide `@engine/src/water/fn/LateralFlow.cpp` and its tests. The voxel model relaxes differences in head directly and keeps no face momentum.

U.S. Department of Energy (1992). *DOE Fundamentals Handbook, Thermodynamics, Heat Transfer, and Fluid Flow*, vol. 3, DOE-HDBK-1012/3-92, § Head Loss. [DOE](https://www.energy.gov/documents/doe-hdbk-1012-92vol3)

- **Model:** the length-to-diameter term in Darcy–Weisbach motivates the path-length resistance in `@engine/src/water/fn/Backwater.cpp`. The [voxel water contract](../simulation/voxel-water.md) records the effective coefficients and limits.

Horton, R. E. (1933). The role of infiltration in the hydrologic cycle. *Transactions, American Geophysical Union* 14(1), 446–460. [DOI](https://doi.org/10.1029/TR014i001p00446)

Dunne, T., Black, R. D. (1970). Partial area contributions to storm runoff in a small New England watershed. *Water Resources Research* 6(5), 1296–1311. [DOI](https://doi.org/10.1029/WR006i005p01296)

- **Model:** `@engine/src/water/fn/RainPonding.cpp` partitions sky-exposed liquid rainfall into direct soil pore infiltration when rainfall rate is below saturated conductivity (`K_sat`) and unsaturated pore space remains, versus overland surface ponding whenever rainfall exceeds `K_sat` (Horton infiltration-excess) or top-voxel pores saturate (Dunne saturation-excess).
- **Checked by:** `rainPondingAndRunoff` in `@engine/test/VoxelWater.cpp`.

## Ocean circulation

### Ekman 1905: wind-driven surface Ekman transport and upwelling
Ekman, V. W. (1905). On the influence of the Earth's rotation on ocean-currents. *Arkiv för Matematik, Astronomi och Fysik* 2(11), 1–52.
- **Model:** surface wind stress $\boldsymbol{\tau}$ drives depth-integrated Ekman volume transport per unit width $\mathbf{U}_E = (\boldsymbol{\tau} \times \hat{\mathbf{r}}) / (\rho_0 f)$ ($\text{m}^2/\text{s}$) perpendicular to the wind (to the right in the Northern Hemisphere, left in the Southern Hemisphere); its divergence along eastern ocean boundaries and the equator drives cold deep-water upwelling $w_E = \nabla \cdot \mathbf{U}_E$ ($\text{m}/\text{s}$).
- **Used in:** `@simulation/src/sphere/fn/SphereOcean.cpp` (`solveSphereOcean`).

### Sverdrup 1947; Stommel 1948; Munk 1950: wind-driven ocean gyres and westward intensification
Sverdrup, H. U. (1947). Wind-driven currents in a baroclinic ocean; with application to the equatorial currents of the eastern Pacific. *Proceedings of the National Academy of Sciences* 33(11), 318–326. doi:10.1073/pnas.33.11.318

Stommel, H. (1948). The westward intensification of wind-driven ocean currents. *Transactions, American Geophysical Union* 29(2), 202–206. doi:10.1029/TR029i002p00202

Munk, W. H. (1950). On the wind-driven ocean circulation. *Journal of Meteorology* 7(2), 80–93. doi:10.1175/1520-0469(1950)007<0080:OTWDOC>2.0.CO;2
- **Model:** the planetary $\beta$-effect ($\beta = 2\Omega\cos\phi / R$) balances wind-stress curl in the basin interior (Sverdrup) and forces narrow, intense western boundary currents (Gulf Stream / Kuroshio / Agulhas) against the eastern shores of continents (Stommel, Munk), solved via finite-volume barotropic streamfunction $r \nabla^2\psi + \beta\,\partial\psi/\partial x = (\nabla\times\boldsymbol{\tau})_r / (\rho_0 H)$ with $\psi = 0$ on dry land.
- **Used in:** `@simulation/src/ocean/fn/OceanGyres.cpp` (`solveOceanGyres`), `@simulation/src/ocean/fn/OceanIslandRule.cpp` (`solveBasinGyres`).
- **Checked by:** `checkOceanGyresAndUpwelling` in `@simulation/test/SphereFirst.cpp`, `testMultiResPreGatesContracts` in `@simulation/test/MultiResPreGatesContracts.cpp`.
- **Approximations / Limits:** uses Stommel (1948) Laplacian bottom friction $r\nabla^2\psi$ without Munk's (1950) fourth-order biharmonic lateral viscosity $\nabla^4\psi$; western boundary layer width $\delta_S = r / \beta = 100\text{ km}$ is discretized with Patankar (1980) Peclet-limited hybrid weights.

### Stommel 1961: thermohaline overturning circulation
Stommel, H. (1961). Thermohaline convection with two stable regimes of flow. *Tellus* 13(2), 224–230. doi:10.1111/j.2153-3490.1961.tb00079.x
- **Model:** high-latitude cooling and subtropical evaporation minus precipitation ($E - P$) build dense polar surface water ($\Delta\rho / \rho_0 = -\alpha_T \Delta T + \beta_S \Delta S$), driving poleward surface thermohaline heat transport and deep cold return upwelling coupled to atmospheric temperature and precipitation.
- **Used in:** `@simulation/src/ocean/fn/OceanThermalSalt.cpp` (`solveOceanThermalSalt`), `@simulation/src/weather/fn/ClimateTemperature.cpp` (`finalizeClimate`), `@simulation/src/weather/fn/SpectralAirDynamics.cpp`.

### Large and Pond 1981: open-ocean surface wind-stress drag coefficient
Large, W. G., Pond, S. (1981). Open ocean momentum flux measurements in moderate to strong winds. *Journal of Physical Oceanography* 11(3), 324–336. doi:10.1175/1520-0485(1981)011<0324:OOMFMI>2.0.CO;2
- **Model:** neutral open-ocean wind stress $\boldsymbol{\tau} = \rho_a C_d |\mathbf{u}|\mathbf{u}$ with bulk drag coefficient $C_d \approx 1.3\times 10^{-3}$.
- **Used in:** `@simulation/src/ocean/fn/OceanGyres.cpp` (`DragSaturationWindMs`).

### Godfrey 1989: island rule for barotropic ocean transport around disconnected landmasses
Godfrey, J. S. (1989). A Sverdrup model of the depth-integrated flow for the world ocean allowing for island circulations. *Geophysical & Astrophysical Fluid Dynamics* 45(1–2), 89–112. doi:10.1080/03091928908208894
- **Model:** disconnected islands inside an ocean basin admit independent constant boundary streamfunctions $\psi_m$ closed by integrating the steady barotropic momentum equation around each island coastline $\partial\Omega_m$, $\sum_{e\in\partial\Omega_m} r w_e (\psi_m - \psi_{i(e)}) = \sum_{e\in\partial\Omega_m} (\boldsymbol{\tau}_{i(e)}\cdot(\hat{\mathbf{r}}\times\mathbf{n}_{i\to m})) L_e / (\rho_0 H)$, yielding a strictly diagonally dominant M-matrix coupled to the basin interior and permitting nonzero net volume/heat/salt transport around islands and through straits.
- **Used in:** `@simulation/src/ocean/fn/OceanIslandRule.cpp` (`solveBasinGyres`), `@simulation/src/ocean/fn/OceanGyres.cpp` (`measureOceanTransect`).
- **Checked by:** `@simulation/test/MultiResPreGatesContracts.cpp` (Gate A island-rule transect, strait vs isthmus, and per-basin closing/reopening tests).

### IOC, SCOR and IAPSO 2010 (TEOS-10): surface seawater density equation of state
IOC, SCOR, and IAPSO (2010). *The international thermodynamic equation of seawater – 2010: Calculation and use of thermodynamic properties*. Intergovernmental Oceanographic Commission, Manuals and Guides No. 56, UNESCO, 196 pp. https://www.teos-10.org/pubs/TEOS-10_Manual.pdf
- **Model:** linearized surface seawater equation of state $\rho(T, S) = \rho_0 [1 - \alpha_T (T - T_{\text{ref}}) + \beta_S (S - S_{\text{ref}})]$ anchored at $T_{\text{ref}} = 283.15\text{ K}$ ($10\,^\circ\text{C}$), $S_{\text{ref}} = 35\text{ kg/m}^3$, $\rho_0 = 1027\text{ kg/m}^3$, $\alpha_T = 1.67\times 10^{-4}\text{ K}^{-1}$, and $\beta_S = 7.6\times 10^{-4}\text{ m}^3/\text{kg}$.
- **Used in:** `@simulation/src/ocean/fn/OceanThermohaline.cpp` (`seawaterDensityKgM3`), `@simulation/src/ocean/fn/OceanForcing.cpp`, `@simulation/src/ocean/fn/OceanGyres.cpp`.
- **Checked by:** `checkThermohalineAmocAndAnoxia` in `@simulation/test/WeatherOceanBenchmarks.cpp`.

### Notz and Worster 2009: sea-ice brine rejection and desalination
Notz, D., and Worster, M. G. (2009). Desalination processes of sea ice revisited. *Journal of Geophysical Research: Oceans* 114(C5), C05006. doi:10.1029/2008JC004885
- **Model:** growing polar sea ice retains ~15% of seawater salinity and expels ~85% as dense brine into the underlying surface mixed layer, increasing high-latitude surface density while preserving closed global ocean salt mass; melting sea ice dilutes the mixed layer symmetrically.
- **Used in:** `@simulation/src/ocean/fn/OceanRedoxForcing.cpp` (`updateBasinTargetSalinity`), `@simulation/src/ocean/fn/OceanInternal.hpp` (`SeaIceEffectiveDepthM`, `SeaIceSaltRetention`).
- **Checked by:** `checkThermohalineAmocAndAnoxia` in `@simulation/test/WeatherOceanBenchmarks.cpp`.

### Campin et al. 2004: conservative ocean heat and salt transport
Campin, J.-M., Adcroft, A., Hill, C., and Marshall, J. (2004). Conservation of properties in a free-surface model. *Ocean Modelling* 6(3–4), 221–244. doi:10.1016/S1463-5003(03)00009-X
- **Model:** equal-and-opposite finite-volume lateral heat and salt fluxes paired with cell-wise continuity-matched vertical sinking/upwelling and adiabatic abyssal return strictly conserve global ocean heat and dissolved + evaporite salt mass to $< 10^{-12}$ across unequal column depths and bathymetric drawdown.
- **Used in:** `@simulation/src/ocean/fn/OceanThermalSalt.cpp` (`solveOceanThermalSalt`), `@simulation/src/ocean/fn/OceanSalinityBudget.cpp`, `@simulation/src/ocean/fn/OceanRedoxForcing.cpp`.
- **Checked by:** `checkThermohalineAmocAndAnoxia` in `@simulation/test/WeatherOceanBenchmarks.cpp`, Gate A heat & salt conservation tests in `@simulation/test/MultiResPreGatesContracts.cpp`.

### Stommel and Arons 1960; Broecker et al. 1990; Rahmstorf 2002: directional 2-layer AMOC and Younger Dryas freshwater shutdown
Stommel, H., and Arons, A. B. (1960). On the abyssal circulation of the world ocean—I. Stationary planetary flow patterns on a sphere. *Deep-Sea Research* 6, 140–154. doi:10.1016/0146-6313(59)90065-6

Broecker, W. S., Bond, G., Klas, M., Bonani, G., and Wölfli, W. (1990). A salt oscillator in the glacial Atlantic? 1. The concept. *Paleoceanography* 5(4), 469–477. doi:10.1029/PA005i004p00469

Rahmstorf, S. (2002). Ocean circulation and climate during the past 120,000 years. *Nature* 419(6903), 207–214. doi:10.1038/nature01090
- **Model:** high-latitude dense-water formation above the abyssal density barrier drives a directional 2-layer thermohaline overturning loop (poleward upper-layer transport + sinking-driven cyclonic subpolar baroclinic gyre delivering warm Atlantic Drift water to 55–68° eastern coasts paired with cold equatorward western-boundary return and broad low-latitude abyssal upwelling); polar freshwater dilution from river runoff and glacial meltwater pulses suppresses polar surface density and collapses overturning strength, triggering 5–10 °C downwind regional coastal cooling.
- **Used in:** `@simulation/src/ocean/fn/OceanThermohaline.cpp` (`solveBasinOverturningFlow`), `@simulation/src/ocean/fn/OceanRedoxForcing.cpp`, `@simulation/src/ocean/fn/OceanThermalSalt.cpp`.
- **Checked by:** `checkThermohalineAmocAndAnoxia` in `@simulation/test/WeatherOceanBenchmarks.cpp`.

### Weiss 1970; Demaison and Moore 1980; Jenkyns 2010: dissolved oxygen solubility, deep-ocean anoxia, and seafloor black shales
Weiss, R. F. (1970). The solubility of nitrogen, oxygen and argon in water and seawater. *Deep-Sea Research and Oceanographic Abstracts* 17(4), 721–735. doi:10.1016/0011-7471(70)90037-9

Demaison, G. J., and Moore, G. T. (1980). Anoxic environments and oil source bed genesis. *AAPG Bulletin* 64(8), 1179–1209. doi:10.1306/2F91945E-16CE-11D7-8645000102C1865D

Jenkyns, H. C. (2010). Geochemistry of oceanic anoxic events. *Geochemistry, Geophysics, Geosystems* 11(3), Q03004. doi:10.1029/2009GC002788
- **Model:** deep-ocean ventilation balances overturning $\text{O}_2$ supply (temperature- and salinity-dependent Weiss 1970 Bunsen solubility scaled by atmospheric $p_{\text{O}_2}$) against $Q_{10} = 2$ microbial remineralization and export productivity; sluggish hothouse oceans with weak overturning and warm bottom waters cross below the dysoxic ventilation threshold (`anoxiaIndex > 0`) and accumulate organic-rich pelagic seafloor black shales (~15 m/Myr at full anoxia).
- **Used in:** `@simulation/src/ocean/fn/OceanRedoxForcing.cpp` (`evaluateCellRedox`, `finalizeOceanDiagnosticsAndRedox`), `@simulation/src/ocean/fn/OceanBlackShale.cpp` (`depositBlackShale`), `@simulation/src/ocean/type/OceanState.hpp` (`deepVentilation`, `anoxiaIndex`, `blackShaleDepositedM`).
- **Checked by:** `checkThermohalineAmocAndAnoxia` in `@simulation/test/WeatherOceanBenchmarks.cpp`.
