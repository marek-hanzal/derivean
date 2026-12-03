# Credits: coasts, waves and river mouths

Part of [Credits](../credits.md); the entry format is explained there.

## Waves

### Ardhuin, Chapron and Collard 2009 — swell across ocean basins

Ardhuin, F., Chapron, B., Collard, F. (2009). Observation of swell dissipation across oceans. *Geophysical Research Letters* 36, L06607. [doi:10.1029/2008GL037030](https://doi.org/10.1029/2008GL037030).
- **Model:** observations motivate separating incoming swell from local wind. DeRivean uses a bounded, fair-weather boundary weighted by water exposure, with a prescribed maximum significant height of 1.45 m and a period of 7.5–9.2 s. These are rendering and gameplay calibration values.
- **Used in:** `@simulation/src/water/fn/WaterForcing.cpp`.

### Airy 1845 — linear gravity waves

Airy, G. B. (1845). Tides and Waves. *Encyclopaedia Metropolitana*, vol. 5. [Whipple Library, University of Cambridge](https://www.whipplelib.hps.cam.ac.uk/special/exhibitions-and-displays/george-darwin/tides-and-waves).
- **Model:** a sum of linear directional height carriers and their analytic slopes. The horizontal orbital velocity at the surface is `σ coth(kh) η` at the depth used for dispersion. Carrier amplitudes sum in variance with `H_s = 4√Σ(A²/2)`.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`, `@render/shader/common/WaterWaves.slang`.
- **Checked by:** `@simulation/test/Waves.cpp`.

### Sverdrup and Munk 1947; Bretschneider 1952: deep-water wave growth
Sverdrup, H. U., Munk, W. H. (1947). *Wind, Sea, and Swell: Theory of Relations for Forecasting*. U.S. Navy Hydrographic Office, H.O. Pub. 601. doi:10.5962/bhl.title.38751

Bretschneider, C. L. (1952). The generation and decay of wind waves in deep water. *Transactions, American Geophysical Union* 33(3), 381–389. doi:10.1029/TR033i003p00381
- **Model:** fetch-limited growth g·H/U² = 0.0016·(g·F/U²)^½ (the Sverdrup–Munk–Bretschneider curve).
- **Used in:** `@simulation/src/coast/constant/Waves.hpp`, `@simulation/src/sphere/fn/SphereCoast.cpp`.

### Justus et al. 1978: wind speed frequency distributions
Justus, C. G., Hargraves, W. R., Mikhail, A., Graber, D. (1978). Methods for estimating wind speed frequency distributions. *Journal of Applied Meteorology* 17(3), 350–353. [DOI](https://doi.org/10.1175/1520-0450%281978%29017%3C0350%3AMFEWSF%3E2.0.CO%3B2)
- **Model:** a Weibull distribution represents wind speed frequencies. The geological coast fixes its shape at 2 (Rayleigh) and sets its scale by the prevailing mean speed. That permits integrating wave attack over the full speed distribution for one prevailing direction.
- **Used in:** `@simulation/src/sphere/fn/SphereCoast.cpp`.

### U.S. Army Corps of Engineers 1984: Shore Protection Manual
Coastal Engineering Research Center (1984). *Shore Protection Manual*, 4th ed., 2 vols. U.S. Army Engineer Waterways Experiment Station, Vicksburg, MS. U.S. Government Printing Office, Washington, DC.
- **Model:** fetch-limited growth over water of any depth (eq. 3-39); the CERC longshore transport formula with K = 0.39 for the significant height.
- **Used in:** `@simulation/src/coast/fn/Waves.cpp:13`, `@simulation/src/coast/fn/Drift.cpp:24`; `docs/handoff/coast.md:15`.
- **Checked by:** `@simulation/test/Coast.cpp:83`, wave growth against the manual's forecast.

### Fenton and McKee 1990: wavelength in any depth
Fenton, J. D., McKee, W. D. (1990). On calculating the lengths of water waves. *Coastal Engineering* 14(6), 499–513. doi:10.1016/0378-3839(90)90032-R
- **Model:** explicit kh from the deep-water k₀h, so energy travels at n·c. The live wave field solves the finite-depth relation numerically.
- **Used in:** `@simulation/src/coast/fn/Waves.cpp:30`, `@simulation/src/water/fn/Waves.cpp`, `@render/shader/common/WaterWaves.slang`.
- **Checked by:** `@simulation/test/Waves.cpp`.

### Hasselmann et al. 1973; Kahma and Calkoen 1992; Mitsuyasu et al. 1975: JONSWAP fetch-limited wind-sea spectrum
Hasselmann, K., Barnett, T. P., Bouws, E., Carlson, H., Cartwright, D. E., Enke, K., Ewing, J. A., Gienapp, H., Hasselmann, D. E., Kruseman, P., Meerburg, A., Müller, P., Olbers, D. J., Richter, K., Sell, W., Walden, H. (1973). Measurements of wind-wave growth and swell decay during the Joint North Sea Wave Project (JONSWAP). *Ergänzungsheft zur Deutschen Hydrographischen Zeitschrift*, Reihe A (8°), Nr. 12, 1–95.

Kahma, K. K., Calkoen, C. J. (1992). Reconciling discrepancies in the observed growth of wind-generated waves. *Journal of Physical Oceanography* 22(12), 1389–1405. doi:10.1175/1520-0485(1992)022<1389:RDITOG>2.0.CO;2

Mitsuyasu, H., Tasai, F., Suhara, T., Mizuno, S., Ohkusu, M., Honda, T., Rikiishi, K. (1975). Observations of the directional spectrum of ocean waves using a cloverleaf buoy. *Journal of Physical Oceanography* 5(4), 750–760. doi:10.1175/1520-0485(1975)005<0750:OOTDSO>2.0.CO;2
- **Model:** dimensionless fetch `x̃ = g·F/U₁₀²` driving wind-sea `H_s` and peak period `T_p` (capped at Pierson-Moskowitz fully developed sea) and fixed directional bands for the local wind sea. Swell is an independent boundary input.
- **Used in:** `@simulation/src/water/fn/WaterForcing.cpp`, `@simulation/src/water/fn/Waves.cpp`.
- **Checked by:** `@simulation/test/Waves.cpp`.

### Longuet-Higgins and Stewart 1961: wave-current interaction
Longuet-Higgins, M. S., Stewart, R. W. (1961). The changes in amplitude of short gravity waves on steady non-uniform currents. *Journal of Fluid Mechanics* 10(4), 529–549. doi:10.1017/S0022112061000342
- **Model:** Doppler frequency shift `ω_abs = ω_rel + k·U` and wave-action conservation steepening waves against opposing tidal/ocean currents and lengthening them on following currents.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`.
- **Checked by:** `@simulation/test/Waves.cpp`.

### Chawla and Kirby 2002: blocking on opposing currents

Chawla, A., Kirby, J. T. (2002). Monochromatic and random wave breaking at blocking points. *Journal of Geophysical Research: Oceans* 107(C7). doi:10.1029/2001JC001042
- **Model:** finite-depth Doppler dispersion at a fixed absolute frequency. The downstream branch ends where current cancels intrinsic group speed.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`.

### Electric Power Research Institute 2011: spectral wave height and energy

Electric Power Research Institute (2011). *Mapping and Assessment of the United States Ocean Wave Energy Resource*. Report 1024638, Appendix D. https://www1.eere.energy.gov/water/pdfs/mappingandassessment.pdf
- **Model:** spectral significant wave height `H_m0 = 4√m_0` and irregular-wave energy density `ρg m_0`.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`.

### Battjes 1974; Holthuijsen 2007: legacy surf-similarity visualization
Battjes, J. A. (1974). Surf similarity. *Proceedings of the 14th International Conference on Coastal Engineering*, ASCE, 466–480. doi:10.9753/icce.v14.26

Holthuijsen, L. H. (2007). *Waves in Oceanic and Coastal Waters*. Cambridge University Press, Cambridge. ISBN 978-0-521-86028-4.
- **Model:** surf-similarity number `ξ₀ = tanβ / √(H₀/L₀)` separating gentle multi-bar spilling beaches (`ξ₀ < 0.5`) from steep plunging/surging cliff shorelines (`ξ₀ ≥ 0.5`), combined with Snell's Law shoreward wave refraction.

### Sallenger 2000: overwash
Sallenger, A. H., Jr. (2000). Storm impact scale for barrier islands. *Journal of Coastal Research* 16(3), 890–895. https://pubs.usgs.gov/publication/70022487
- **Model:** a barrier is overwashed where run-up exceeds its crest.
- **Used in:** `@simulation/src/coast/fn/Waves.cpp:79`.

### Battjes and Janssen 1978: depth-limited wave breaking
Battjes, J. A., Janssen, J. P. F. M. (1978). Energy loss and set-up due to breaking of random waves. *Proceedings of the 16th International Conference on Coastal Engineering*, ASCE, 569–587. https://repository.tudelft.nl/record/uuid%3A2fba43fe-f8bd-42ac-85ee-848312d2e27e
- **Model:** engineering cap on the combined live wave height in shallow water, based on the breaker index `H_max = γd`. The numerical sampler uses this depth-limited approximation to breaking.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`, `@render/shader/common/WaterWaves.slang` (DREV-019), `@simulation/src/sphere/fn/SphereCoast.cpp`.

## Cliffs, beaches and banks

### Cochrane and Greene 2009 — shelf sediment and reef outcrops

Cochrane, G. R., Greene, H. G. (2009). Estimating rocky seafloor extent on the Southern California continental shelf. *Geological Society of America Special Paper* 454, 29–35. [doi:10.1130/2009.2454(1.3)](https://doi.org/10.1130/2009.2454(1.3)).
- **Model:** sonar surveys distinguish exposed bedrock from nearby sediment cover. The shallow shelf uses world-anchored patches around its slope and grain-sorting thresholds, representing unresolved pockets of sediment between outcrops. Patch lengths and transition widths are procedural calibration.
- **Used in:** `@simulation/src/sphere/fn/SphereQuery.cpp`.

### Sunamura 1977: wave force against rock
Sunamura, T. (1977). A relationship between wave-induced cliff erosion and erosive force of waves. *The Journal of Geology* 85(5), 613–618. doi:10.1086/628340
- **Model:** Sunamura relates recession to the ratio of wave force ρgH to the resistance of the rock, with a minimum force for erosion. The game's quarrying model calibrates the threshold at about 2 × 10⁻⁴ of compressive strength and uses the linear excess response (H − Hc)/Hc².
- **Used in:** `@simulation/src/coast/constant/Waves.hpp`, `@simulation/src/sphere/fn/SphereCoast.cpp`.

### Sunamura 1984: beach-face slope
Sunamura, T. (1984). Quantitative predictions of beach-face slopes. *Geological Society of America Bulletin* 95(2), 242. doi:10.1130/0016-7606(1984)95<242:QPOBS>2.0.CO;2
- **Model:** tanβ = 0.12·(H/(√(gD)·T))^−½ from grain size and breaker height.
- **Used in:** `@simulation/src/coast/fn/Beach.cpp:11`; `docs/simulation.md:101`; `docs/handoff/coast.md:17`, `:133`.

### Dean 1991: the equilibrium shoreface
Dean, R. G. (1991). Equilibrium beach profiles: characteristics and applications. *Journal of Coastal Research* 7(1), 53–84. https://journals.flvc.org/jcr/article/view/78405
- **Model:** h = A·y^⅔ with A = 0.067·w^0.44 below the step.
- **Used in:** `@simulation/src/coast/fn/Beach.cpp:34`; `docs/handoff/coast.md:133`.
- **Limits:** Dean fitted sand; for gravel it is an extrapolation (`Beach.cpp:34`).

### Ferguson and Church 2004: settling velocity of a grain
Ferguson, R. I., Church, M. (2004). A simple universal equation for grain settling velocity. *Journal of Sedimentary Research* 74(6), 933–937. doi:10.1306/051204740933
- **Model:** fall velocity of natural grains, C1 = 18, C2 = 1, feeding Dean's A.
- **Used in:** `@simulation/src/coast/fn/Beach.cpp:27`.

### Stockdon et al. 2006: wave run-up
Stockdon, H. F., Holman, R. A., Howd, P. A., Sallenger, A. H. (2006). Empirical parameterization of setup, swash, and runup. *Coastal Engineering* 53(7), 573–588. doi:10.1016/j.coastaleng.2005.12.005
- **Model:** the 2 % run-up R = 1.1·(0.35·β·√(H·L₀) + ½·√(H·L₀·(0.563·β² + 0.004))), setting the berm and shoreline swash wet-band height.
- **Used in:** `@simulation/src/coast/fn/Beach.cpp:68`, `@render/shader/terrain/Cube.frag.slang`; `docs/simulation.md:101`.
- **Checked by:** `@simulation/test/CoastLake.cpp:55`, `:60`.

### Twomey, Bohren and Mergenthaler 1986: wet-surface darkening
Twomey, S. A., Bohren, C. F., Mergenthaler, J. L. (1986). Reflectance and albedo differences between wet and dry surfaces. *Applied Optics* 25(3), 431–437. doi:10.1364/AO.25.000431
- **Model:** internal total reflection inside interstitial water films darkens porous granular beaches (sand/gravel/soil) more strongly than solid rock, paired with a Fresnel water-film specular sheen.
- **Used in:** `@render/shader/terrain/Cube.frag.slang`.

### Larson, Erikson and Hanson 2004: banks cut by wave impact
Larson, M., Erikson, L., Hanson, H. (2004). An analytical model to predict dune erosion due to wave impact. *Coastal Engineering* 51(8–9), 675–696. doi:10.1016/j.coastaleng.2004.07.003
- **Model:** a bank of loose ground goes back by 4·Cs·(R − z_toe)²/T per wave, Cs = 1.7 × 10⁻⁴.
- **Used in:** `@simulation/src/coast/fn/Drift.cpp:28`, `:91`; `docs/handoff/coast.md:128`, `:188`.
- **Checked by:** `@simulation/test/CoastLake.cpp:92`.
- **Note:** `docs/handoff/coast.md:188` gives the venue as Marine Geology 211; the paper is in Coastal Engineering 51 ([gaps](../credits.md#gaps)).

## Drift along the shore

### Komar 1998: gross against net drift
Komar, P. D. (1998). *Beach Processes and Sedimentation*, 2nd ed. Prentice Hall, Upper Saddle River, NJ. ISBN 0-13-754938-5.
- **Model:** a symmetric wave climate moves sand both ways along a shore without net drift.
- **Checked by:** `@simulation/test/Coast.cpp:156`; `docs/handoff/coast.md:129`.

### Ashton and Murray 2006: shoreline diffusion and instability
Ashton, A. D., Murray, A. B. (2006). High-angle wave instability and emergent shoreline shapes: 1. Modeling of sand waves, flying spits, and capes. *Journal of Geophysical Research: Earth Surface* 111(F4). doi:10.1029/2005JF000422 (part 2, F04012, unverified)
- **Model:** a shoreline under a low-angle climate diffuses.
- **Checked by:** `@simulation/test/Coast.cpp:157`; `docs/handoff/coast.md:129`.

### Longuet-Higgins 1970: longshore currents (considered, not taken)
Longuet-Higgins, M. S. (1970). Longshore currents generated by obliquely incident sea waves: 1. *Journal of Geophysical Research* 75(33), 6778–6789. doi:10.1029/JC075i033p06778
- **Model:** alongshore thrust of one sea; netting the trains' thrust per cell was rejected because it treats separate storms as one sea.
- **Used in:** `docs/handoff/coast.md:129` (rejected alternative).

## River mouths and sediment transport (held in the coast mirror)

The mouth model is held in `.out/coast/mirror/src/coast/fn/Mouth.cpp` and described in `docs/handoff/coast.md:23`–`27`; line numbers below are in that file.

### Escoffier 1940; O'Brien 1931: an inlet stays open or closes
Escoffier, F. F. (1940). The stability of tidal inlets. *Shore and Beach* 8(4). (unverified: pages, cited as 114–115 and as 28)

O'Brien, M. P. (1931). Estuary tidal prisms related to entrance areas. *Civil Engineering* 1(8), 738–739.
- **Model:** the outflow keeps a mouth open where it moves more sand than the waves lay in it.
- **Used in:** `Mouth.cpp:19` (held); `docs/handoff/coast.md:23`, `:44`, `:135`.

### Audusse et al. 2004; Kurganov and Petrova 2007; Saint-Venant 1871: conservative shallow-water voxel waves
Barré de Saint-Venant, A. J. C. (1871). Théorie du mouvement non-permanent des eaux, avec application aux crues des rivières et à l'introduction des marées dans leur lit. *Comptes Rendus de l'Académie des Sciences* 73, 147–154.

Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., Perthame, B. (2004). A fast and stable well-balanced scheme with hydrostatic reconstruction for shallow water flows. *SIAM Journal on Scientific Computing* 25(6), 2050–2065. doi:10.1137/S1064827503431090

Kurganov, A., Petrova, G. (2007). A second-order well-balanced positivity preserving central-upwind scheme for the Saint-Venant system. *Communications in Mathematical Sciences* 5(1), 133–160. doi:10.4310/CMS.2007.v5.n1.a6
- **Model:** Audusse et al. (2004) well-balanced hydrostatic reconstruction (`z* = max(bL, bR)` and exact `0.5·g·(h⁺² − h⁻²)` bed-slope balance) with Local Lax–Friedrichs / Rusanov wetting-drying fluxes for near-player 2.5D shallow-water wave propagation, river-to-sea currents, and obstacle reflection on a `0.25 m × 1/16` voxel-wave grid, coupled with McCowan (1894) breaking crests and Shields (1936) `1/16` bed-load erosion/deposition.
- **Used in:** `@engine/src/water/fn/VoxelWaveField.cpp`, `@simulation/src/sphere/fn/SphereQuery.cpp` (Leopold & Maddock 1953 river depth).

### Moody and Troutman 2002; Leopold and Maddock 1953: the channel a stream keeps
Moody, J. A., Troutman, B. M. (2002). Characterization of the spatial variability of channel morphology. *Earth Surface Processes and Landforms* 27(12), 1251–1266. doi:10.1002/esp.403

Leopold, L. B., Maddock, T., Jr. (1953). *The Hydraulic Geometry of Stream Channels and Some Physiographic Implications*. U.S. Geological Survey Professional Paper 252. doi:10.3133/pp252
- **Model:** width 7.2·Q^0.5 m of the mean flow; depth at a station as Q^0.40 up to bankfull.
- **Used in:** `Mouth.cpp:26`, `:28` (held); `docs/handoff/coast.md:25`.
- **Note:** the 7.2 coefficient was not checked against Moody and Troutman's text.

### Soulsby 1997: grain shear
Soulsby, R. (1997). *Dynamics of Marine Sands: A Manual for Practical Applications*. Thomas Telford, London. ISBN 0-7277-2584-X.
- **Model:** grain shear of a depth-averaged flow over roughness z₀ = D/12.
- **Used in:** `Mouth.cpp:36` (held).

### Meyer-Peter and Müller 1948; Wong and Parker 2006: gravel bedload
Meyer-Peter, E., Müller, R. (1948). Formulas for bed-load transport. *Report of the 2nd Meeting of the International Association for Hydraulic Structures Research*, Stockholm, 39–64.

Wong, M., Parker, G. (2006). Reanalysis and correction of bed-load relation of Meyer-Peter and Müller using their own database. *Journal of Hydraulic Engineering* 132(11), 1159–1168. doi:10.1061/(ASCE)0733-9429(2006)132:11(1159)
- **Model:** q = 3.97·(θ′ − 0.0495)^1.5·√((s − 1)·g·D³), Meyer-Peter and Müller refitted without the form-drag correction.
- **Used in:** `Mouth.cpp:39`, `:40` (held); `docs/handoff/coast.md:26`.

### Rouse 1937: bedload or suspension
Rouse, H. (1937). Modern conceptions of the mechanics of fluid turbulence. *Transactions of the American Society of Civil Engineers* 102(1), 463–505. doi:10.1061/TACEAT.0004872
- **Model:** sand travels as bedload above a Rouse number of 2.5 and wholly in suspension below 0.8.
- **Used in:** `Mouth.cpp:44` (held); `docs/handoff/coast.md:27`.

### Engelund and Hansen 1967; Engelund 1966: sand total load
Engelund, F., Hansen, E. (1967). *A Monograph on Sediment Transport in Alluvial Streams*. Teknisk Forlag, Copenhagen.

Engelund, F. (1966). Hydraulic resistance of alluvial streams. *Journal of the Hydraulics Division, ASCE* 92(HY2), 315–326. doi:10.1061/JYCEAJ.0001417
- **Model:** total load of a sand bed under the dune-bed shear; total shear from grain shear θ′ = 0.06 + 0.4·θ².
- **Used in:** `Mouth.cpp:45`, `:47`, `:59` (held); `docs/handoff/coast.md:27`, `:68`.

## Currents, estuaries, and emergent water vortices

### Parker 2007: principal lunar tidal constituent

Parker, B. B. (2007). *Tidal Analysis and Prediction*. NOAA Special Publication NOS CO-OPS 3. https://tidesandcurrents.noaa.gov/publications/Tidal_Analysis_and_Predictions.pdf
- **Model:** M2 period of about 12.42 hours. A local idealized tidal-current constituent uses the astronomical calendar.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`, `@engine/src/game/fn/GameWater.cpp`.

### Gaspar and Ponte 1997 — inverse barometer

Gaspar, P., Ponte, R. M. (1997). Relation between sea level and barometric pressure determined from altimeter data and model simulations. *Journal of Geophysical Research: Oceans* 102(C1), 961–971. [doi:10.1029/96JC02920](https://doi.org/10.1029/96JC02920).
- **Model:** Eq. 1 gives the equilibrium displacement `−(p − p̄)/(ρg)`. The local live-water model substitutes the bulk atmospheric reference for the instantaneous ocean-area mean and projects the anomaly to the standing water interface with the weather scale height. It bounds the displacement and omits time-dependent storm surge and ocean-basin redistribution.
- **Used in:** `@simulation/src/water/fn/Waves.cpp`, `@engine/src/game/fn/GameWater.cpp`, `@engine/src/water/fn/CoastalWaves.cpp`.

### Ekman 1905; Gill 1982: wind-driven surface drift and Ekman upwelling
Ekman, V. W. (1905). On the influence of the Earth's rotation on ocean-currents. *Arkiv för Matematik, Astronomi och Fysik* 2(11), 1–52.

Gill, A. E. (1982). *Atmosphere–Ocean Dynamics*. Academic Press, International Geophysics Series Vol. 30, §9.3, ISBN 978-0-12-283522-3.
- **Model:** idealized wind-driven surface current with opposite deflection in the two hemispheres (`WaterFlow.cpp`), and upper-ocean vertical eddy viscosity $A_z = 0.01\text{ m}^2/\text{s}$ setting Ekman depth $D_E = \sqrt{2 A_z / |f|}$ and equatorial mixed-layer viscous friction $r_E = 2 A_z / H_m^2$ for regularized Ekman transport and upwelling (`SphereOcean.cpp`).
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`, `@simulation/src/sphere/fn/SphereOcean.cpp`.

### Large and Pond 1981; Powell, Vickery and Reinhold 2003: sea-surface wind stress and hurricane drag saturation
Large, W. G., Pond, S. (1981). Open ocean momentum flux measurements in moderate to strong winds. *Journal of Physical Oceanography* 11(3), 324–336. [doi:10.1175/1520-0485(1981)011<0324:OOMFMI>2.0.CO;2](https://doi.org/10.1175/1520-0485(1981)011<0324:OOMFMI>2.0.CO;2)

Powell, M. D., Vickery, P. J., Reinhold, T. A. (2003). Reduced drag coefficient for high wind speeds in tropical cyclones. *Nature* 422, 279–283. [doi:10.1038/nature01481](https://doi.org/10.1038/nature01481)
- **Model:** piecewise neutral ocean drag coefficient $C_D(U_{10}) = 1.2\times 10^{-3}$ ($U_{10} \le 11\text{ m/s}$), $(0.49 + 0.065\,U_{10})\times 10^{-3}$ ($11 < U_{10} \le 25\text{ m/s}$; Large & Pond Eq. 14), capped at the Category-1 hurricane drag-saturation speed $U_{\text{sat}} = 33\text{ m/s}$ (Powell et al. 2003).
- **Used in:** `@simulation/src/sphere/fn/SphereOcean.cpp`.

### Stommel 1948, 1961; Vallis 2017: westward intensification and thermohaline overturning
Stommel, H. (1948). The westward intensification of wind-driven ocean currents. *Transactions, American Geophysical Union* 29(2), 202–206. [doi:10.1029/TR029i002p00202](https://doi.org/10.1029/TR029i002p00202)

Stommel, H. (1961). Thermohaline convection with two stable regimes of flow. *Tellus* 13(2), 224–230. [doi:10.3402/tellusa.v13i2.9491](https://doi.org/10.3402/tellusa.v13i2.9491)

Vallis, G. K. (2017). *Atmospheric and Oceanic Fluid Dynamics* (2nd ed.). Cambridge University Press, §19.1, ISBN 978-1-107-06550-5.
- **Model:** barotropic vorticity balance $-r\nabla^2\psi - \beta\partial\psi/\partial x = -(\nabla\times\boldsymbol{\tau})_r / (\rho_0 H)$ with physical mesh-independent western boundary layer width $L_S = 100\text{ km}$ ($r = L_S \beta_{\text{mid}}$), coupled with thermal-haline buoyancy overturning.
- **Used in:** `@simulation/src/sphere/fn/SphereOcean.cpp`.

### Manning 1890; Chow 1959: open-channel river flow
Manning, R. (1890). On the flow of water in open channels and pipes. *Transactions of the Institution of Civil Engineers of Ireland* 20, 161–207.

Chow, V. T. (1959). *Open-Channel Hydraulics*. McGraw-Hill, New York. ISBN 978-0-07-010776-2.
- **Model:** uniform open-channel river velocity `v = (1/n)·R_h^(2/3)·S^(1/2)` (natural gravel/cobble bed roughness `n ≈ 0.035`) using the free-surface gradient and the wet depth as hydraulic radius in the wide-channel approximation. Resolved discharge caps the flux. Froude number compares speed with the shallow-water gravity wave speed.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`, `@engine/src/game/fn/Player.cpp`, `@render/shader/common/WaterWaves.slang`.

### Chanson 2009 — contact aeration

Chanson, H. (2009). Similitude and scale effects of air entrainment in hydraulic jumps. *Journal of Hydraulic Research* 47(1), 20–29. [doi:10.1080/00221686.2008.9521841](https://doi.org/10.1080/00221686.2008.9521841).
- **Model:** an optical proxy for aeration at resolved obstructions from the incoming normal velocity removed at a closed wet face. Its Froude ratio and absolute speed gate the effect. The proxy does not resolve air bubbles or the geometry of a hydraulic jump.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`.

### Loose bed sediment optics

The Manning shear estimate uses Chow 1959 above and the onset scale follows [Shields 1936](landscape.md#shields-1936-the-critical-shear-stress-of-a-grain). Silt, soil and sand use representative grain sizes and bounded optical source strengths. The thresholds and source strengths map strong mobilization to visible suspended fines. They are not measured concentrations or sediment transport rates.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`.

### Geyer and MacCready 2014: estuarine circulation and river plumes
Geyer, W. R., MacCready, P. (2014). The estuarine circulation. *Annual Review of Fluid Mechanics* 46, 175–197. doi:10.1146/annurev-fluid-010313-141302
- **Model:** multi-pass advective freshwater & suspended-sediment plume mixing across river mouths, shifting per-pixel Beer-Lambert absorption and scatter from clear ocean to mineral-rich outflow.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`, `@render/shader/water/Water.frag.slang`.

### Okubo 1970; Weiss 1991: legacy coherent eddy detection
Okubo, A. (1970). Horizontal dispersion of floatable particles in the vicinity of velocity singularities such as convergences. *Deep-Sea Research* 17(3), 445–454. doi:10.1016/0011-7471(70)90059-8

Weiss, J. (1991). The dynamics of enstrophy transfer in two-dimensional hydrodynamics. *Physica D: Nonlinear Phenomena* 48(2–3), 273–294. doi:10.1016/0167-2789(91)90088-Q
- **Model:** previous eddy classification from current vorticity and strain. The live grid retains its curl as a diagnostic.

### Rankine 1858; Oseen 1912; Lamb 1932; Burgers 1948: legacy shader vortex profile
Rankine, W. J. M. (1858). *A Manual of Applied Mechanics*. Richard Griffin and Co., London.

Oseen, C. W. (1912). Über die Wirbelbewegung in einer reibenden Flüssigkeit. *Arkiv för Matematik, Astronomi och Fysik* 7(14), 1–13.

Lamb, H. (1932). *Hydrodynamics*, 6th ed. Cambridge University Press, Cambridge.

Burgers, J. M. (1948). A mathematical model illustrating the theory of turbulence. *Advances in Applied Mechanics* 1, 171–199. doi:10.1016/S0065-2156(08)70100-5
- **Model:** previous analytic spiral flow and funnel shading.

### Vatistas, Kozel and Mih 1991: smooth algebraic vortex core

Vatistas, G. H., Kozel, V., Mih, W. C. (1991). A simpler model for concentrated vortices. *Experiments in Fluids* 11, 73–76. doi:10.1007/BF00198434
- **Model:** Rational vortex core at `n=1`. The water model derives a free-surface depression and normal consistent with radial balance in the core and tapers a finite region of influence.
- **Used in:** `@simulation/src/water/fn/WaterFlow.cpp`.
- **Checked by:** `@simulation/test/Waves.cpp`.

### Sunamura 1992; Trenhaile 2000: wave-cut shore platform sheltering
Sunamura, T. (1992). *Geomorphology of Rocky Coasts*. John Wiley & Sons, Chichester. ISBN 978-0-471-91775-5.

Trenhaile, A. S. (2000). Modeling the development of wave-cut shore platforms. *Marine Geology* 166(1–4), 163–178. doi:10.1016/S0025-3227(00)00013-X
- **Model:** wave energy attenuates across an equilibrium shallow rock shore platform (~75% steady bed-friction shelter factor over geological intervals), keeping rocky cliff retreat step-size-invariant while unconsolidated sediment remains freely mobile.
- **Used in:** `@simulation/src/sphere/fn/SphereCoast.cpp` (`volumeAfter`).

### Mulder and Syvitski 1995; Mulder et al. 2003; Meiburg and Kneller 2010; Harris and Whiteway 2011: hyperpycnal turbidity currents and submarine canyons
Mulder, T., Syvitski, J. P. M. (1995). Turbidity currents generated at river mouths during exceptional discharges to the world oceans. *The Journal of Geology* 103(3), 285–299. [doi:10.1086/629747](https://doi.org/10.1086/629747)

Ferguson, R. I. (1986). River loads underestimated by rating curves. *Water Resources Research* 22(1), 74–76. [doi:10.1029/WR022i001p00074](https://doi.org/10.1029/WR022i001p00074)

Syvitski, J. P. M., Morehead, M. D., Bahr, D. B., Mulder, T. (2000). Estimating fluvial sediment transport: The rating parameters. *Water Resources Research* 36(9), 2747–2760. [doi:10.1029/2000WR900133](https://doi.org/10.1029/2000WR900133)

Mulder, T., Syvitski, J. P. M., Migeon, S., Faugères, J.-C., Savoye, B. (2003). Marine hyperpycnal flows: initiation, behavior and related deposits. A review. *Marine and Petroleum Geology* 20(6–8), 861–882. doi:10.1016/j.marpetgeo.2003.01.003

Bagnold, R. A. (1962). Auto-suspension of transported sediment; turbidity currents. *Proceedings of the Royal Society of London. Series A* 265(1322), 315–319. [doi:10.1098/rspa.1962.0012](https://doi.org/10.1098/rspa.1962.0012)

Mulder, T., Alexander, J. (2001). The physical character of subaqueous sedimentary density flows and their deposits. *Sedimentology* 48(2), 269–299. [doi:10.1046/j.1365-3091.2001.00360.x](https://doi.org/10.1046/j.1365-3091.2001.00360.x)

Akiyama, J., Stefan, H. G. (1984). Plunging flow into a reservoir: Theory. *Journal of Hydraulic Engineering* 110(4), 484–499. [doi:10.1061/(ASCE)0733-9429(1984)110:4(484)](https://doi.org/10.1061/(ASCE)0733-9429(1984)110:4(484))

Meiburg, E., Kneller, B. (2010). Turbidity currents and their deposits. *Annual Review of Fluid Mechanics* 42, 135–156. [doi:10.1146/annurev-fluid-121108-145618](https://doi.org/10.1146/annurev-fluid-121108-145618)

Harris, P. T., Whiteway, T. (2011). Global distribution of large submarine canyons: Geomorphic differences between active and passive continental margins. *Marine Geology* 285(1–4), 69–86. doi:10.1016/j.margeo.2011.05.008

Parker, G., Fukushima, Y., Pantin, H. M. (1986). Self-accelerating turbidity currents. *Journal of Fluid Mechanics* 171, 145–181. [doi:10.1017/S0022112086001404](https://doi.org/10.1017/S0022112086001404)

Pirmez, C., Imran, J. (2003). Reconstruction of turbidity currents in Amazon Channel. *Marine and Petroleum Geology* 20(6–8), 823–849. doi:10.1016/j.marpetgeo.2003.03.005
- **Model:** river-fed hyperpycnal turbidity currents plunge when daily suspended sediment concentration exceeds the critical threshold $C_{\text{crit}}$ overcoming the freshwater-to-seawater density deficit (capped at Bagnold's ~9% volume auto-suspension ceiling `~250 kg/m³`, Mulder & Alexander 2001). Exact log-normal daily concentration statistics (Ferguson 1986 Table 1 $\sigma = 0.75$; Syvitski et al. 2000) compute flood time duty $P(C \ge C_{\text{crit}})$, hyperpycnal sediment-mass share $f_{\text{hyper}}$, and conditional flood concentration $E[C \mid C \ge C_{\text{crit}}]$ continuously without any heuristic power curve. Critical densimetric Froude plunge depth $H = (Q_s / (W_c \sqrt{g'}))^{2/3}$ (Akiyama & Stefan 1984; Meiburg & Kneller 2010), Parker et al. (1986) equilibrium velocity $U = \sqrt{g' H S / C_D}$ and Eq. 12 Bagnold auto-suspension criterion $U S / w_s > 1$ alongside Shields (1936) critical shear stress, unified Stock & Montgomery (1999) stream-power incision efficiency with Sklar & Dietrich (2001) mudstone-to-bedrock tensile-strength ratio, and Ferguson & Church (2004) $25\,\mu\text{m}$ fine-silt settling velocity govern canyon incision and turbidite fan deposition (<= 1,500 km).
- **Used in:** `@simulation/src/sphere/fn/SphereRivers.cpp` (`erodeSphereSurface`).

### Young 1999; Pierson and Moskowitz 1964; Shannon 1949; Holthuijsen 2007: global ocean swell fetch and Nyquist ray sampling
Young, I. R. (1999). Seasonal variability of the global ocean wind and wave climate. *International Journal of Climatology* 19(9), 931–950. [doi:10.1002/(SICI)1097-0088(199907)19:9<931::AID-JOC412>3.0.CO;2-O](https://doi.org/10.1002/(SICI)1097-0088(199907)19:9<931::AID-JOC412>3.0.CO;2-O)

Pierson, W. J., Jr., Moskowitz, L. (1964). A proposed spectral form for fully developed wind seas based on the similarity theory of S. A. Kitaigorodskii. *Journal of Geophysical Research* 69(24), 5181–5190. [doi:10.1029/JZ069i024p05181](https://doi.org/10.1029/JZ069i024p05181)

Shannon, C. E. (1949). Communication in the presence of noise. *Proceedings of the IRE* 37(1), 10–21. [doi:10.1109/JRPROC.1949.232969](https://doi.org/10.1109/JRPROC.1949.232969)
- **Model:** distant storm tracks radiate background ocean swell (see also Holthuijsen 2007 and Hasselmann et al. 1973 above) onto leeward open-ocean coastlines whenever open-basin fetch exceeds the Pierson–Moskowitz / JONSWAP fully developed wind-sea fetch $F_{\text{PM}} = U^2\,\text{FullSea}^2/\text{FetchGrowth}$ beyond the immediate coastal cell. Great-circle fetch rays sample the Voronoi mesh at the Nyquist step $\Delta s = 0.5\,h$.
- **Used in:** `@simulation/src/sphere/fn/SphereCoast.cpp` (`cachedFetchSegments`, `traceSwellFetch`, `erodeSphereCoasts`).

The critical Shields stress the mouth uses is credited under [landscape](landscape.md).
