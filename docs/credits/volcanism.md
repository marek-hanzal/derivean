# Credits: volcanism

Part of [Credits](../credits.md); the entry format is explained there. Earth's eruption rates the planet is compared with are listed here, beside the models they check.

## Lava, chambers and eruptions

### Composition of the mantle, melts and solid products

McDonough, W. F., Sun, S.-s. (1995). The composition of the Earth. *Chemical Geology* 120(3–4), 223–253. doi:10.1016/0009-2541(94)00140-4

Rooyakkers, S. M., Stix, J., Berlo, K., Morgavi, D., Petrelli, M., Rusiecka, M. K., Barker, S. J., Charlier, B. L. A., Neave, D. A., Vetere, F. P., Perugini, D. (2022). Rifting and recharge as triggers of the mixed basalt–rhyolite Halarauður ignimbrite eruption (Krafla, Iceland). *Contributions to Mineralogy and Petrology* 177, 32. doi:10.1007/s00410-021-01881-7

Le Bas, M. J., Le Maitre, R. W., Streckeisen, A., Zanettin, B. (1986). A chemical classification of volcanic rocks based on the total alkali–silica diagram. *Journal of Petrology* 27(3), 745–750. doi:10.1093/petrology/27.3.745

Sossi, P. A., Eggins, S. M., Nesbitt, R. W., Nebel, O., Hergt, J. M., Campbell, I. H., O'Neill, H. St C., Van Kranendonk, M., Davies, D. R. (2016). Petrogenesis and geochemistry of Archean komatiites. *Journal of Petrology* 57(1), 147–184. doi:10.1093/petrology/egw004

Giordano, D., Russell, J. K., Dingwell, D. B. (2008). Viscosity of magmatic liquids: A model. *Earth and Planetary Science Letters* 271(1–4), 123–134. doi:10.1016/j.epsl.2008.03.038

- **Model:** the seed varies the bulk silicate reference near 45 wt% SiO₂ in McDonough and Sun's Table 4. Local primordial thermal state sets the melt fraction and an equilibrium mass balance sets the magma's silica content. Eruptible melt in crustal arcs combines locally available mafic recharge and felsic crustal melt by mass, following the two-component interpretation of the Krafla observations. Mobile lava transports the silica mass fraction through each flux. Composition and cooling modify rheology, and subalkaline silica thresholds determine the dry extrusive rock after cooling.
- **Used in:** `@simulation/src/sphere/fn/MagmaComposition.cpp`, `GeoSites.cpp`, `SphereRasterize.cpp`, `SphereQuery.cpp`, and `VolcanicFlowStep.cpp` in the same directory.
- **Approximations:** the source tracks one oxide and uses effective partition and melt-access coefficients. The primitive low-silica end member assumes Mg-rich bulk silicate material. Crystallization spans an effective interval. New material properties interpolate the existing rock palette and use the komatiite research for its high-temperature end. Flow composition is mass-weighted using a fixed dense-rock reference density and cell-scale homogenization. The viscosity law uses a reduced composition dependence with the current Bingham parameters.

### Vertical cooling, wind and ice contact

Harris, A. J. L., Dehn, J., James, M. R., Hamilton, C., Herd, R., Lodato, L., Steffke, A. (2007). Pāhoehoe flow cooling, discharge, and coverage rates from thermal image chronometry. *Geophysical Research Letters* 34, L19303. doi:10.1029/2007GL030791

Keszthelyi, L., Harris, A. J. L., Dehn, J. (2003). Observations of the effect of wind on the cooling of active lava flows. *Geophysical Research Letters* 30(19), 1989. doi:10.1029/2003GL017994

Oddsson, B., Gudmundsson, M. T., Sonder, I., Zimanowski, B., Schmid, A. (2016). Experimental studies of heat transfer at the dynamic magma ice/water interface: Application to subglacially emplaced lava. *Journal of Geophysical Research: Solid Earth* 121, 2301–2311. doi:10.1002/2016JB012865

- **Model:** outer nodes cool through radiation, wind, rain and contact, while the core supplies energy by conduction. The state includes sensible heat and latent heat through crystallization. The basal boundary exchanges energy with rock, water, or a finite local ice layer, whose loss uses the enthalpy of warming and melting it. Intact crust over primordial melt uses the same √t Stefan front and the 0.7 mm²/s diffusivity and 0.421 parameter from the thermal imagery model.
- **Used in:** `@simulation/src/sphere/fn/MeltHeat.cpp`, `MagmaComposition.cpp`, `@engine/src/granular/fn/ViscousLava.cpp` and the live lava solver.
- **Approximations:** three vertical temperatures replace distributed heat transport. Wind and liquid boundary coefficients and core properties are effective model parameters. The primordial lid uses a convective exposure-time estimate while the geological clock owns bulk cooling.

### Johnson and Aster 2005, Sciotto et al. 2011, and Lopez et al. 2013

Johnson, J. B., Aster, R. C. (2005). Relative partitioning of acoustic and seismic energy during Strombolian eruptions. *Journal of Volcanology and Geothermal Research* 148, 334–354. doi:10.1016/j.jvolgeores.2005.05.002

Sciotto, M., Cannata, A., Di Grazia, G., Gresta, S., Privitera, E., Spina, L. (2011). Seismoacoustic investigations of paroxysmal activity at Mt. Etna volcano: New insights into the 16 November 2006 eruption. *Journal of Geophysical Research: Solid Earth* 116, B09301. doi:10.1029/2010JB008138

Lopez, T., Fee, D., Prata, F., Dehn, J. (2013). Characterization and interpretation of volcanic activity at Karymsky Volcano, Kamchatka, Russia, using observations of infrasound, volcanic emissions, and thermal imagery. *Geochemistry, Geophysics, Geosystems* 14, 5106–5127. doi:10.1002/2013GC004817

- **Model:** invert Johnson and Aster's hemispherical energy integrals to estimate peak pressure and ground velocity from radiated energy. Use Sciotto et al.'s 1800 m/s and 2500 kg/m³ edifice parameters, and approximate the impulsive opening and subsequent sustained emissions observed at Karymsky.
- **Used in:** `@engine/src/game/fn/GameVolcano.cpp`.
- **Approximations:** 1% and 0.3% of opening energy couple into air and rock. The half-sine envelope, pressure cap and 32 km playback range are game parameters. Air speed uses local temperature. Ground propagation ignores site-specific scattering. The audible effect uses filtered recordings already credited in [Audio](audio.md).

### Hulme 1974: lava as a Bingham body
Hulme, G. (1974). The interpretation of lava flow morphology. *Geophysical Journal of the Royal Astronomical Society* 39(2), 361–383. doi:10.1111/j.1365-246X.1974.tb05460.x
- **Model:** a flow stops where its depth no longer exceeds yield / (ρ g sin α) on a slope (his eq. 14) and spreads on level ground until h² = yield · w (eq. 12); yield strengths of stopped flows from his table 3; the test reads his tables 2 and 3.
- **Used in:** `@simulation/src/volcanic/fn/Volcanic.hpp:42`, `:44`, `:45`; `@simulation/src/volcanic/constant/Rheology.hpp:23`; `@engine/src/granular/fn/ViscousLava.cpp`; `docs/handoff/volcanic.md:33`.
- **Checked by:** `@simulation/test/VolcanicPile.cpp:126` against the flows he measured (Mauna Loa 1942, Etna 1966, Hekla 1947, Parícutin 1945).
- **Approximations:** his density 2000 kg/m³ is kept for the yield values (`Rheology.hpp:23`).

### Huppert and Woods 2002: chamber compressibility
Huppert, H. E., Woods, A. W. (2002). The role of volatiles in magma chamber dynamics. *Nature* 420(6915), 493–495. doi:10.1038/nature01211
- **Model:** how much a chamber can take before it erupts, from the compressibility of wall and magma (gas-poor basalt about 2 × 10⁻¹⁰ /Pa, gas-rich andesite 1 × 10⁻⁹ /Pa).
- **Used in:** `@simulation/src/volcanic/fn/Chamber.cpp`, `@simulation/src/sphere/fn/VolcanicSource.cpp`, `docs/handoff/volcanic.md`.
- **Spherical approximation:** geologic plate and melt fields select a reservoir and its supply. The interior geometry, effective catchment section and 5 MPa failure head are game parameters. The supply stays fixed on a gameplay calendar. The released overpressure work is derived from the same chamber volume that governs eruption timing.

### Roche and Druitt 2001; Geyer, Folch and Martí 2006: when a caldera collapses
Roche, O., Druitt, T. H. (2001). Onset of caldera collapse during ignimbrite eruptions. *Earth and Planetary Science Letters* 191(3–4), 191–202. doi:10.1016/S0012-821X(01)00428-9

Geyer, A., Folch, A., Martí, J. (2006). Relationship between caldera collapse and magma chamber withdrawal: an experimental approach. *Journal of Volcanology and Geothermal Research* 157(4), 375–386. doi:10.1016/j.jvolgeores.2006.05.001
- **Model:** the roof goes down as one block once 0.1 to 0.4 of the chamber has erupted (0.3 used), and only over a chamber wide against its depth.
- **Used in:** `@simulation/src/volcanic/fn/Chamber.cpp:33`.

### Mogi 1958: uplift over a filling chamber
Mogi, K. (1958). Relations between the eruptions of various volcanoes and the deformations of the ground surfaces around them. *Bulletin of the Earthquake Research Institute, University of Tokyo* 36(2), 99–134. doi:10.15083/0000033924
- **Model:** a point source of volume at depth d lifts the ground above it by (1 − ν) ΔV / (π d²).
- **Used in:** `@simulation/src/volcanic/fn/Unrest.cpp:38`, `:39` (cited by name only).

### Box and Muller 1958: normal draws
Box, G. E. P., Muller, M. E. (1958). A note on the generation of random normal deviates. *The Annals of Mathematical Statistics* 29(2), 610–611. doi:10.1214/aoms/1177706645
- **Model:** a normal draw with its whole tail, so the rare great eruption can occur.
- **Used in:** `@simulation/src/volcanic/fn/Chamber.cpp:58`.

### Mastin et al. 2009: eruption column height
Mastin, L. G., Guffanti, M., Servranckx, R., et al. (2009). A multidisciplinary effort to assign realistic source parameters to models of volcanic ash-cloud transport and dispersion during eruptions. *Journal of Volcanology and Geothermal Research* 186(1–2), 10–21. doi:10.1016/j.jvolgeores.2009.01.008
- **Model:** column height against the rate of dense rock through the vent ($H \approx 2.0\,V_{\mathrm{DRE}}^{0.241}$ km).
- **Used in:** `@simulation/src/sphere/fn/VolcanicSource.cpp` (`plinianColumnOf`); `@simulation/src/volcanic/fn/Outbreak.cpp`; `docs/handoff/volcanic.md`.

### Mastin 2014 and Mastin and Van Eaton 2020: vent and young umbrella
Mastin, L. G. (2014). Testing the accuracy of a 1-D volcanic plume model in estimating mass eruption rate. *Journal of Geophysical Research: Atmospheres* 119(5), 2474–2495. doi:10.1002/2013JD020604

Mastin, L. G., Van Eaton, A. R. (2020). Comparing simulations of umbrella-cloud growth and ash transport with observations from Pinatubo, Kelud, and Calbuco volcanoes. *Atmosphere* 11(10), 1038. doi:10.3390/atmos11101038

- **Model:** magma specific heat 1000 J/(kg K), andesitic source temperature 1173 K and vent velocity 200 m/s from Mastin's range. Neutral buoyancy below the top, radial growth proportional to $t^{2/3}$, entrained volume flux from eruption rate and weaker umbrellas in stronger wind from Mastin and Van Eaton's equations 1–2.
- **Used in:** `@simulation/src/sphere/fn/VolcanicSource.cpp`, `@simulation/src/sphere/fn/VolcanicOptics.cpp`.
- **Approximations:** Brunt–Väisälä stratification $N$ is sampled locally from `SpectralAir` across the neutral buoyancy layer, and local air density $\rho(P, T)$ and saturation specific humidity $q_{\text{sat}}(T, P)$ (IAPWS above $273.16\text{ K}$, Murphy & Koop 2005 ice sublimation below $273.16\text{ K}$) drive Gaussian plume thermal and vapour entrainment from explosive tephra flux.

### Schwaiger, Denlinger and Mastin 2012 and Van Eaton et al. 2015: ash transport and fallout
Schwaiger, H. F., Denlinger, R. P., Mastin, L. G. (2012). Ash3d: A finite-volume, conservative numerical model for ash transport and tephra deposition. *Journal of Geophysical Research: Solid Earth* 117, B04204. doi:10.1029/2011JB008968

Van Eaton, A. R., Mastin, L. G., Herzog, M., Schwaiger, H. F., Schneider, D. J., Wallace, K. L., Clarke, A. B. (2015). Hail formation triggers rapid ash aggregation in volcanic plumes. *Nature Communications* 6, 7860. doi:10.1038/ncomms8860

- **Model:** conserve emitted particle mass through advection, diffusion, vertical settling and fallout. Wet ash aggregation can substantially accelerate removal in rain-bearing plumes.
- **Used in:** `@simulation/src/sphere/constant/VolcanicAsh.hpp`, `@simulation/src/sphere/fn/VolcanicAsh.cpp`, `@simulation/src/sphere/fn/VolcanicFall.cpp`.
- **Approximations:** Lagrangian Gaussian puffs, three effective size classes with fixed terminal velocities and mass shares, an altitude-limited precipitation scavenging rate, and topographic interception at the representative trajectory. Optical coefficients are effective size-class values, from projected particle area at the class density. The weather grid sees average optical depth, while the surface sees the local ash distribution.

### Grosse and Kervyn 2018: shield and stratovolcano shapes
Grosse, P., Kervyn, M. (2018). Morphometry of terrestrial shield volcanoes. *Geomorphology* 304, 1–14. doi:10.1016/j.geomorph.2017.12.017

- **Model:** broad, low-gradient shield profiles and taller, steeper cone profiles for viscous magma. The summit geometry uses a compact rim and crater profile.
- **Used in:** `@simulation/src/sphere/fn/VolcanicTerrain.cpp`.
- **Approximation:** the spherical edifice is an analytic proxy for accumulated historical products. It is anchored to a mapped magmatic province and shares the crater floor with the live release. The separate planar replay retains its own emplacement history.

### Hawaiian Volcano Observatory 2015: scale of a basaltic shield vent
Hawaiian Volcano Observatory (2015). [Volcano Watch — Plumbing the depths of Pu‘u ‘Ō‘ō](https://www.usgs.gov/observatories/hvo/news/volcano-watch-plumbing-depths-puu-oo). U.S. Geological Survey.
- **Reference data:** the Pu‘u ‘Ō‘ō shield overlay carried a roughly 240 m-wide, 30 m-deep active pit nested inside an older filled crater. It provides a scale for ordinary basaltic source pits apart from calderas.
- **Used in:** `@simulation/src/sphere/fn/VolcanicTerrain.cpp`. Vent pit radius and depth are geometric calibrations at this order of magnitude. Local terrain and supplied volume determine whether lava ponds or overflows.

### Settle 1978: plumes over flowing lava
Settle, M. (1978). Volcanic eruption clouds and the thermal power output of explosive eruptions. *Journal of Volcanology and Geothermal Research* 3(3–4), 309–324. doi:10.1016/0377-0273(78)90041-0
- **Model:** a plume rises on the share of its heat that goes into the air.
- **Used in:** `@simulation/src/volcanic/fn/Outbreak.cpp:29`; `docs/handoff/volcanic.md:23`.

### Harris and Rowland 2001: terrain-guided lava and heat loss
Harris, A. J. L., Rowland, S. K. (2001). FLOWGO: a kinematic thermo-rheological model for lava flowing in a channel. *Bulletin of Volcanology* 63(1), 20–44. doi:10.1007/s004450000120
- **Model:** gravity-driven flow with the Bingham yield and velocity closure, cooling-dependent viscosity and suppression of mobility as the core crystallizes.
- **Used in:** `@simulation/src/sphere/fn/VolcanicFlowStep.cpp` and `VolcanicTransport.cpp`.
- **Approximations:** a 96 m local cell carries the bulk amount. Thin lava has a narrower effective hydraulic section. Conservative downhill fluxes and cell contact replace a resolved channel free surface. Settled strata use the cell's aggregate material and eruption order. The model does not excavate or assimilate the entire substrate into the melt.

### Kelfoun 2011: dense pyroclastic current resistance
Kelfoun, K. (2011). Suitability of simple rheological laws for the numerical simulation of dense pyroclastic flows and long-runout volcanic avalanches. *Journal of Geophysical Research: Solid Earth* 116, B08209. doi:10.1029/2010JB007622
- **Model:** topographic head, basal resistance and dissipation govern runout and deposition of dense currents. The initial collapse makes finite kinetic head available at the vent, so deep craters can trap weak currents while others cross the rim.
- **Used in:** `@simulation/src/sphere/fn/VolcanicFlow.cpp` and `VolcanicFlowStep.cpp`.
- **Approximations:** a conservative cell-to-cell head model with drag, speed cap and unresolved millimetre tails that settle locally. Dense and dilute phases are represented separately. The fraction lofted into the ash system is debited before the basal current is fed. Export at a local chart limit is booked separately. Neighboring charts account for one another's settled topography.

### Tsang et al. 2019, WoldeGabriel et al. 1999 and Kokelaar 1986: substrate change and quenching
Tsang, S. W. R., Lindsay, J. M., Coco, G., Wysocki, R., Lerner, G. A., Rader, E., Turner, G. M., Kennedy, B. (2019). The heating of substrates beneath basaltic lava flows. *Bulletin of Volcanology* 81, 68. doi:10.1007/s00445-019-1320-y

WoldeGabriel, G., Keating, G. N., Valentine, G. A. (1999). Effects of shallow basaltic intrusion into pyroclastic deposits, Grants Ridge, New Mexico, USA. *Journal of Volcanology and Geothermal Research* 92(3–4), 389–411. doi:10.1016/S0377-0273(99)00087-6

Kokelaar, P. (1986). Magma-water interactions in subaqueous and emergent basaltic volcanism. *Bulletin of Volcanology* 48, 275–289. doi:10.1007/BF01081756

- **Model:** represent the time- and depth-dependent base heating of the material actually beneath hot lava. A finite layer of soil or suitable rock changes material only after an appropriate temperature and contact time. Surface water quenches incoming lava and can leave fragmented glassy rock.
- **Used in:** `@simulation/src/sphere/fn/VolcanicDeposit.cpp`, `VolcanicCooling.cpp`, `VolcanicFlowStep.cpp`, `SphereQuery.cpp`, and the baked earth and hornfels material definitions.
- **Approximations:** effective basal contact temperature and residence in a diffusive half-space. The material gates and mechanical properties of altered material are representative parameters. The source grid uses the most recent resolved atmosphere that precedes the flow step. A time jump with missing weather snapshots can use an older atmosphere than continuous play. The local ice mask supplies a finite melting-energy sink and is lowered by the corresponding amount. Subsurface fluid transport and steam production from ground ice are outside this solver.

### Mastin, Van Eaton and Schwaiger 2020: tephra deposit density
Mastin, L. G., Van Eaton, A., Schwaiger, H. F. (2020). A probabilistic assessment of tephra-fall hazards at Hanford, Washington, from a future eruption of Mount St. Helens. *U.S. Geological Survey Open-File Report* 2020–1133. doi:10.3133/ofr20201133
- **Model:** measured volcanic ash deposits span large density ranges. A nominal bulk deposit density of 1250 kg/m³ is within values reported for Chaitén and rain-compacted Mount St. Helens ash. The fine grain size of 60 μm represents the finer fraction of the 1980 Mount St. Helens deposit.
- **Used in:** `@simulation/src/material/definition/VolcanicAsh.hpp`.

### Harlow 1991, NASA Earth Observatory 2019, and Decker 2025: live eruption photographs
Harlow, D. H. (1991). [The June 12, 1991 eruption column from Mount Pinatubo](https://www.usgs.gov/media/images/june-12-1991-eruption-column-mount-pinatubo). U.S. Geological Survey.

Expedition 59 Crew and Voiland, A. (2019). [Raikoke Erupts](https://science.nasa.gov/earth/earth-observatory/raikoke-erupts-145226/), photograph ISS059-E-119250. NASA Earth Observatory.

Decker, M. (2025). [December 23, 2025 — Kīlauea episode 39](https://www.usgs.gov/media/images/december-23-2025-kilauea-episode-39). Hawaiian Volcano Observatory, U.S. Geological Survey.

- **Visual reference:** Pinatubo and Raikoke show the rolling convective stem, widening transition, higher overshoot and lower spreading umbrella. Kīlauea shows orange vent light illuminating nearby fog at night.
- **Used in:** `@render/shader/fx/VolcanoPlume.frag.slang` and `@render/shader/common/Volcano.slang`. The game uses procedural noise textures and an effective visible fraction of released heat for scene lighting.

### HVO 2018, Cole 1997, Swanson 1980: flowing lava and pyroclastic currents
Hawaiian Volcano Observatory (2018). [Kīlauea Volcano — Lava Flows from Fissure 8](https://www.usgs.gov/media/images/kilauea-volcano-lava-flows-fissure-8). U.S. Geological Survey.

Cole, P. (1997). [Soufrière Hills pyroclastic current, 25 June 1997](https://volcano.si.edu/gallery/ShowImage.cfm?photo=GVP-06191). Montserrat Volcano Observatory photograph, Smithsonian Global Volcanism Program.

Swanson, D. (1980). [Mount St. Helens in eruption, May 18, 1980](https://www.usgs.gov/media/videos/mount-st-helens-eruption-may-18-1980). Cascades Volcano Observatory, U.S. Geological Survey.

- **Visual reference:** incandescent gaps in dark cooling surface plates; dense near-ground currents with a darker base and pale, rolling billows above. The renderer projects occupied cells and optical depth from live simulation. Procedural turbulence and the display height of the dilute collar are visual approximations. No reference media is included in the game.
- **Used in:** `@render/shader/terrain/Lava.frag.slang`, `@render/shader/fx/PyroclasticCurrent.frag.slang`, `@render/src/weather/fn/FlowField.cpp`.

### Smith 1960: welding of ash-flow sheets
Smith, R. L. (1960). Zones and zonal variations in welded ash flows. *U.S. Geological Survey Professional Paper* 354-F, 149–159. doi:10.3133/pp354F
- **Model:** a densely welded zone forms only once a sheet is some ten to twenty metres thick.
- **Used in:** `@simulation/src/volcanic/fn/Volcanic.hpp:52`; `docs/handoff/volcanic.md:80`.

## Sizes and rates on Earth

### Newhall and Self 1982: the Volcanic Explosivity Index
Newhall, C. G., Self, S. (1982). The volcanic explosivity index (VEI): an estimate of explosive magnitude for historical volcanism. *Journal of Geophysical Research* 87(C2), 1231–1238. doi:10.1029/JC087iC02p01231
- **Model:** the approximate VEI by bulk ejecta volume for spherical eruption telemetry and the planar survey.
- **Used in:** `@simulation/src/sphere/fn/VolcanicSource.cpp`; `@simulation/tool/VolcanicSurvey.cpp`.

### Simkin and Siebert 1994: Volcanoes of the World
Simkin, T., Siebert, L. (1994). *Volcanoes of the World*, 2nd ed. Geoscience Press, Tucson; continued online by the Smithsonian Global Volcanism Program, https://volcano.si.edu/ (unverified: edition and publisher)
- **Reference data:** recurrence of eruptions of a VEI or more on Earth, two weeks for VEI 2 to about 750 years for VEI 7.
- **Used in:** `@simulation/tool/VolcanicSurvey.cpp:30` (the survey compares the planet with these rates).

### Crisp 1984; White, Crisp and Spera 2006: magma output
Crisp, J. A. (1984). Rates of magma emplacement and volcanic output. *Journal of Volcanology and Geothermal Research* 20(3–4), 177–211. doi:10.1016/0377-0273(84)90039-8

White, S. M., Crisp, J. A., Spera, F. J. (2006). Long-term volumetric eruption rates and magma budgets. *Geochemistry, Geophysics, Geosystems* 7(3). doi:10.1029/2005GC001002
- **Reference data:** Earth's eruption rates by setting (arcs, hotspots, rifts) and the intrusive to extrusive ratio; the planet's supply is compared with them.
- **Used in:** `docs/handoff/volcanic.md:24`, `:25`; `docs/handoff/planet.md:59` (comparison only, no constant in code).
- **Note:** `volcanic.md:24` says the first figures were quoted "from memory" before the paper was read.

### Robinson and Eakins 2006: Hawaiian shield volumes
Robinson, J. E., Eakins, B. W. (2006). Calculated volumes of individual shield volcanoes at the young end of the Hawaiian Ridge. *Journal of Volcanology and Geothermal Research* 151(1–3), 309–317. doi:10.1016/j.jvolgeores.2005.07.033
- **Reference data:** Hawaii's supply, 0.095 km³/yr over 6 Myr (0.21 now).
- **Used in:** `docs/handoff/volcanic.md:25` (comparison only).

### Wallace 2005; Murphy and Koop 2005: magmatic water and stratospheric saturation
Wallace, P. J. (2005). Volatiles in subduction zone magmas: concentrations and fluxes based on melt inclusion and volcanic gas data. *Journal of Volcanology and Geothermal Research* 140(1–3), 217–240. [doi:10.1016/j.jvolgeores.2004.07.023](https://doi.org/10.1016/j.jvolgeores.2004.07.023)

Murphy, D. M., Koop, T. (2005). Review of the vapour pressures of ice and supercooled water for atmospheric applications. *Quarterly Journal of the Royal Meteorological Society* 131(608), 1539–1565. [doi:10.1256/qj.04.94](https://doi.org/10.1256/qj.04.94)
- **Model:** explosive magmatic vapour mass flux (`~4 wt%` H₂O for silicic arc magmas vs `~0.7 wt%` for basaltic eruptions) scaled from the explosive tephra mass eruption rate, and Eq. 7 ice sublimation vapour pressure below `273.16 K` for high-altitude plume humidity.
- **Used in:** `@simulation/src/sphere/fn/VolcanicSource.cpp` (`release`, `volcanicEffectsAt`).
