# Credits: planet, tectonics and earthquakes

Part of [Credits](../credits.md); the entry format is explained there. The sphere's geometry is under [astronomy and geometry](astronomy-geometry.md); Earth's hypsometry and relief classes the planet is compared with are under [reference data](reference-data.md).

Plate motion, crust growth at arcs and hotspots and the planet's history (`@simulation/src/planet/**`) cite no source today; their constants are tuned to Earth's hypsometry ([gaps](../credits.md#gaps)).

## Isostasy

### Airy 1855: crust floating on the mantle
Airy, G. B. (1855). On the computation of the effect of the attraction of mountain-masses, as disturbing the apparent astronomical latitude of stations in geodetic surveys. *Philosophical Transactions of the Royal Society of London* 145, 101. doi:10.1098/rstl.1855.0003
- **Model:** Airy isostasy: felsic crust floating on the mantle (3300 kg/m³), its roots below its mountains.
- **Used in:** `@simulation/src/planet/constant/Scale.hpp:18`–`20`, `@simulation/src/sphere/fn/SphereSurface.cpp`.

### Christensen and Mooney 1995: average continental crust density
Christensen, N. I., Mooney, W. D. (1995). Seismic velocity structure and composition of the continental crust: A global view. *Journal of Geophysical Research: Solid Earth* 100(B6), 9761–9788. doi:10.1029/95JB00259
- **Reference data:** global whole-crust continental density averages 2835 kg/m³ (upper granite + lower mafic granulite).
- **Used in:** `@simulation/src/sphere/fn/SphereSurface.cpp` (`FelsicDensity`).

### Parsons and Sclater 1977: thermal subsidence of ageing oceanic lithosphere
Parsons, B., Sclater, J. G. (1977). An analysis of the variation of ocean floor bathymetry and heat flow with age. *Journal of Geophysical Research* 82(5), 803–827. doi:10.1029/JB082i005p00803
- **Model:** young seafloor depth increases as 2,500 m + 350 m/√Myr × √age through 70 Myr, then approaches an asymptote exponentially.
- **Used in:** `@simulation/src/sphere/fn/SphereSurface.cpp` (`updateSphereElevation`, [tuned amplitude and cap](../simulation/sphere-surface.md#erosion-and-isostasy)), `@simulation/src/sphere/fn/SphereRasterize.cpp` (mid-ocean ridge seafloor age).

## Plates on the sphere (S3b)

The history on the cubed sphere (`@simulation/src/planet/{type/Globe.hpp,fn/{Pieces,Rotate,Coupling}.*}`, `@simulation/src/tectonics/{type,fn}/Euler.*`) is additive: nothing in the game reads it until S3e. Design: `.out/lead/handover/S3-design.md` §3–§4.

### McKenzie and Parker 1967; Morgan 1968: plates as rotations about Euler poles
McKenzie, D. P., Parker, R. L. (1967). The North Pacific: an example of tectonics on a sphere. *Nature* 216(5122), 1276–1280. doi:10.1038/2161276a0

Morgan, W. J. (1968). Rises, trenches, great faults, and crustal blocks. *Journal of Geophysical Research* 73(6), 1959–1982. doi:10.1029/JB073i006p01959
- **Model:** a plate is rigid and moves on the sphere as a rotation about its Euler pole; the surface velocity is R (ω × x) and the relative motion across a contact is that of the difference of the two vectors.
- **Used in:** `@simulation/src/tectonics/type/Euler.hpp:10`, `@simulation/src/tectonics/fn/Euler.hpp`, `@simulation/src/planet/fn/Rotate.hpp`.
- **Checked by:** `@simulation/test/GlobeKinematics.cpp` (v = R ω × x, the sign of convergence and shear).

### Argus, Gordon and DeMets 2011: NNR-MORVEL56
Argus, D. F., Gordon, R. G., DeMets, C. (2011). Geologically current motion of 56 plates relative to the no-net-rotation reference frame. *Geochemistry, Geophysics, Geosystems* 12(11), Q11001. doi:10.1029/2011GC003751
- **Model:** the no-net-rotation frame as the mantle's frame; plate speeds: RMS of the whole lithosphere 43.9 mm/yr, the Pacific 65.5 mm/yr (0.651°/Myr) and Eurasia 22.8 mm/yr (0.223°/Myr) as the anchors of the fastest oceanic and slowest continental plate.
- **Used in:** `@simulation/src/tectonics/type/Euler.hpp:24`, `@simulation/src/tectonics/fn/Euler.hpp:19`, `:41`, `@simulation/src/tectonics/fn/Euler.cpp:17`.
- **Checked by:** `@simulation/test/GlobeKinematics.cpp` (no net rotation after damping); the RMS against 43.9 mm/yr in `terra globe` (`docs/handoff/planet-globe.md`).

### Forsyth and Uyeda 1975: what drives plates
Forsyth, D., Uyeda, S. (1975). On the relative importance of the driving forces of plate motion. *Geophysical Journal of the Royal Astronomical Society* 43(1), 163–200. doi:10.1111/j.1365-246X.1975.tb00631.x
- **Model:** slab pull is about an order of magnitude stronger than the other forces and basal drag is stronger under continents, so plates with slabs move fast and continental plates slowly; a plate's speed falls with its continental share.
- **Used in:** `@simulation/src/tectonics/type/Euler.hpp:25`, `@simulation/src/tectonics/fn/Euler.cpp` (`targetSpeed`).

### Stern 2002: which plate sinks at a trench
Stern, R. J. (2002). Subduction zones. *Reviews of Geophysics* 40(4), 1012. doi:10.1029/2001RG000108
- **Model:** oceanic lithosphere sinks because it grows denser as it ages, so at a trench between two oceans the older plate goes down; a trench keeps its polarity, which turns only in a reorganisation such as an arc meeting a continent.
- **Used in:** `@simulation/src/planet/fn/Boundary.hpp` (`sinksUnder`), `@simulation/src/planet/fn/Rotate.cpp` (each plate's mean ocean age as its epoch starts).

### Bird 2003: the plates of today's Earth
Bird, P. (2003). An updated digital model of plate boundaries. *Geochemistry, Geophysics, Geosystems* 4(3), 1027. doi:10.1029/2001GC000252
- **Reference data:** 52 plates, 14 large and 38 small; each plate is one region, the small ones plates of their own; the list is incomplete below the Shetland plate, 72 240 km².
- **Used in:** `@simulation/src/planet/fn/Cohesion.cpp` (`MicroplateArea`: a region cut off from its plate under 0.002 sr joins the plate round it, a larger one is a plate of its own), `@simulation/test/GlobeCohesion.hpp` and test `GlobeEpochs` (the gate over every step), the numbers in `docs/handoff/planet-globe.md` (stage 2b).

### Kay and Kay 1993: a thickened crustal root founders
Kay, R. W. and Kay, S. M. (1993). Delamination and delamination magmatism. *Tectonophysics* 219(1–3), 177–189. doi:10.1016/0040-1951(93)90295-U
- **Model:** the lower root of crust thickened in an orogen turns to eclogite, grows denser than the mantle and founders into it, so a doubled crust loses mass downwards rather than stacking without bound.
- **Used in:** `@simulation/src/planet/fn/Seam.cpp` (`suture`: what a seam's donor finds no room for within `StackLimit` delaminates), `@simulation/src/planet/fn/Plan.hpp` (`TransferKind::Delaminate`), `GlobeLedger::delaminated`.

### Scholl and von Huene 2007, 2009: how much crust returns to the mantle
Scholl, D. W. and von Huene, R. (2007). Crustal recycling at modern subduction zones applied to the past: issues of growth and preservation of continental basement crust, mantle geochemistry, and supercontinent reconstruction. In *4-D Framework of Continental Crust*, Geological Society of America Memoir 200, 9–32. doi:10.1130/2007.1200(02)
Scholl, D. W. and von Huene, R. (2009). Implications of estimated magmatic additions and recycling losses at the subduction zones of accretionary (non-collisional) and collisional (suturing) orogens. *Geological Society, London, Special Publications* 318, 105–125. doi:10.1144/SP318.4
- **Numbers:** about 2.5 km³/yr of continental crust returns to the mantle at today's ocean-margin subduction zones, by sediment subduction and subduction erosion; delamination adds to it. The order of a few km³/yr is the check on the delaminated flux.
- **Used in:** the check of the flux into the mantle (delaminated and subducted felsic crust, km³/yr) in `docs/handoff/planet-globe.md` (stage 2b); `terra globe` prints both ledgers.

### White, McKenzie and O'Nions 1992: thickness of oceanic crust
White, R. S., McKenzie, D., O'Nions, R. K. (1992). Oceanic crustal thickness from seismic measurements and rare earth element inversions. *Journal of Geophysical Research: Solid Earth* 97(B13), 19683–19715. doi:10.1029/92JB01749
- **Reference data:** normal oceanic crust is 7.1 ± 0.8 km thick; new ocean floor takes 7 km of basalt from the interior and a trench returns it.
- **Used in:** `@simulation/src/planet/constant/Globe.hpp:11`.

## Lithosphere (planned, planet slice S3)

### Kohlstedt, Evans and Mackwell 1995: strength of the lithosphere
Kohlstedt, D. L., Evans, B., Mackwell, S. J. (1995). Strength of the lithosphere: constraints imposed by laboratory experiments. *Journal of Geophysical Research* 100(B9), 17587–17602. doi:10.1029/95JB01460
- **Model:** the brittle–ductile transition depends on temperature, pressure, strain rate and pore conditions; the assumptions of any crust or mantle material model are to be documented against it.
- **Used in:** planned, `.out/lead/handover/PLANET.md:241`.

## Earthquakes

The live spherical seismicity model generates deterministic tectonic earthquakes along active subduction trenches and high-strain plate boundaries; fault-slip surface deformation and seismic landslides remain planned in `docs/handoff/README.md:101`–`103`.

### Gutenberg and Richter 1944: sizes of quakes
Gutenberg, B., Richter, C. F. (1944). Frequency of earthquakes in California. *Bulletin of the Seismological Society of America* 34(4), 185–188. doi:10.1785/BSSA0340040185
- **Model:** the number of quakes falls tenfold per magnitude ($\log_{10} N = a - b M$, $b = 1.0$).
- **Used in:** `@simulation/src/sphere/fn/GeoEvents.cpp` (`activeGeoEvents`).

### Kanamori 1977: moment magnitude and radiated seismic energy
Kanamori, H. (1977). The energy release in great earthquakes. *Journal of Geophysical Research* 82(20), 2981–2987. doi:10.1029/JB082i020p02981
- **Model:** moment magnitude $M_w$ and radiated seismic energy $\log_{10} E_s = 1.5 M_w + 4.8$ (J), recorded on the seismic event.
- **Used in:** `@simulation/src/sphere/fn/GeoEvents.cpp` (`activeGeoEvents`).

### Joyner and Boore 1981: peak ground acceleration attenuation
Joyner, W. B., Boore, D. M. (1981). Peak horizontal acceleration and velocity from strong-motion records including records from the 1979 Imperial Valley, California, earthquake. *Bulletin of the Seismological Society of America* 71(6), 2011–2038. doi:10.1785/BSSA0710062011
- **Model:** ground-motion prediction equation $\log_{10}(\mathrm{PGA}/g) = -1.02 + 0.249\,M_w - \log_{10} R - 0.00255\,R$ with $R = \sqrt{d^2 + 7.3^2}$ km, driving local camera shake, ground rumble, and cliff rockfall thresholds.
- **Used in:** `@simulation/src/sphere/fn/GeoEvents.cpp` (`seismicShakingAt`); `@engine/src/game/fn/Sky.cpp`; `@engine/src/game/fn/TerrainEdits.cpp`; `@render/src/service/WorldRenderer.cpp`.

### Wells and Coppersmith 1994: rupture length and slip
Wells, D. L., Coppersmith, K. J. (1994). New empirical relationships among magnitude, rupture length, rupture width, rupture area, and surface displacement. *Bulletin of the Seismological Society of America* 84(4), 974–1002. doi:10.1785/BSSA0840040974
- **Model:** rupture length, width, area and displacement against magnitude by fault type.
- **Used in:** reverse-fault rupture area (Table 2A) in `@simulation/src/sphere/fn/Tsunami.cpp`. Fault geometry beyond the source proxy is planned in the handoff.

### Okada 1985: ground displacement of a fault
Okada, Y. (1985). Surface deformation due to shear and tensile faults in a half-space. *Bulletin of the Seismological Society of America* 75(4), 1135–1154. doi:10.1785/BSSA0750041135
- **Model:** the closed-form surface displacement of a rectangular fault in an elastic half-space: scarps, uplifted terraces, subsided coasts.
- **Used in:** planned, `docs/handoff/README.md:102`.

### Newmark 1965; Keefer 1984: landslides from shaking
Newmark, N. M. (1965). Effects of earthquakes on dams and embankments. *Géotechnique* 15(2), 139–160. doi:10.1680/geot.1965.15.2.139

Keefer, D. K. (1984). Landslides caused by earthquakes. *Geological Society of America Bulletin* 95(4), 406. doi:10.1130/0016-7606(1984)95<406:LCBE>2.0.CO;2
- **Model:** a slope slides by the displacement of a rigid block shaken past its yield acceleration (Newmark); the area and volume of landslides against magnitude (Keefer).
- **Used in:** planned, `docs/handoff/README.md:103`.

## Live tsunami

- Hanks, T. C. and Kanamori, H. (1979). A moment magnitude scale. *Journal of Geophysical Research* 84(B5), 2348–2350. [DOI](https://doi.org/10.1029/JB084iB05p02348). Scalar seismic moment in the source slip calculation, using the rounded SI relation $\log_{10} M_0 = 1.5M_w + 9.1$.
- Tanioka, Y. and Satake, K. (1996). Tsunami generation by horizontal displacement of ocean bottom. *Geophysical Research Letters* 23(8), 861–864. [DOI](https://doi.org/10.1029/96GL00736). The initial water disturbance is driven by seabed deformation. The game uses only the vertical component of its simplified thrust slip.
- Titov, V. V. and González, F. I. (1997). Implementation and testing of the Method of Splitting Tsunami (MOST) model. NOAA Technical Memorandum ERL PMEL-112. [NOAA](https://repository.library.noaa.gov/view/noaa/10979). Spherical propagation governed by depth and coastal inundation are the physical references. The game uses wet-path travel times and a local voxel boundary condition.
- Synolakis, C. E. and Skjelbreia, J. E. (1993). Evolution of maximum amplitude of solitary waves on plane beaches. *Journal of Waterway, Port, Coastal, and Ocean Engineering* 119(3), 323–342. [DOI](https://doi.org/10.1061/%28ASCE%290733-950X%281993%29119%3A3%28323%29). Green's law for slow-depth shoaling upstream of breaking.
- Titov, V. V. and Synolakis, C. E. (1998). Numerical modeling of tidal wave runup. *Journal of Waterway, Port, Coastal, and Ocean Engineering* 124(4), 157–171. [DOI](https://doi.org/10.1061/%28ASCE%290733-950X%281998%29124%3A4%28157%29). Wetting and drying reference for the voxel boundary.

**Source in `GeoEvents.cpp` and `Tsunami.cpp`.** A wet convergent cell qualifies when compression is at least half the resolved strain and at least $2.5\times10^{-10}$ /yr. This selects thrust-like sites without resolving fault planes. The $M_w\ge 6.5$ cutoff drops weak unresolved sources. Rupture area uses Wells & Coppersmith's reverse regression and extrapolates above its calibrated $M_w=7.6$ upper range. With a representative rigidity of 30 GPa and fixed 15° dip, half the inferred vertical slip sets the outgoing amplitude. These are representative material and geometry parameters. The time to cross the rupture-equivalent diameter sets the pulse width. A smooth zero-integral trough–crest pulse supplies a visible and reversible anomaly using a single arrival. Local early uplift, a full fault slip map, volcanic collapse sources, and subsequent reflections are outside this closure.

**Propagation in `Tsunami.cpp`.** Minimum-time routes follow flooded edges only, using $c=\sqrt{gh}$ and linearly varying edge depths. Directions and interpolated travel times are limited by the icosahedral resolution, so sub-grid inlets and shadowing can only be resolved by the local terrain. A one-metre depth floor regularizes travel time at marginal wet cells. The envelope uses radial spreading and Green's law, capped at $0.44h$ before the nearshore linear wave could overturn (Battjes & Janssen 1978 in [coasts](coasts.md)). A 48-calendar-hour source horizon bounds live work. Routes are reused until bathymetry changes. Terrain updates use the current epoch's seabed. The water surface is sampled from world time. Frame render data carries up to eight local tangent-plane projections, faded over 3–4 km. No full spherical momentum, interference, or energy solve is performed.

**Shore in `CoastalWaves.cpp`.** A connected wet donor within 16 m can relax the first dry air voxel toward the positive incident head while the flow points into shore. The search uses the upper 4 m of submerged terrain and a 12 m receiver band. For a known open column with a deeper bed, the submerged search band supplies a lower-bound depth proxy. Wind and tide remain separate from the tsunami signal. The coastal boundary samples the local astronomical tide and pressure at each loaded chunk. It checks loaded solids and a path to the open ocean and records every admitted unit in the exterior-ocean ledger. The voxel solver then transports the admitted water over the drawn terrain. A rolling scan of loaded terrain bounds cost. Calendar jumps evaluate the incident wave at the destination time. Queries of unloaded terrain return the same global incident wave. Past voxel overflow, infiltration, or erosion require a replay outside the current streaming and calendar-jump model.

## Space impacts, planetary cratering and atmospheric airbursts

### Holsapple 1993: impact crater scaling laws
Holsapple, K. A. (1993). The scaling of impact processes in planetary sciences. *Annual Review of Earth and Planetary Sciences* 21, 333–373. doi:10.1146/annurev.ea.21.050193.002001
- **Model:** gravity-regime transient crater diameter scaling $D_{\mathrm{tc}} \propto (\rho_i/\rho_t)^{1/3} L^{0.78} v^{0.44} g^{-0.22} \sin^{1/3}\theta$.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`).

### Melosh 1989; Grieve and Pesonen 1992; Grieve and Cintala 1992; Housen et al. 1983: crater morphology, melt sheets and ejecta blankets
Melosh, H. J. (1989). *Impact Cratering: A Geologic Process*. Oxford University Press. ISBN 0-19-504284-0.

Grieve, R. A. F., Pesonen, L. J. (1992). The terrestrial impact cratering record. *Tectonophysics* 216(1–2), 1–30. doi:10.1016/0040-1951(92)90152-V

Grieve, R. A. F., Cintala, M. J. (1992). An analysis of differential impact melt-crater scaling and implications for the terrestrial impact record. *Meteoritics* 27(5), 526–538. doi:10.1111/j.1945-5100.1992.tb01074.x

Housen, K. R., Schmidt, R. M., Holsapple, K. A. (1983). Crater ejecta scaling laws: Fundamental forms based on dimensional analysis. *Journal of Geophysical Research* 88(B3), 2485–2499. doi:10.1029/JB088iB03p02485
- **Model:** simple-to-complex transition ($D_c \approx 3.2\text{ km}$ on Earth), terraced inner walls, central rebound peaks, peak-ring basins ($D \ge 25\text{ km}$), differential impact melt-sheet thickness scaling, and $\rho^{-3}$ continuous ejecta blanket decay.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`, `applyCratersToPlanet`, `evaluateImpactRelief`); `@simulation/src/sphere/fn/SphereQuery.cpp`.

### Chyba, Thomas and Zahnle 1993: atmospheric pancake airbursts
Chyba, C. F., Thomas, P. J., Zahnle, K. J. (1993). The 1908 Tunguska explosion: atmospheric disruption of a stony asteroid. *Nature* 361(6407), 40–44. doi:10.1038/361040a0
- **Model:** aerodynamic ram-pressure fragmentation ($\rho_{\mathrm{air}} v^2 = Y_i$) and lateral pancake dispersion determining whether stony/icy impactors detonate aloft as airbursts or strike the surface.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`).

### Collins, Melosh and Marcus 2005; Glasstone and Dolan 1977: Earth Impact Effects, fireball thermal pulse and blast overpressure
Collins, G. S., Melosh, H. J., Marcus, R. A. (2005). Earth Impact Effects Program: A Web-based computer program for calculating the regional environmental consequences of a meteoroid impact on Earth. *Meteoritics & Planetary Science* 40(6), 817–840. doi:10.1111/j.1945-5100.2005.tb00157.x

Glasstone, S., Dolan, P. J. (1977). *The Effects of Nuclear Weapons* (3rd ed.). U.S. Department of Defense / ERDA.
- **Model:** unified atmospheric entry/breakup, final crater scaling, fireball radius and horizon-occluded thermal radiation fluence ($\eta \approx 3\times 10^{-3}$), and cube-root yield-scaled acoustic airblast overpressure arrival at sound speed.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`); `@simulation/src/sphere/fn/ImpactTransport.cpp` (`impactEffectAt`); `@engine/src/game/fn/Sky.cpp`; `@render/src/service/WorldRenderer.cpp`.

### Brown et al. 2002: terrestrial bolide impact flux
Brown, P., Spalding, R. E., ReVelle, D. O., Tagliaferri, E., Worden, S. P. (2002). The flux of small near-Earth objects colliding with the Earth. *Nature* 420(6913), 294–296. doi:10.1038/nature01238
- **Model:** power-law size–frequency distribution of Earth-impacting bolides driving live calendar-time airbursts and impactors.
- **Used in:** `@simulation/src/sphere/fn/ImpactTransport.cpp` (`activeImpactEvents`).

### Neukum and Ivanov 1994; Hartmann 1970; Shoemaker 1962: deep-time bombardment chronology and impact angles
Neukum, G., Ivanov, B. A. (1994). Crater size distributions and impact probabilities on Earth from lunar, terrestrial-planet, and asteroid cratering data. In *Hazards Due to Comets and Asteroids* (ed. T. Gehrels), University of Arizona Press, 359–416.

Hartmann, W. K. (1970). Lunar cratering chronology. *Icarus* 13(2), 299–301. doi:10.1016/0019-1035(70)90058-8

Shoemaker, E. M. (1962). Interpretation of lunar craters. In *Physics and Astronomy of the Moon* (ed. Z. Kopal), Academic Press, 283–359.
- **Model:** exponential early planetary bombardment decay plus Late Heavy Bombardment surge shaping Hadean/Archean basins, paired with uniform $\sin^2\theta$ impact-angle distribution peaking at $45^\circ$.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`planetaryImpactFlux`, `stepPlanetaryImpacts`); `@simulation/src/sphere/fn/ImpactTransport.cpp` (`activeImpactEvents`); `@simulation/src/sphere/fn/SpherePlanet.cpp`.

### Schultz and Gault 1990; Elbeshausen, Wünnemann and Collins 2013: oblique crater ellipticity and butterfly ejecta
Schultz, P. H., Gault, D. E. (1990). Prolonged global catastrophes from oblique impacts. In *Global Catastrophes in Earth History* (eds. V. L. Sharpton, P. D. Ward), *Geological Society of America Special Paper* 247, 239–261. doi:10.1130/SPE247-p239

Elbeshausen, D., Wünnemann, K., Collins, G. S. (2013). The transition from circular to elliptical impact craters. *Journal of Geophysical Research: Planets* 118(11), 2295–2309. doi:10.1002/2013JE004477
- **Model:** circular-to-elliptical crater transition below $\theta \approx 15^\circ$, uprange entry gouge/trench, uprange ejecta forbidden zone, and crossrange butterfly ejecta wings.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`, `applyCratersToPlanet`, `evaluateImpactRelief`); `@engine/src/game/fn/ImpactExcavation.cpp`.

### Poncelet 1839; Allen, Mayfield and Morrison 1957; Pierazzo and Melosh 2000: projectile stopping penetration and oblique survival
Poncelet, J.-V. (1839). *Introduction à la mécanique industrielle, physique ou expérimentale*. Metz / Paris.

Allen, W. A., Mayfield, E. B., Morrison, H. L. (1957). Dynamics of a projectile penetrating sand. *Journal of Applied Physics* 28(3), 370–376. doi:10.1063/1.1722750

Pierazzo, E., Melosh, H. J. (2000). Understanding oblique impacts from experiments, observations, and modeling. *Annual Review of Earth and Planetary Sciences* 28, 141–167. doi:10.1146/annurev.earth.28.1.141
- **Model:** Poncelet logarithmic stopping penetration $d = \frac{m}{C_d \rho_t A}\ln(1 + \frac{C_d \rho_t v^2}{2 R_t})$ transitioning to hydrodynamic penetration at hypervelocity, plus normal-velocity ($v \sin\theta$) control of projectile shock vaporization vs. arrested meteorite survival.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`, `evaluateImpactRelief`); `@engine/src/game/fn/ImpactExcavation.cpp`.

### Toon et al. 1997: impact ejecta aerosol loading and radiative cooling
Toon, O. B., Zahnle, K., Morrison, D., Turco, R. P., Covey, C. (1997). Environmental perturbations caused by the impacts of asteroids and comets. *Reviews of Geophysics* 35(1), 41–78. doi:10.1029/96RG03038
- **Model:** fine sub-10 $\mu\text{m}$ impact ejecta dust and vaporized condensate mass fraction injected into atmospheric transport, driving downwind dust plumes and Beer–Lambert shortwave radiative cooling ("impact winter").
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`computeImpactScaling`); `@simulation/src/sphere/fn/ImpactTransport.cpp` (`injectImpactEjectaDust`, `impactEffectAt`); `@simulation/src/sphere/fn/SpectralAir.cpp`.

### Pasquill 1961; Gifford 1961: atmospheric Gaussian puff dispersion
Pasquill, F. (1961). The estimation of the dispersion of windborne material. *Meteorological Magazine* 90(1063), 33–49.

Gifford, F. A. (1961). Use of routine meteorological observations for estimating atmospheric dispersion. *Nuclear Safety* 2(4), 47–51.
- **Model:** neutral-stability (Class D) horizontal and vertical Gaussian puff dispersion ($\sigma_y \approx 0.09\,x$) advecting fine impact ejecta dust plumes downwind with the local surface wind vector.
- **Used in:** `@simulation/src/sphere/fn/ImpactTransport.cpp` (`impactEffectAt`).

### Carslaw and Jaeger 1959: conductive cooling of impact melt sheets
Carslaw, H. S., Jaeger, J. C. (1959). *Conduction of Heat in Solids* (2nd ed.). Oxford University Press. ISBN 0-19-853368-3.
- **Model:** 1D conductive cooling of a finite-thickness impact melt sheet ($\operatorname{erf}(h / (2\sqrt{\kappa t}))$) yielding post-impact surface residual thermal anomalies that cool over geological time.
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`evaluateImpactRelief`); `@simulation/src/sphere/fn/SphereQuery.cpp`.

## Deep-time Hadean cooling, lithological and biosphere evolution

### Arzi 1978: rheological critical melt fraction (RCMF)
Arzi, A. A. (1978). Critical phenomena in the rheology of partially melted rocks. *Tectonophysics* 44(1–4), 173–184. doi:10.1016/0040-1951(78)90069-0
- **Model:** above ~35–40% melt fraction silicate crystal mush transitions sharply from rigid solid to viscous suspension and cannot sustain steep cliffs or mountain relief.
- **Used in:** `@simulation/src/sphere/fn/SphereRelief.cpp` (`solidCrust`).

### Walker, Hays and Kasting 1981; Berner 1997: carbonate-silicate weathering thermostat
Walker, J. C. G., Hays, P. B., Kasting, J. F. (1981). A negative feedback mechanism for the long-term stabilization of Earth's surface temperature. *Journal of Geophysical Research: Oceans* 86(C10), 9776–9782. doi:10.1029/JC086iC10p09776

Berner, R. A. (1997). The rise of plants and their effect on weathering and atmospheric CO2. *Science* 276(5312), 544–546. doi:10.1126/science.276.5312.544
- **Model:** temperature-dependent silicate weathering balances volcanic CO2 outgassing against solar brightening, with vascular land-plant roots accelerating chemical weathering ~3×.
- **Used in:** `@simulation/src/sphere/fn/PlanetEvolution.cpp` (`stepPlanetaryState`).

### Zahnle et al. 2007; Korenaga 2013; Catling and Zahnle 2020: Hadean cooling, subduction onset and Great Oxidation
Zahnle, K., Arndt, N., Cockell, C., Halliday, A., Nisbet, E., Selsis, F., Sleep, N. H. (2007). Emergence of a habitable planet. *Space Science Reviews* 129, 35–78. doi:10.1007/s11214-007-9225-z

Korenaga, J. (2013). Initiation and evolution of plate tectonics on Earth: Theories and observations. *Annual Review of Earth and Planetary Sciences* 41, 117–151. doi:10.1146/annurev-earth-050212-124208

Turcotte, D. L., Schubert, G. (2014). *Geodynamics* (3rd ed.). Cambridge University Press. ISBN 978-0-521-18623-0.

Catling, D. C., Zahnle, K. J. (2020). The Archean atmosphere. *Science Advances* 6(9), eaax1420. doi:10.1126/sciadv.aax1420
- **Model:** radiative cooling and Clausius-Clapeyron steam ocean condensation, conductive oceanic lithosphere thickening to negative buoyancy (~27 km) for hydrated subduction initiation, and photosynthetic titration of the crustal/mantle redox sink producing the Great Oxidation Event.
- **Used in:** `@simulation/src/sphere/fn/PlanetEvolution.cpp`, `@simulation/src/sphere/fn/SphereTectonics.cpp`, `@simulation/src/sphere/fn/SphereSurface.cpp`, `@simulation/src/sphere/fn/SphereClimate.cpp`, `@simulation/src/sphere/fn/SphereOcean.cpp`.

### Kenrick and Crane 1997; Morris et al. 2018: terrestrial colonization by land plants
Kenrick, P., Crane, P. R. (1997). The origin and early evolution of plants on land. *Nature* 389, 33–39. doi:10.1038/37918

Morris, J. L., Puttick, M. N., Clark, J. W., Edwards, D., Kenrick, P., Pressel, S., Wellman, C. H., Yang, Z., Schneider, H., Donoghue, P. C. J. (2018). The timescale of early land plant evolution. *Proceedings of the National Academy of Sciences* 115(10), E2274–E2283. doi:10.1073/pnas.1719588115
- **Model:** continents remained barren mineral surfaces until stratospheric O2/ozone UV shielding, emergent weathered continents, and temperate moisture enabled embryophytes and vascular flora.
- **Used in:** `@simulation/src/sphere/fn/PlanetEvolution.cpp` (`landFlora`), `@simulation/src/sphere/fn/SphereQuery.cpp`, `@simulation/src/sphere/fn/GlobeMesh.cpp`.

### Bown, Lees and Young 2004: Mesozoic–Cenozoic pelagic calcareous nannoplankton chalk
Bown, P. R., Lees, J. A., Young, J. R. (2004). Calcareous nannoplankton evolution and diversity through time. In *Coccolithophores: From Molecular Processes to Global Impact* (eds. H. R. Thierstein, J. R. Young), Springer, 481–508. doi:10.1007/978-3-662-06278-4_18
- **Model:** pelagic coccolithophore chalk deposits require oxygenated seas and mature marine carbonate systems (`pelagicChalk`).
- **Used in:** `@simulation/src/sphere/fn/PlanetEvolution.cpp` (`pelagicChalk`), `@simulation/src/sphere/fn/SphereQuery.cpp`.
