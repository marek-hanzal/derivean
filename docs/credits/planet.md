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
- **Reference data:** global whole-crust continental density averages 2835 kg/m³ (upper granite + lower mafic granulite), and Table 3 gives ~41.5 km average continental shield/platform thickness vs ~46+ km orogenic belts.
- **Used in:** `@simulation/src/sphere/constant/Crust.hpp` (`FelsicDensity`), `@simulation/src/sphere/fn/SphereColumnLoad.cpp` (`buriedBasaltDensity`), `@simulation/src/sphere/fn/SphereSurface.cpp` (observational benchmark for the dynamic sea-level Airy platform thickness).

### Lachenbruch and Morgan 1990: asthenosphere density and continental freeboard
Lachenbruch, A. H., and Morgan, P. (1990). Continental extension, magmatism and elevation; formal relations and rules of thumb. *Tectonophysics* 174(1–2), 39–62. [DOI](https://doi.org/10.1016/0040-1951(90)90383-J)
- **Model:** hot asthenospheric mantle density (`AsthenosphereDensity = 3200 kg/m³` at ~1300 °C) governs Airy and flexural buoyancy compensation of continental and oceanic lithosphere.
- **Used in:** `@simulation/src/sphere/constant/Crust.hpp`, `@simulation/src/sphere/fn/SphereColumnLoad.cpp`, `@simulation/src/sphere/fn/SphereSurface.cpp`, `@simulation/src/sphere/fn/SphereRivers.cpp`.

### Hacker, Kelemen and Behn 2015: continental lower-crustal densification
Hacker, B. R., Kelemen, P. B., and Behn, M. D. (2015). Continental lower crust. *Annual Review of Earth and Planetary Sciences* 43, 167–205. [DOI](https://doi.org/10.1146/annurev-earth-050212-124117)
- **Model:** retained mafic lower crust buried beneath continental felsic overburden densifies through garnet granulite toward eclogite above the 1.15 GPa garnet-granulite transition (`MaficGarnetOnsetPa = 1.15 GPa`, `MaficGarnetRampPa = 0.30 GPa`, using Perple_X MORB equilibria via `maficEffectiveDensityKgM3`), avoiding double-counting buoyant basalt beneath whole-crust `FelsicDensity`.
- **Used in:** `@simulation/src/sphere/fn/SphereColumnLoad.cpp` (`buriedBasaltDensity`).

### Thermal buoyancy of the lithosphere

Parsons, B., and Sclater, J. G. (1977). An analysis of the variation of ocean floor bathymetry and heat flow with age. *Journal of Geophysical Research* 82(5), 803–827. Figure 1 and Equations 11–16 relate depth to the integrated thermal density anomaly, and Table 1 gives the reference oceanic lithospheric thermal conductivity (`3.138 W/(m·K)`) and solid-state half-space cooling law used in `PlanetHeat.hpp`, `SphereLid.cpp`, and `SphereColumnLoad.cpp`. [DOI](https://doi.org/10.1029/JB082i005p00803)

Stein, C. A., and Stein, S. (1992). A model for the global variation in oceanic depth and heat flow with lithospheric age. *Nature* 359, 123–129. The GDH1 plate model constrains oceanic lithospheric conductivity (`3.138 W/(m·K)`) and equilibrium oceanic plate thickness (`~95 km`) in `PlanetHeat.hpp`, `SphereLid.cpp`, and `LidStrength.cpp`. [DOI](https://doi.org/10.1038/359123a0)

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

Jull, M., and Kelemen, P. B. (2001). On the conditions for lower crustal convective instability. *Journal of Geophysical Research: Solid Earth* 106(B4), 6423–6446. Section 3 (§3.3) relates negative buoyancy to the mineral assemblage of the mafic lower crust and shows that Rayleigh–Taylor detachment depends strongly on local Moho / subcrustal mantle viscosity (cold cratons with $T_{\text{Moho}} < 600^\circ\text{C}$ stay stable at $\ge 10^{22}\text{ Pa}\cdot\text{s}$, while hot arcs/orogens at $T_{\text{Moho}} \ge 750\text{–}850^\circ\text{C}$ founder over $\sim 10^{20}\text{–}10^{21}\text{ Pa}\cdot\text{s}$). `SphereCrust.cpp` integrates effective reaction-shifted MORB density (`maficEffectiveDensityKgM3 > MantleDensity`) and detaches eclogitized roots over local Moho-temperature olivine viscosity anchored at `SubMohoRefViscosity * mantleSolidViscosityRatio(ambientK)` (`1.0e20 Pa·s`, decoupled from oceanic LVZ `AsthenosphereViscosity`). [DOI](https://doi.org/10.1029/2000JB900357)

Green, D. H., and Ringwood, A. E. (1967). An experimental investigation of the gabbro to eclogite transformation and its petrological applications. *Geochimica et Cosmochimica Acta* 31(5), 767–833. Experimental garnet-in (~0.85 GPa) and garnet-granulite-to-eclogite (~1.15 GPa) pressure bounds inform arc cumulate densification in `SphereHeatPipes.cpp` and lower-crustal mafic foundering in `SphereCrust.cpp`. [DOI](https://doi.org/10.1016/0016-7037(67)90057-1)

Alonso-Perez, R., Müntener, O., and Ulmer, P. (2009). Igneous garnet and amphibole fractionation in the roots of island arcs: Experimental constraints on andesitic liquids. *Contributions to Mineralogy and Petrology* 157, 541–558. Experimental hydrous arc fractionation garnet stability (`0.85–1.15 GPa`) informs dense cumulate gating in `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1007/s00410-008-0351-8)

Clift, P., and Vannucchi, P. (2004). Controls on tectonic accretion versus erosion in subduction zones: Implications for the origin and recycling of the continental crust. *Reviews of Geophysics* 42(2), RG2001. Global trench sediment budgets alongside Lallemand et al. (2024) (`TrenchSedimentCapacityM = 625 m`) inform sediment offscraping into overriding accretionary prisms in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1029/2003RG000127)

### Scholl and von Huene 2007, 2009: how much crust returns to the mantle
Scholl, D. W. and von Huene, R. (2007). Crustal recycling at modern subduction zones applied to the past: issues of growth and preservation of continental basement crust, mantle geochemistry, and supercontinent reconstruction. In *4-D Framework of Continental Crust*, Geological Society of America Memoir 200, 9–32. doi:10.1130/2007.1200(02)
Scholl, D. W. and von Huene, R. (2009). Implications of estimated magmatic additions and recycling losses at the subduction zones of accretionary (non-collisional) and collisional (suturing) orogens. *Geological Society, London, Special Publications* 318, 105–125. doi:10.1144/SP318.4
- **Numbers:** about 2.5 km³/yr of continental crust returns to the mantle at today's ocean-margin subduction zones, by sediment subduction and subduction erosion; delamination adds to it. The order of a few km³/yr is the check on the delaminated flux.
- **Used in:** the check of the flux into the mantle (delaminated and subducted felsic crust, km³/yr) in `docs/handoff/planet-globe.md` (stage 2b); `terra globe` prints both ledgers.

### White, McKenzie and O'Nions 1992: thickness of oceanic crust
White, R. S., McKenzie, D., O'Nions, R. K. (1992). Oceanic crustal thickness from seismic measurements and rare earth element inversions. *Journal of Geophysical Research: Solid Earth* 97(B13), 19683–19715. doi:10.1029/92JB01749
- **Reference data:** normal oceanic crust is 7.1 ± 0.8 km thick.
- **Used in:** `@simulation/src/planet/constant/Globe.hpp:11`. In the spherical evolution this value is an observational reference for the result of mantle melting and emplacement.

## Spherical lithosphere

### Thermal scaling of mantle flow

Foley, B. J., Bercovici, D. (2014). Scaling laws for convection with temperature-dependent viscosity and grain-damage. *Geophysical Journal International* 199(1), 580–603. [DOI](https://doi.org/10.1093/gji/ggu275) Section 3.1 gives the classical convective velocity dependence on the effective Rayleigh number to the power 2/3. `PlanetHeat.cpp` uses that mobile-lid scaling as the coherent solid-mantle velocity scale.

Zahirovic, S., Müller, R. D., Seton, M., Flament, N. (2015). Tectonic speed limits from plate kinematic reconstructions. *Earth and Planetary Science Letters* 418, 40–52. The median reconstructed RMS plate speed over 200 million years supplies the reference scale of 0.04 m/yr (`ReferenceMantleSpeedMPerYear`) for `mantleConvectionSpeed`, while `SphereMantleSample.cpp` and `SphereMantle.cpp` compute physical Stokes buoyancy velocities directly from thermal anomalies and solid-mantle viscosity without RMS velocity renormalization. [DOI](https://doi.org/10.1016/j.epsl.2015.02.037)

Kramer, S. C., Davies, D. R., and Wilson, C. R. (2021). Analytical solutions for mantle flow in cylindrical and spherical shells. *Geoscientific Model Development* 14(4), 1899–1919. Section 2.3 (Eqs. 27–49) gives the spherical-shell poloidal Stokes formulation used by `MantleStokes.cpp` and `SphereMantle.cpp` to evaluate tangential gains at the base of the 200 km asthenospheric channel and modal convective work across the mantle shell. [DOI](https://doi.org/10.5194/gmd-14-1899-2021)

Hager, B. H. (1984). Subducted slabs and the geoid: Constraints on mantle rheology and flow. *Journal of Geophysical Research: Solid Earth* 89(B7), 6003–6015. A ~10–30× radial viscosity increase across the 660 km discontinuity (`LowerViscosityRatio = 20` at `MantleUpperLayerDepthM = 660 km`) informs the 2-layer free-slip Stokes kernel in `MantleStokes.cpp`, suppressing degree-1 dominance relative to whole-mantle broadband modes. [DOI](https://doi.org/10.1029/JB089iB07p06003)

Bills, B. G., Adams, K. D., and Wesnousky, S. G. (2007). Viscosity structure of the crust and upper mantle in western Nevada from isostatic rebound patterns of the late Pleistocene Lake Lahontan high shoreline. *Journal of Geophysical Research: Solid Earth* 112, B06405. Equations 1 and 3 supply the hydro-isostatic surface water pressure load `-(ρ_w / ρ_m) d_w` applied to lithospheric flexure in `SphereSurface.cpp`. [DOI](https://doi.org/10.1029/2005JB003941)

Zhong, S., and Watts, A. B. (2013). Lithospheric deformation induced by loading of the Hawaiian Islands and its implications for mantle rheology. *Journal of Geophysical Research: Solid Earth* 118, 6025–6048. Seismogenic/semi-brittle lithospheric strength constraints alongside low-temperature olivine Peierls plasticity inform `LidStrength.cpp`. [DOI](https://doi.org/10.1002/2013JB010467)

Monteux, J., Andrault, D., Samuel, H. (2016). On the cooling of a deep terrestrial magma ocean. *Earth and Planetary Science Letters* 448, 140–149. Section 2.1 models a 2,900 km mantle and discusses turbulent liquid heat transport and the sharp rheological transition near 35–40% melt. In `PlanetHeat.cpp` the effective heat-transport log-viscosity stays liquid-like above lock-up and transitions smoothly via a Costa et al. (2009) `erf` + Roscoe–Einstein crystal-suspension blend into solid-state creep across $\phi_c = 0.35$ mass-averaged over the top two shallow mantle bins (`0–242 km`, lock-up at `Tp ≈ 1821 K`). The same transition weights the solid-framework contribution to coherent geological motion and gives the liquid branch zero coherent transport. [DOI](https://doi.org/10.1016/j.epsl.2016.05.010)

Lenardic, A., Moresi, L.-N., Jellinek, A. M., and Manga, M. (2005). Continental insulation, mantle cooling, and the surface area of oceans and continents. *Earth and Planetary Science Letters* 234(3–4), 317–333. Section 2 treats lithospheric heat paths as a network of thermal resistances (`1 / max(boundaryM, lidM)` in `LidConductance.cpp` and `SphereRheology.cpp`, extended with series felsic crustal resistance and radiogenics in `SphereTectonics.cpp`). `SphereMantle.cpp` couples zero-mean lateral differences in mantle-base conductive flux and down-dip slab cooling to the 660 km PREM upper-mantle reservoir while `PlanetHeat.cpp` integrates global bulk conductive cooling without double-counting slabs. [DOI](https://doi.org/10.1016/j.epsl.2005.01.038)

Jaupart, C., and Mareschal, J.-C. (2015). Heat Flow and Thermal Structure of the Lithosphere. In *Treatise on Geophysics* (2nd ed.), vol. 6, 217–253. Representative felsic crustal thermal conductivity (`FelsicConductivity = 2.3 W/(m K)`) and upper-crustal radiogenic heat production (`CrustalRadiogenicProductionWm3 = 1.05e-6 W/m³` in mobile belts vs `~0.42e-6 W/m³` U/Th/K-depleted Archean cratons, Table 4) inform continental blanketing in `SphereTectonics.cpp`, the two-layer steady conductive-radiogenic geotherm (`conductiveGeothermAt`) and its exact isotherm inverse (`crustalIsothermDepthM`) in `SphereColumnLoad.cpp`, radiogenic lower-crustal self-heating ($\Delta T_{\text{rad}} = A h_f^2 / (2 k)$) in `SphereCrust.cpp`, and radiogenic craton-vs-orogen elastic decoupling in `SphereSurface.cpp`. [DOI](https://doi.org/10.1016/B978-0-444-53802-4.00114-7)

Chandrasekhar, S. (1961). *Hydrodynamic and Hydromagnetic Stability*. Oxford University Press. Chapter II (Table III rigid-boundary critical Rayleigh number $\mathrm{Ra}_{c,\text{rigid}} = 1707.762$) and Chapter VI supply the spherical-shell Rayleigh–Bénard convective stability framework and critical harmonic degree ($l_c = \pi R_{\text{mid}} / (\sqrt{2} D_{\text{mantle}})$) used in `SphereMantle.cpp` with eddy-renormalized $\mathrm{Ra}/(1+\mathrm{Pe})$ supercriticality so $l=1$ stays subcritical/damped while $l=2\text{--}6$ sustain broadband convection.

Bunge, H.-P., Richards, M. A., and Baumgardner, J. R. (1996). Effect of depth-dependent viscosity on the planform of mantle convection. *Nature* 379, 436–438. Lower-mantle viscosity stiffening (20× at 660 km) widens whole-mantle convective planforms and balances Earth's $l=2\text{--}6$ convective spectrum against degree-1 collapse in `MantleStokes.cpp` and `SphereMantle.cpp`. [DOI](https://doi.org/10.1038/379436a0)

Zhong, S., Zuber, M. T., Moresi, L., and Gurnis, M. (2000). Role of temperature-dependent viscosity and surface plates in spherical shell models of mantle convection. *Journal of Geophysical Research: Solid Earth* 105(B5), 11063–11082. Long-wavelength $l=2\text{--}3$ spherical-shell convection informs the modal growth spectrum in `SphereMantle.cpp`. [DOI](https://doi.org/10.1029/2000JB900003)

Zhong, S., Zhang, N., Li, Z.-X., and Roberts, J. H. (2007). Supercontinent–superplume coupling, true polar wander and plume mobility: Plate dominance in whole-mantle tectonics. *Earth and Planetary Science Letters* 261(3–4), 551–564. Continental thermal blanketing over the 660 km upper mantle and supercontinent-cycle reorganization inform `SphereMantle.cpp`. [DOI](https://doi.org/10.1016/j.epsl.2007.07.049)

Gurnis, M. (1988). Large-scale mantle convection and the aggregation and dispersal of supercontinents. *Nature* 332, 695–699. Thermal insulation beneath continental lids reorganizing mantle downwellings into upwellings informs `exchangeLidHeat` in `SphereMantle.cpp`. [DOI](https://doi.org/10.1038/332695a0)

Herzberg, C., Asimow, P. D., Arndt, N., Niu, Y., Lesher, C. M., Fitton, J. G., Cheadle, M. J., and Saunders, A. D. (2007). Temperatures in ambient mantle and plumes: Constraints from basalts, picrites, and komatiites. *Geochemistry, Geophysics, Geosystems* 8(2), Q02006. Characteristic plume excess (~150–250 K peak above ambient MORB mantle; minimum plume threshold `MantlePlumeExcessK = 80 K` in `Mantle.hpp` alongside Davies 1988, Sleep 1990, and Dalton et al. 2014) benchmarks the Turcotte & Schubert (2014) `erfc` boundary-layer RMS saturation ($\sigma_T = \Delta T_{\text{BL}}\sqrt{(2 - \sqrt{2})\delta / (2\pi D_{\text{mantle}})} \approx 56.4\text{ K}$ at present Earth) in `SphereMantle.cpp`. [DOI](https://doi.org/10.1029/2006GC001390)

### Gravitational instability of the mantle root

Houseman, G. A., McKenzie, D. P., and Molnar, P. (1981). Convective instability of a thickened boundary layer and its relevance for the thermal evolution of continental convergent belts. *Journal of Geophysical Research* 86(B7), 6115–6132. Thickened and cooled mantle lithosphere can sink into the hotter asthenosphere. This informs thermal root removal below the crust in `SphereLid.cpp`. [DOI](https://doi.org/10.1029/JB086iB07p06115)

Houseman, G. A., and Molnar, P. (1997). Gravitational (Rayleigh–Taylor) instability of a layer with non-linear viscosity and convective thinning of continental lithosphere. *Geophysical Journal International* 128(1), 125–150. Viscous Rayleigh–Taylor growth-rate prefactor (`0.15`) for a cold boundary layer over a viscous mantle half-space informs `unstableLidAfter` in `SphereLid.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.1997.tb04075.x)

Conrad, C. P., and Molnar, P. (1997). The growth of Rayleigh–Taylor-type instabilities in the lithosphere for various rheological and density structures. *Geophysical Journal International* 129(1), 95–112. Equation 61 and Figure 12 give the thickness-based competition between viscous growth and thermal diffusion (`Ra_c = 100`), and §3.2 motivates evaluating root viscosity at the lower-lid midpoint temperature (`1350 K`) in `LidStrength.cpp` and `SphereLid.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.1997.tb00939.x)

### England and McKenzie 1982; Tackley 2000: thin-sheet mobility and yielding
England, P., McKenzie, D. (1982). A thin viscous sheet model for continental deformation. *Geophysical Journal of the Royal Astronomical Society* 70(2), 295–321. [DOI](https://doi.org/10.1111/j.1365-246X.1982.tb04969.x)

Bird, P. (1998). Testing hypotheses on plate-driving mechanisms with global lithosphere models including topography, thermal structure, and faults. *Journal of Geophysical Research: Solid Earth* 103(B5), 10115–10129. Together with England & McKenzie (1982), establishes the ~200–250 km horizontal element scale ($h \gtrsim H_{\text{lith}}$) where spherical 2D thin-sheet lithospheric mechanics is physically valid, informing `AuthoritativeGlobeLevel = 5` (10,242 Voronoi cells, ~223 km spacing) in `SpherePlanet.hpp`. [DOI](https://doi.org/10.1029/98JB00198)

England, P., McKenzie, D. (1983). Correction to: a thin viscous sheet model for continental deformation. *Geophysical Journal of the Royal Astronomical Society* 73(2), 523–532. Equations 2–6 describe the incompressible strain and the depth-integrated force. [DOI](https://doi.org/10.1111/j.1365-246X.1983.tb03328.x)

Tackley, P. J. (2000). Self-consistent generation of tectonic plates in time-dependent, three-dimensional mantle convection simulations. Part 1. Pseudoplastic yielding. *Geochemistry, Geophysics, Geosystems* 1(8), 1021. [DOI](https://doi.org/10.1029/2000GC000036)
- **Used in** `LidMomentum.cpp` and `SphereRheology.cpp` for the spherical viscous sheet, basal drag and weakening through the effective yield stress.

Moresi, L., and Solomatov, V. (1998). Mantle convection with a brittle lithosphere: thoughts on the global tectonic styles of the Earth and Venus. *Geophysical Journal International* 133(3), 669–682. Equations 7–9 give the strain-dependent effective viscosity for frictional yielding. `LidStrength.cpp` applies the stress cap alongside dislocation creep and Peierls plasticity through the local conductive profile, regularizing the nearly rigid end at 10⁻¹⁸ s⁻¹ with a 1.5 × 10²⁴ Pa·s oceanic cap (up to 4.5 × 10²⁴ Pa·s on intact cratons). [DOI](https://doi.org/10.1046/j.1365-246X.1998.00521.x)

Rudi, J., Shih, Y.-H., and Stadler, G. (2020). Advanced Newton Methods for Geodynamical Models of Stokes Flow With Viscoplastic Rheologies. *Geochemistry, Geophysics, Geosystems* 21(9), e2020GC009059. Section 4.1 describes the Picard step with coefficients from the previous velocity. `SphereRheology.cpp` uses a bounded sequence of warm-started Picard solves of the thin sheet. [DOI](https://doi.org/10.1029/2020GC009059)

Dziuk, G. (1988). Finite Elements for the Beltrami Operator on Arbitrary Surfaces. *Lecture Notes in Mathematics* 1357, 142–155. [DOI](https://doi.org/10.1007/BFb0082865)

Dziuk, G., Elliott, C. M. (2013). Finite element methods for surface PDEs. *Acta Numerica* 22, 289–396. Section 4.3 describes continuous piecewise-linear elements on triangulated surfaces. `LidGeometry.cpp` and `LidMomentum.cpp` use the planar triangle basis and area integration for the thin-sheet membrane. [DOI](https://doi.org/10.1017/S0962492913000056)

Hestenes, M. R., and Stiefel, E. (1952). Methods of conjugate gradients for solving linear systems. *Journal of Research of the National Bureau of Standards* 49(6), 409–436. `LidMomentum.cpp` uses preconditioned conjugate gradients for the symmetric membrane force balance. [DOI](https://doi.org/10.6028/jres.049.044)

Brandt, A. (1977). Multi-level adaptive solutions to boundary-value problems. *Mathematics of Computation* 31(138), 333–390. `LidMultigrid.cpp` uses a zero-fill-in Galerkin geometric multigrid V-cycle preconditioner ($A_c = P^T A_f P$) on the nested icosahedral hierarchy with rigid-rotation-exact tangent prolongation, 2-step Chebyshev smoothing, and direct $L_0$ Cholesky solves. [DOI](https://doi.org/10.1090/S0025-5718-1977-0431719-X)

Trottenberg, U., Oosterlee, C. W., and Schüller, A. (2001). *Multigrid*. Academic Press, ISBN 978-0-12-701070-0. Galerkin variational coarsening ($A_c = P^T A_f P$) and symmetric pre/post Chebyshev V-cycle smoothing for SPD preconditioned conjugate gradients in `LidMultigrid.cpp`.

Dowell, M., and Jarratt, P. (1971). A modified regula falsi method for computing the root of an equation. *BIT Numerical Mathematics* 11(2), 168–174. `RootFind.hpp` (`illinoisRoot`), used by `PlanetHeat.cpp`, `WaterPhase.cpp`, `CarbonChemistry.cpp`, `PlanetCarbon.cpp`, `SphereClimate.cpp`, `ArcPetrology.cpp`, and `MantleMelting.cpp`, applies safeguarded Illinois modified regula falsi with bisection fallback for monotonic thermal, phase-partition, carbonate, runoff-closure, and hydrous-melting root solves. [DOI](https://doi.org/10.1007/BF01934364)

### Conductive lid strength and asthenospheric shear

Kohlstedt, D. L., Evans, B., and Mackwell, S. J. (1995). Strength of the lithosphere: Constraints imposed by laboratory experiments. *Journal of Geophysical Research* 100(B9), 17,587–17,602. `LidStrength.cpp` averages the effective viscosity through the Stefan geotherm using the lower of frictional strength and dislocation creep at the local strain rate. [DOI](https://doi.org/10.1029/95JB01460)

Brace, W. F., and Kohlstedt, D. L. (1980). Limits on lithospheric stress imposed by laboratory experiments. *Journal of Geophysical Research: Solid Earth* 85(B11), 6248–6252. Exact hydrostatic pore-fluid pressure reduction $(1 - \lambda \rho_w / \rho_m)$ and Mohr–Coulomb thrust/normal stress projections ($\sqrt{K_p}$) on Byerlee's law inform `LidStrength.cpp`, `SphereRheology.cpp`, and `SphereSlabPath.cpp`. [DOI](https://doi.org/10.1029/JB085iB11p06248)

Hirth, G., and Kohlstedt, D. L. (1996). Water in the oceanic upper mantle: Implications for rheology, melt extraction and the evolution of the lithosphere. *Earth and Planetary Science Letters* 144(1–2), 93–108. Wet-olivine dislocation-creep activation (`480 kJ/mol`, $n = 3.5$) and dehydration strengthening of depleted cratonic olivine inform creep viscosity and root stability in `LidStrength.cpp` and local sub-Moho eclogite root viscosity in `SphereCrust.cpp`. [DOI](https://doi.org/10.1016/0012-821X(96)00154-9)

Hirth, G., and Kohlstedt, D. L. (2003). Rheology of the upper mantle and the mantle wedge: A view from the experimentalists. In *Inside the Subduction Factory* (ed. J. Eiler), Geophysical Monograph Series 138, American Geophysical Union, 83–105. Table 1 supplies the laboratory dry and wet olivine dislocation creep ($A_{\text{dry}} = 1.1\times 10^5\text{ MPa}^{-3.5}\text{ s}^{-1}, E^* = 530\text{ kJ/mol}, V^* = 18\times 10^{-6}\text{ m}^3/\text{mol}$; $A_{\text{wet}} = 90\text{ MPa}^{-3.5}\text{ s}^{-1}, r = 1.2, f_{\text{H}_2\text{O}} = 300\text{ MPa}, E^* = 480\text{ kJ/mol}, V^* = 11\times 10^{-6}\text{ m}^3/\text{mol}$, $n = 3.5$) and dry/wet Coble diffusion creep ($p = 3$; $A_{\text{dry}} = 1.5\times 10^9\text{ MPa}^{-1}\,\mu\text{m}^3\,\text{s}^{-1}, E^* = 375\text{ kJ/mol}, V^* = 6\times 10^{-6}\text{ m}^3/\text{mol}$; $A_{\text{wet}} = 1.0\times 10^6\text{ MPa}^{-1}\,\mu\text{m}^3\,\text{s}^{-1}, C_{\text{OH}} = 1000\text{ H}/10^6\text{ Si}, E^* = 335\text{ kJ/mol}, V^* = 4\times 10^{-6}\text{ m}^3/\text{mol}$) flow laws used in `LidStrength.cpp`. [DOI](https://doi.org/10.1029/138GM06)

Ranalli, G. (1995). *Rheology of the Earth* (2nd ed.). Chapman & Hall, ISBN 978-0-412-54670-9; and Gerya, T. V. (2010). *Introduction to Numerical Geodynamic Modelling*. Cambridge University Press, ISBN 978-0-521-88754-0. Equation 4.24 (Ranalli) and Equation 6.13 (Gerya) supply the exact axial-to-second-invariant viscosity conversion factor $\frac{1}{2}(2 / (3^{(n+1)/2} A_{\text{Pa}}))^{1/n}$ used for olivine and quartzite dislocation creep in `LidStrength.cpp`.

Lenardic, A., Moresi, L. N., and Mühlhaus, H.-B. (2003). Longevity and stability of cratonic lithosphere: Insights from numerical simulations of coupled mantle convection and continental tectonics. *Journal of Geophysical Research: Solid Earth* 108(B6), 2303. Cratonic viscosity contrast and yield resistance against tectonic recycling inform `LidStrength.cpp`. [DOI](https://doi.org/10.1029/2002JB001859)

England, P., and Molnar, P. (1997). Active deformation of Asia: From kinematics to dynamics. *Science* 278(5338), 647–650. Effective continental thin-sheet viscosity and strength scales inform `LidStrength.cpp`. [DOI](https://doi.org/10.1126/science.278.5338.647)

Flesch, L. M., Holt, W. E., Haines, A. J., and Shen-Tu, B. (2000). Dynamics of the Pacific–North American plate boundary in the western United States. *Science* 287(5454), 834–836. Depth-averaged lithospheric viscosity contrasts (up to `1.5e24 Pa·s` rigid oceanic plate interiors and `4.5e24 Pa·s` intact cratons vs `10²⁰–10²¹ Pa·s` weak plate boundaries) inform the viscosity cap in `LidStrength.cpp`. [DOI](https://doi.org/10.1126/science.287.5454.834)

Gao, X., and Wang, K. (2014). Strength of stick-slip and creeping subduction megathrusts from heat flow observations. *Science* 345(6200), 1038–1041. Low effective pore-pressured fault friction on mature plate boundaries and representative megathrust shear stress (`MegathrustShearStressPa = 15 MPa`, yielding `MegathrustViscosityPaS = tau / (2 eps_ref) = 1.5e21 Pa·s` and `MegathrustCompliance = MegathrustViscosityPaS / MaximumLithosphereViscosity = 1e-3`) inform `SphereSlabPath.hpp`, `LidStrength.cpp`, and `SphereRheology.cpp`. [DOI](https://doi.org/10.1126/science.1255487)

Coltice, N., Husson, L., Faccenna, C., and Arnould, M. (2019). What drives tectonic plates? *Science Advances* 5(10), eaax4295. Wet mobile-lid versus dry stagnant-lid effective yield friction informs `SphereRheology.cpp`. [DOI](https://doi.org/10.1126/sciadv.aax4295)

Hager, B. H., and O'Connell, R. J. (1981). A simple global model of plate dynamics and mantle convection. *Journal of Geophysical Research: Solid Earth* 86(B6), 4843–4867. Toroidal-to-poloidal plate velocity energy ratio (~0.3–0.5 on Earth) serves as an observational diagnostic in `@simulation/tool/SphereAuditCommand.cpp`. [DOI](https://doi.org/10.1029/JB086iB06p04843)

Hunter, J., and Watts, A. B. (2016). Gravity anomalies, flexure and mantle rheology seaward of circum-Pacific trenches. *Geophysical Journal International* 207(1), 288–316. Table 3 gives the dry olivine activation energy of 530 kJ/mol and stress exponent 3.5. The model uses the Arrhenius factor to the power (1/n) and viscosity proportional to strain rate to the power (1/n − 1). It uses one effective rock law through the lid and omits the laboratory pressure term in the creep coefficient. [DOI](https://doi.org/10.1093/gji/ggw275)

Bercovici, D., and Ricard, Y. (2014). Plate tectonics, damage and inheritance. *Nature* 508, 513–516. Methods supply the grain-size damage kinetics ($\gamma = 1\text{ J/m}^2$, deformational work partitioning $f = 10^{-3}$, intact grain size $d_0 = 1\text{ mm}$ to mylonitic $d_{\min} = 10\,\mu\text{m}$, Zener-pinned grain-growth activation energy $E_g = 300\text{ kJ/mol}$ and exponent $q = 4$) governing grain-size reduction, Coble creep softening, and mid-lithosphere thermal healing in `LidStrength.cpp`. [DOI](https://doi.org/10.1038/nature13072)

Austin, N. J., and Evans, B. (2007). Paleowattmeters: A scaling relation for dynamically recrystallized grain size. *Geology* 35(4), 343–346; and Hiraga, T., Tachibana, C., Ohashi, N., and Sano, S. (2010). Grain growth systematics for forsterite ± enstatite aggregates: Effect of lithology on grain size in the upper mantle. *Earth and Planetary Science Letters* 291(1–4), 10–20. Equation 3 (Austin & Evans: stereological polycrystalline grain-boundary surface area per unit volume $S_v = (\pi/2)/d$) and two-phase olivine–pyroxene Zener-pinned coarsening kinetics ($q = 4$, $E_g = 300\text{ kJ/mol}$, $G_{I0} = 3\times 10^{-9}\text{ m}^4/\text{s}$; Hiraga et al.) close the volumetric damage work scale and healing prefactor in `LidStrength.cpp`. [DOI](https://doi.org/10.1130/G23244A.1) · [DOI](https://doi.org/10.1016/j.epsl.2009.12.026)

Bažant, Z. P., and Jirásek, M. (2002). Nonlocal integral formulations of plasticity and damage: Survey of progress. *Journal of Engineering Mechanics* 128(11), 1119–1149. Section 2.1 Equation 5 supplies the Gaussian nonlocal kernel $\alpha(r) = \exp(-(2 r / H)^2)$ over local lithospheric thickness $H$ for 1-ring nonlocal strain averaging and exact $1/\text{deg}$ CFL-bounded active-zone damage diffusion in `SphereRheology.cpp`. [DOI](https://doi.org/10.1061/(ASCE)0733-9399(2002)128:11(1119))

Höink, T., and Lenardic, A. (2010). Long wavelength convection, Poiseuille–Couette flow in the low-viscosity asthenosphere and the strength of plate margins. *Geophysical Journal International* 180(1), 23–33. Section 4.1 gives the linear shear contribution used for basal traction in `SphereRheology.cpp` across the 200 km low-viscosity oceanic asthenosphere (`AsthenosphereViscosity = 2.5e19 Pa·s`, `BasalDrag = 1.25e14 Pa·s/m`; Becker 2006; Conrad & Lithgow-Bertelloni 2006). It represents pressure forces through the depth-integrated lid solver. [DOI](https://doi.org/10.1111/j.1365-246X.2009.04404.x)

Pollitz, F. F. (2019). Lithosphere and shallow asthenosphere rheology from observations of post-earthquake relaxation. *Physics of the Earth and Planetary Interiors* 293, 106271. The inferred range of steady upper-mantle viscosities contextualizes the adopted shear-layer viscosity. [DOI](https://doi.org/10.1016/j.pepi.2019.106271)

Paulson, A., and Richards, M. A. (2009). On the resolution of radial viscosity structure in modelling long-wavelength postglacial rebound data. *Geophysical Journal International* 179(3), 1516–1526. Low-viscosity asthenospheric channel thickness and bounded lateral viscosity contrast inform `basalDragScale` in `SphereRheology.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.2009.04362.x)

Buffett, B. A., and Rowley, D. B. (2006). Plate bending at subduction zones: Consequences for the direction of plate motions. *Earth and Planetary Science Letters* 245(1–2), 359–364. Passive viscous resistance to subducting slab motion enters the LHS diagonal only (`passiveDragScale`) in `LidMomentum.cpp` and `SphereRheology.cpp`. [DOI](https://doi.org/10.1016/j.epsl.2006.03.011)

Conrad, C. P., and Lithgow-Bertelloni, C. (2002). How mantle slabs drive plate tectonics. *Science* 298(5591), 207–209. Net horizontal slab-pull force bounds (~3–6 TN/m after bending and mantle resistance; see also Schellart 2004; Turcotte & Schubert 2014) inform `MaxNetSlabPullNPerM = 5.3e12 N/m` in `SphereRheology.cpp`. [DOI](https://doi.org/10.1126/science.1074161)

### Conservative crust transport

Barth, T. J., and Jespersen, D. C. (1989). The design and application of upwind schemes on unstructured meshes. *27th Aerospace Sciences Meeting*, AIAA 89-0366. The neighbour bounds at face midpoints limit the linear upwind reconstruction in `SphereCrustTransport.cpp`. [DOI](https://doi.org/10.2514/6.1989-366)

Lin, S.-J., and Rood, R. B. (1996). Multidimensional flux-form semi-Lagrangian transport schemes. *Monthly Weather Review* 124(9), 2046–2070. Its swept-region flux motivates integrating the upstream reconstructed thickness over a local strip for each Voronoi face. `SphereCrustTransport.cpp` approximates this strip in the donor tangent plane and bounds total export within the volume present. [Article](https://journals.ametsoc.org/view/journals/mwre/124/9/1520-0493_1996_124_2046_mffslt_2_0_co_2.xml)

### Felsic creep and lower-crust channel flow

Wen, D.-P., Wang, Y.-F., Zhang, J.-F., Li, P.-X., and Jin, Z.-M. (2021). Rheology of Felsic Granulite at High Temperature and High Pressure. *Journal of Geophysical Research: Solid Earth* 126(2), e2020JB020966. Section 3.1 gives a prefactor of `10^(-4.4) MPa^(-4.2) s^-1`, stress exponent 4.2 and activation energy 260 kJ/mol. `FelsicCreep.cpp` converts the axial fit to simple shear using a pressure-independent extrapolation of the measurements at 1 GPa and 827–927 °C. [DOI](https://doi.org/10.1029/2020JB020966)

Beaumont, C., Jamieson, R. A., Nguyen, M. H., and Medvedev, S. (2004). Crustal channel flows: 1. Numerical models with applications to the tectonics of the Himalayan-Tibetan orogen. *Journal of Geophysical Research: Solid Earth* 109(B6), B06406. Section 9 describes pressure-driven lower-crust flow in a no-slip channel. `SphereCrust.cpp` uses the difference in crustal overburden pressure to move ductile felsic crust laterally between neighbouring cells (with a smooth `800 m – 4 km` passive-margin shelf taper that prevents smearing across zero-felsic abyssal seafloor while allowing graded shelves), while `FelsicCreep.cpp` combines the nonlinear resistances of two consecutive half-channels and integrates exact analytical pressure relaxation (`relaxPressure`) over each step. [DOI](https://doi.org/10.1029/2003JB002809)

Jones, S. M., and Maclennan, J. (2005). Crustal flow beneath Iceland. *Journal of Geophysical Research: Solid Earth* 110, B09410. Section 3.2 and Appendix A derive channel flow with viscosity varying through depth and identify the zero-stress plane for two stationary walls. `FelsicChannelProfile.cpp` solves the equivalent shear balance with the Wen et al. (2021) power law and the local conductive-plus-radiogenic geotherm, integrating velocity and transported depth using 8-point Gauss–Legendre quadrature and tabulating the dimensionless response on a 33×129 grid for linear geotherms. [DOI](https://doi.org/10.1029/2004JB003592) · [NIST DLMF §3.5(v)](https://dlmf.nist.gov/3.5)

### Watts 2001; Burov and Diament 1995: elastic flexure
Watts, A. B. (2001). *Isostasy and Flexure of the Lithosphere*. Cambridge University Press. [Publisher sample](https://assets.cambridge.org/97805216/22721/sample/9780521622721ws.pdf)

Burov, E. B., and Diament, M. (1995). The effective elastic thickness ($T_e$) of continental lithosphere: What does it really mean? *Journal of Geophysical Research: Solid Earth* 100(B3), 3905–3927. [DOI](https://doi.org/10.1029/94JB02770)
- **Used in** `SphereSurface.cpp`, `SphereSlabPath.hpp`, and `SphereSubduction.cpp` for the spatially varying elastic plate $\nabla^2(D(x)\nabla^2 w) + (\rho_m - \rho_{\text{fill}}) g w = \text{load}$ with radiogenic isotherm/Moho-decoupled effective elastic thickness $T_e(x)$ (`60–100 km` cold cratons, `12–25 km` warm decoupled orogens, bounded fractured-lithosphere reduction `te *= (1 - 0.55 * damage)` retaining 45% $T_e$), submarine seawater restoring buoyancy (Watts 2001 Eq. 3.16), per-donor outer-rise flexural half-wavelength `outerRiseFlexuralHalfWaveM(T_e) = pi * alpha(T_e)`, and broken-plate free-edge subduction trenches solved by Jacobi-preconditioned conjugate gradients.

Beaumont, C. (1981). Foreland basins. *Geophysical Journal of the Royal Astronomical Society* 65(2), 291–329. [DOI](https://doi.org/10.1111/j.1365-246X.1981.tb02715.x); and Jordan, T. E. (1981). Thrust loads and foreland basin evolution, Cretaceous, western United States. *AAPG Bulletin* 65(12), 2506–2520. [DOI](https://doi.org/10.1306/03B599F4-16D1-11D7-8645000102C1865D). Active orogenic supracrustal fold-and-thrust wedge loading (`0.35` supracrustal wedge share of excess crustal thickening above the planet's neutral sea-level Airy platform thickness up to the ~600 K brittle quartz décollement depth, weighted smoothly by active convergent strain so passive cratons remain un-moated) bends adjacent foreland lithosphere downward into flexural moats while preserving exact Airy equilibrium at long wavelengths in `SphereSurface.cpp`.

Banks, R. J., Parker, R. L., and Huestis, S. P. (1977). Isostatic compensation on a continental scale: Local versus regional mechanisms. *Geophysical Journal of the Royal Astronomical Society* 51(2), 431–452. Equations 6–9 give the load and buoyancy on the plate and add the geometric height of the load to its solved displacement in `SphereSurface.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.1977.tb06927.x)

### Gravitational forces in the lithosphere

Ghosh, A., Holt, W. E., and Flesch, L. M. (2009). Contribution of gravitational potential energy differences to the global stress field. *Geophysical Journal International* 179(2), 787–812. Equations 5–8 inform the depth-integrated potential in `SphereColumnLoad.cpp` and its force in `LidMomentum.cpp`. The model uses Airy-compensated crust and a conductive subcrustal mantle root, linearizes the restoring pressure over the geological step, and obtains basal traction from the evolving mantle. [DOI](https://doi.org/10.1111/j.1365-246X.2009.04326.x)

Jordan, T. H. (1978). Composition and development of the continental tectosphere. *Nature* 274, 544–548. The isopycnic tectosphere hypothesis (chemically depleted harzburgitic cratonic root ~200–250 km thick with ~1.2% compositional buoyancy in the deep keel >110 km) informs deep cratonic keel buoyancy and root resistance in `SphereColumnLoad.cpp` and `SphereCrust.cpp`. [DOI](https://doi.org/10.1038/274544a0)

Poudjom Djomani, Y. H., O'Reilly, S. Y., Griffin, W. L., and Morgan, P. (2001). The density structure of subcontinental lithosphere through time. *Earth and Planetary Science Letters* 184(3–4), 605–621. [DOI](https://doi.org/10.1016/S0012-821X(00)00362-9); and Lee, C.-T. A. (2003). Compositional variation of density and seismic velocities in natural peridotites at STP conditions: Implications for seismic imaging of compositional heterogeneities in the upper mantle. *Journal of Geophysical Research: Solid Earth* 108(B9), 2441. [DOI](https://doi.org/10.1029/2003JB002413). Secular contrast between strongly depleted Archean shield keels (~1.2% buoyancy) and fertile Phanerozoic continental platforms/margins informs tapered depleted-keel buoyancy in `SphereColumnLoad.cpp` and scoped shield cratonization in `SphereCrust.cpp`.

Lee, C.-T. A., Luffi, P., and Chin, E. J. (2011). Building and destroying continental mantle. *Annual Review of Earth and Planetary Sciences* 39, 59–90. Coeval extraction of depleted harzburgitic lithospheric mantle alongside felsic crust (reaching ~250–300 km max keel depth), progressive keel stabilization, and plume/rift keel destruction inform depleted cratonic keel buoyancy in `SphereColumnLoad.cpp` and `cratonKeel` / `MaxLithosphereDepthM` in `SphereCrust.cpp`. [DOI](https://doi.org/10.1146/annurev-earth-040610-133505)

Fleitout, L., and Froidevaux, C. (1982). Tectonics and topography for a lithosphere containing density heterogeneities. *Tectonics* 1(1), 21–56. The vertical density-moment dipole of a cold, chemically depleted cratonic root lowers continental gravitational potential energy without altering Airy elevation in `SphereColumnLoad.cpp`. [DOI](https://doi.org/10.1029/TC001i001p00021)

## Earthquakes

The live spherical seismicity model generates deterministic tectonic earthquakes along active subduction trenches and high-strain plate boundaries; fault-slip surface deformation and seismic landslides remain planned in `docs/handoff/README.md:101`–`103`.

### Gutenberg and Richter 1944: sizes of quakes
Gutenberg, B., Richter, C. F. (1944). Frequency of earthquakes in California. *Bulletin of the Seismological Society of America* 34(4), 185–188. doi:10.1785/BSSA0340040185
- **Model:** the number of quakes falls tenfold per magnitude ($\log_{10} N = a - b M$, $b = 1.0$).
- **Used in:** `@simulation/src/sphere/fn/GeoEvents.cpp` (`activeGeoEvents`).

### Kanamori 1977: moment magnitude and radiated seismic energy
Kanamori, H. (1977). The energy release in great earthquakes. *Journal of Geophysical Research* 82(20), 2981–2987. doi:10.1029/JB082i020p02981
- **Model:** moment magnitude $M_w$ and radiated seismic energy $\log_{10} E_s = 1.5 M_w + 4.8$ (J), with radiated energy-to-moment ratio $E_s / M_0 = 5\times 10^{-5}$.
- **Used in:** `@simulation/src/sphere/fn/GeoEvents.cpp` (`activeGeoEvents`), `@simulation/src/sphere/fn/SphereSubduction.cpp` (`recordStepMegathrustQuake`).

### Ruff and Kanamori 1980; Heuret et al. 2011: megathrust seismogenic coupling and recurrence
Ruff, L., and Kanamori, H. (1980). Seismicity and the subduction process. *Physics of the Earth and Planetary Interiors* 23(3), 240–252. [DOI](https://doi.org/10.1016/0031-9201(80)90117-X)

Heuret, A., Lallemand, S., Funiciello, F., Piromallo, C., and Faccenna, C. (2011). Physical characteristics of subduction interface type seismogenic zones revisited. *Geochemistry, Geophysics, Geosystems* 12(1), Q01004. [DOI](https://doi.org/10.1029/2010GC003230)
- **Model:** characteristic great-megathrust interseismic recurrence interval (`100 yr`), rupture length (`200 km`), and down-dip seismogenic width spanning the upper half of the Wada & Wang (2009) `70 km` decoupling depth (`~87 km`, matching the ~90 km global median), bounded by Wells & Coppersmith (1994) Table 2B maximum displacement scaling.
- **Used in:** `@simulation/src/sphere/fn/SphereSubduction.cpp` (`recordStepMegathrustQuake`).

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

- Hanks, T. C. and Kanamori, H. (1979). A moment magnitude scale. *Journal of Geophysical Research* 84(B5), 2348–2350. [DOI](https://doi.org/10.1029/JB084iB05p02348). Scalar seismic moment in the source slip calculation and deep-time `EventLedger` megathrust classification (`SphereSubduction.cpp`), using the rounded SI relation $\log_{10} M_0 = 1.5M_w + 9.1$.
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
- **Model:** simple-to-complex transition ($D_c \approx 3.2\text{ km}$ on Earth), terraced inner walls, central rebound peaks, peak-ring basins ($D \ge 25\text{ km}$), differential impact melt-sheet thickness scaling, $\rho^{-3}$ continuous ejecta blanket decay, and shock-fracture penetration depth scaling (~0.40 crater radius vs lithospheric thickness for basin-forming impacts $\ge 10^{22}\text{ J}$; see also O'Neill et al. 2017).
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

### Wünnemann, Collins and Weiss 2010: marine impact deceleration

Wünnemann, K., Collins, G. S., and Weiss, R. (2010). Impact of a cosmic body into Earth's ocean and the generation of large tsunami waves: Insight from numerical modeling. *Reviews of Geophysics* 48(4), RG4006. [DOI](https://doi.org/10.1029/2009RG000308). Equations 1–2 inform the rigid-sphere attenuation through a standing water layer in `computeImpactScaling`. The water-target cavity scaling from Collins et al. (2005) uses the energy transferred to water.

### Neukum and Ivanov 1994; Hartmann 1970; Shoemaker 1962: deep-time bombardment chronology and impact angles
Neukum, G., Ivanov, B. A. (1994). Crater size distributions and impact probabilities on Earth from lunar, terrestrial-planet, and asteroid cratering data. In *Hazards Due to Comets and Asteroids* (ed. T. Gehrels), University of Arizona Press, 359–416.

Hartmann, W. K. (1970). Lunar cratering chronology. *Icarus* 13(2), 299–301. doi:10.1016/0019-1035(70)90058-8

Shoemaker, E. M. (1962). Interpretation of lunar craters. In *Physics and Astronomy of the Moon* (ed. Z. Kopal), Academic Press, 283–359.
- **Model:** exponential early planetary bombardment decay ($e^{6.93 T}$, smoothly capped at the Hadean Late Veneer accretion ceiling) with direct Poisson sampling from the asteroid size–frequency distribution, paired with uniform $\sin^2\theta$ impact-angle distribution peaking at $45^\circ$.
- **Used in:** `@simulation/src/sphere/fn/ImpactHistory.cpp` (`planetaryImpactFlux`, `seedPrimordialImpactors`); `@simulation/src/sphere/fn/ImpactTransport.cpp` (`activeImpactEvents`).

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
- **Used in:** `@simulation/src/sphere/fn/Impacts.cpp` (`evaluateImpactRelief`); `@simulation/src/sphere/fn/SphereTerrain.cpp` (`sampleSphereTerrain`); `@simulation/src/sphere/fn/SphereQuery.cpp`.
- `@simulation/src/sphere/fn/SphereCrustMelt.cpp` samples the two-half-space conduction profile $T_{\text{host}} + \frac{1}{2}(T_{\text{intrusion}} - T_{\text{host}})\operatorname{erfc}(x/(2\sqrt{\kappa t}))$ (§2.4 Eq. 14) in the hydrated rock above an intrusion and caps melting by its available heat.

## Deep-time Hadean cooling, lithological and biosphere evolution

### Arzi 1978: rheological critical melt fraction (RCMF)
Arzi, A. A. (1978). Critical phenomena in the rheology of partially melted rocks. *Tectonophysics* 44(1–4), 173–184. doi:10.1016/0040-1951(78)90069-0
- **Model:** above ~35–40% melt fraction silicate crystal mush transitions sharply from rigid solid to viscous suspension and cannot sustain steep cliffs or mountain relief.
- **Used in:** `@simulation/src/sphere/fn/SphereRelief.cpp` (`solidCrust`).

### Walker, Hays and Kasting 1981; Berner 1997: carbonate-silicate weathering thermostat
Walker, J. C. G., Hays, P. B., Kasting, J. F. (1981). A negative feedback mechanism for the long-term stabilization of Earth's surface temperature. *Journal of Geophysical Research: Oceans* 86(C10), 9776–9782. doi:10.1029/JC086iC10p09776

Berner, R. A. (1997). The rise of plants and their effect on weathering and atmospheric CO2. *Science* 276(5312), 544–546. doi:10.1126/science.276.5312.544
- **Model:** temperature-dependent silicate weathering balances volcanic CO2 outgassing against solar brightening, with vascular land-plant roots accelerating chemical weathering ~3×.
- **Context:** carbonate–silicate climate feedback implemented with conserved reservoirs and separate reaction rates in `PlanetCarbon.cpp` and `CarbonWeathering.cpp`.

### Spatial abiotic silicate weathering

Krissansen-Totton, J., Arney, G. N., and Catling, D. C. (2018). Constraining the climate and ocean pH of the early Earth with a geological carbon cycle model. *Proceedings of the National Academy of Sciences* 115(16), 4105–4110. Equation 1, Appendix A and Tables S1–S2 supply the continental CO₂ and temperature sensitivities and the Arrhenius and pH dependence of basalt dissolution. `CarbonWeathering.cpp` uses representative values of 0.30 for the continental CO₂ exponent, 25 K for its temperature scale, 80 kJ/mol for basalt activation energy and 0.25 for the hydrogen-ion exponent. It uses 0.45 Tmol/yr for reference seafloor dissolution and infers the continental scale by balancing reference dissolution and outgassing. The abiotic continental rate uses one fixed factor of 0.30 within the study's early-Earth weatherability range. Ocean pH proxies the relative pore-fluid pH and Appendix C's 9 K offset approximates pore warming. Actual resolved areas and rock exposure set the spatial weights. [DOI](https://doi.org/10.1073/pnas.1721296115)

Krissansen-Totton, J., and Catling, D. C. (2017). Constraining climate sensitivity and continental versus seafloor weathering using an inverse geological carbon cycle model. *Nature Communications* 8, 15423. The coupled basalt dissolution and pore-temperature treatment underlies the later early-Earth closure. [DOI](https://doi.org/10.1038/ncomms15423)

West, A. J., Galy, A., and Bickle, M. (2005). Tectonic and climatic controls on silicate weathering. *Earth and Planetary Science Letters* 235, 211–228. The observed kinetic dependence on runoff and the limit from fresh silicate supply inform the continental term. [DOI](https://doi.org/10.1016/j.epsl.2005.03.020)

Kojima, T., Nagamine, A., Ueno, N., and Uemiya, S. (1997). Absorption and fixation of carbon dioxide by rock weathering. *Energy Conversion and Management* 38, S461–S466. Table 2 gives the ratio of two moles of CO₂ per mole of calcium for carbonic weathering of calcium silicate to bicarbonate. `PlanetCarbon.cpp` bounds the explicit weathering interval by the initial molecular CO₂ stock in air and water. [DOI](https://doi.org/10.1016/S0196-8904(96)00311-1)

Foley, B. J. (2015). The role of plate tectonic–climate coupling and exposed land area in the development of habitable climates on rocky planets. *The Astrophysical Journal* 812(1), 36. The first-order transition from kinetics to finite mineral supply informs the integrated cap on the cations in the exposed layer. [DOI](https://doi.org/10.1088/0004-637X/812/1/36)

Gale, A., Dalton, C. A., Langmuir, C. H., Su, Y., and Schilling, J.-G. (2013). The mean composition of ocean ridge basalts. *Geochemistry, Geophysics, Geosystems* 14, 489–518. Table 1 gives the 11.39% CaO mass fraction of the representative basalt. [DOI](https://doi.org/10.1029/2012GC004334)

Rudnick, R. L., and Gao, S. (2003). Composition of the continental crust. *Treatise on Geochemistry* 3, 1–64. The upper continental crust composition gives 3.59% CaO for the model's felsic end member. Sediment retains the mixture of its felsic and mafic source material. [DOI](https://doi.org/10.1016/B0-08-043751-6/03016-4)

Rempe, D. M., and Dietrich, W. E. (2018). Direct observations of rock moisture, a hidden component of the hydrologic cycle. *Proceedings of the National Academy of Sciences* 115(11), 2664–2669. The measured depth range of weathered, water-accessible bedrock informs the representative 20 m continental interaction layer. [DOI](https://doi.org/10.1073/pnas.1800141115)

Dai, A., and Trenberth, K. E. (2002). Estimates of freshwater discharge from continents: Latitudinal and seasonal variations. *Journal of Hydrometeorology* 3(6), 660–687. The reported annual discharge informs the reference runoff when divided by the present Earth's land area. [Article](https://journals.ametsoc.org/abstract/journals/hydr/3/6/1525-7541_2002_003_0660_eofdfc_2_0_co_2.xml)

### Zahnle et al. 2007; Korenaga 2013; Catling and Zahnle 2020: Hadean cooling, subduction onset and Great Oxidation
Zahnle, K., Arndt, N., Cockell, C., Halliday, A., Nisbet, E., Selsis, F., Sleep, N. H. (2007). Emergence of a habitable planet. *Space Science Reviews* 129, 35–78. doi:10.1007/s11214-007-9225-z

Korenaga, J. (2013). Initiation and evolution of plate tectonics on Earth: Theories and observations. *Annual Review of Earth and Planetary Sciences* 41, 117–151. doi:10.1146/annurev-earth-050212-124208

Turcotte, D. L., Schubert, G. (2014). *Geodynamics* (3rd ed.). Cambridge University Press. ISBN 978-0-521-18623-0.

Catling, D. C., Zahnle, K. J. (2020). The Archean atmosphere. *Science Advances* 6(9), eaax1420. doi:10.1126/sciadv.aax1420
- **Model:** Hadean cooling and conductive lithosphere growth. The subduction model uses the resulting lid thickness and local crustal buoyancy.
- **Used in:** `@simulation/src/sphere/fn/PlanetEvolution.cpp`, `@simulation/src/sphere/fn/SphereTectonics.cpp`, `@simulation/src/sphere/fn/SphereSurface.cpp`, `@simulation/src/sphere/fn/SphereClimate.cpp`, `@simulation/src/sphere/fn/SphereOcean.cpp`.

### Magma ocean and atmospheric energy balance

Lebrun, T., Massol, H., Chassefière, E., Davaille, A., Marcq, E., Sarda, P., Leblanc, F., and Brandeis, G. (2013). Thermal evolution of an early magma ocean in interaction with the atmosphere. *Journal of Geophysical Research: Planets* 118, 1155–1176. [DOI](https://doi.org/10.1002/jgre.20068). The energy equation supplies the silicate heat capacity and latent heat, the post-giant-impact ~4,000 K initial mantle state (`PlanetEvolution.cpp`), and the Rayleigh–Nusselt treatment with suspension-to-solid viscosity transition near the critical melt fraction (`PlanetHeat.cpp`, Eq. 21).

Lichtenberg, T., Schaefer, L., Krissansen-Totton, J., Miguel, Y., Sergeev, D. E., et al. (2026). Coupled atmospHere Interior modeL Intercomparison (CHILI)—Protocol Version 1.0: A CUISINES Intercomparison Project of Magma Ocean Models. *The Planetary Science Journal* 7(5), 108. [DOI](https://doi.org/10.3847/PSJ/ae593b). Defines the fully molten post-giant-impact Earth magma-ocean intercomparison protocol (1–5 Earth oceans, ~10²¹ kg CO₂, 0.10 magma-ocean Bond albedo implemented via `dynamicBondAlbedo` in `PlanetHeat.cpp`, and ~0.5–3 Myr solidification and ocean-condensation benchmarks) validated in `InitialAuditCommand.cpp` (`terra initial-audit`).

Nikolaou, A., Katyal, N., Tosi, N., Godolt, M., Grenfell, J. L., and Rauer, H. (2019). What factors affect the duration and outgassing of the terrestrial magma ocean? *The Astrophysical Journal* 875(1), 11. [DOI](https://doi.org/10.3847/1538-4357/ab08ed). Equation A6 gives the linearized Abe pressure-depth melting curves.

Goldblatt, C., Robinson, T. D., Zahnle, K. J., and Crisp, D. (2013). Low simulated radiation limit for runaway greenhouse climates. *Nature Geoscience* 6, 661–667. [DOI](https://doi.org/10.1038/ngeo1892). The 282 W/m² outgoing limit constrains the optically thick steam term.

Carone, L., Barnes, R., Noack, L., Chubb, K. L., Barth, P., Bitsch, B., Thamm, A., Balduin, A., Garcia, R., and Helling, C. (2025). From CO₂- to H₂O-dominated atmospheres and back. How mixed outgassing changes the volatile distribution in magma oceans around M dwarf stars. *Astronomy & Astrophysics* 693, A303. [DOI](https://doi.org/10.1051/0004-6361/202450307). Appendix B supplies the optical depths, temperature-dependent spectral corrections and emission limit for the hot mixed column in `PlanetRadiation.cpp`. The optically thin continuation below one bar approaches blackbody radiation as both absorbers are removed. The hot branch joins continuously onto the temperate KT21 branch at 500 K.

Gilbert-Janizek, S., Barnes, R. K., Driscoll, P. E., Wogan, N. F., Mandell, A. M., Birky, J. L., Carone, L., and Garcia, R. (2026). A whole-planet model of the Earth without life for terrestrial exoplanet studies. *The Planetary Science Journal* 7, 216. Section 3.8 uses an isothermal stratosphere estimated from radiative skin temperature for the planetary Bond albedo. DeRivean uses the same optically thin approximation, `Tskin = (absorbed shortwave / (2 σ))^(1/4)`, to choose the stratospheric coordinate of its longwave table. [DOI](https://doi.org/10.3847/PSJ/ae9d79)

Forming Worlds Lab (2026). *PROTEUS documentation, sub-grid lid and the surface skin*. [Documentation](https://proteus-framework.org/PROTEUS/Explanations/lid_coupling.html). The explicit thermal resistance of solid rock and the area-weighted parallel bare and lidded paths inform the thermal resistance closure in `PlanetHeat.cpp`. DeRivean extends that sum to the range of lid depths on its mesh while retaining one bulk mantle and surface temperature.

Sammon, L. G., and McDonough, W. F. (2022). Quantifying Earth's radiogenic heat budget. *Earth and Planetary Science Letters* 593, 117684. [DOI](https://doi.org/10.1016/j.epsl.2022.117684). Constrains silicate Earth radiogenic heat production alongside the 4-isotope decay curve (`²³⁸U`, `²³⁵U`, `²³²Th`, `⁴⁰K`) in `SphereMantle.cpp`.

Davies, J. H., and Davies, D. R. (2010). Earth's surface heat flux. *Solid Earth* 1, 5–24. [DOI](https://doi.org/10.5194/se-1-5-2010). Global heat-flow observations (~47 TW) constrain the present-day surface flux and core–mantle contribution in `PlanetHeat.cpp`.

Dziewonski, A. M., and Anderson, D. L. (1981). Preliminary reference Earth model. *Physics of the Earth and Planetary Interiors* 25(4), 297–356. [DOI](https://doi.org/10.1016/0031-9201(81)90046-7). Upper-mantle (`UpperMantleDensity = 3380 kg/m³`, 660 km discontinuity `MantleUpperLayerDepthM = 660 km` in `@simulation/src/sphere/constant/Mantle.hpp`), transition-zone, and lower-mantle depth-averaged densities supply the mantle mass/heat capacity profile (~$4.01\times 10^{24}\ \mathrm{kg}$) in `PlanetHeat.cpp` and upper-mantle thermal blanketing in `SphereMantle.cpp`.

Herzberg, C., Condie, K. C., and Korenaga, J. (2010). Thermal history of the Earth and its petrological expression. *Earth and Planetary Science Letters* 292(1–2), 79–88. [DOI](https://doi.org/10.1016/j.epsl.2010.01.022). Archean upper-mantle potential temperatures (~1850–1900 K) constrain the magma-ocean rheological lock-up depth and whole-mantle secular cooling in `PlanetHeat.cpp`.

Jaupart, C., Labrosse, S., Lucazeau, F., and Mareschal, J.-C. (2015). Temperatures, heat, and energy in the mantle of the Earth. In *Treatise on Geophysics* (2nd ed.), vol. 7, 223–270. [DOI](https://doi.org/10.1016/B978-0-444-53802-4.00126-3). Separates continental crustal U/Th/K radiogenic sequestration (~7–8 TW) from depleted-mantle radiogenics (~12–13 TW) in `PlanetHeat.cpp`.

Nimmo, F. (2015). Energetics of the core. In *Treatise on Geophysics* (2nd ed.), vol. 8, Ch. 8.02, 27–55. [DOI](https://doi.org/10.1016/B978-0-444-53802-4.00139-1). Supplies the explicit finite core thermal reservoir, CMB boundary-layer heat transfer (Eq. 51), outer-core thermal secular-cooling Carnot efficiency (Eq. 54), inner-core latent Carnot efficiency (Eq. 55; $L_h = 750\text{ kJ/kg}$), compositional gravitational energy release (Eqs. 32 & 58; $\Delta\rho_c = 600\text{ kg/m}^3$, Carnot efficiency 1), and Table 3 geodynamo buoyancy balance in `PlanetHeat.cpp`.

Labrosse, S. (2015). Thermal evolution of the core with a high thermal conductivity. *Physics of the Earth and Planetary Interiors* 247, 36–55. [DOI](https://doi.org/10.1016/j.pepi.2015.02.002). Informs inner-core nucleation onset, quadratic radius growth $r_{\text{ic}}(T_{\text{cmb}})$, the ~1.25× adiabatic core heat-capacity factor, and core enthalpy curve in `PlanetHeat.cpp`.

Ramirez, R. M., and Kaltenegger, L. (2016). Habitable zones of post-main sequence stars. *The Astrophysical Journal* 823(1), 6. [DOI](https://doi.org/10.3847/0004-637X/823/1/6). Informs elevated post-main-sequence stellar EUV/FUV water-loss scaling in `PlanetHeat.cpp`.

Kopparapu, R. K., Ramirez, R., Kasting, J. F., Eymet, V., Robinson, T. D., Mahadevan, S., Terrien, R. C., Domagal-Goldman, S., Meadows, V., and Deshpande, R. (2013). Habitable zones around main-sequence stars: New estimates. *The Astrophysical Journal* 765(2), 131. [DOI](https://doi.org/10.1088/0004-637X/765/2/131). Informs opaque >5 bar H₂O steam (`~0.20`) and dense >5 bar dry CO₂ Rayleigh (`~0.35`) planetary Bond albedo regimes in `PlanetHeat.cpp`.

North, G. R. (1975). Theory of energy-balance climate models. *Journal of the Atmospheric Sciences* 32(11), 2033–2043. [DOI](https://doi.org/10.1175/1520-0469(1975)032%3C2033:TOEBCM%3E2.0.CO;2). Annual-mean meridional insolation weighting $s(\phi) = 1 - 0.482\,P_2(\sin\phi)$ weights latitude-binned sea-ice and snow albedo in `PlanetHeat.cpp` (`dynamicBondAlbedo`), keeping modern ~288 K linearly stable while preserving Snowball bistability.

Veizer, J., and Jansen, S. L. (1985). Basement and sedimentary recycling—2: Time dimension to global tectonics. *The Journal of Geology* 93(6), 625–643. [DOI](https://doi.org/10.1086/628992); and Berner, R. A. (2004). *The Phanerozoic Carbon Cycle: CO₂ and O₂*. Oxford University Press, ISBN 978-0-19-517333-8. Inform reversible tectonic uplift and sedimentary carbonate exhumation (~320 Myr recycling timescale balancing ~80 Myr diagenetic burial) in `PlanetCarbon.cpp`.

Pierrehumbert, R. T. (2004). High levels of atmospheric carbon dioxide necessary for the termination of global glaciation. *Nature* 429, 646–649. [DOI](https://doi.org/10.1038/nature02640). Informs Snowball Earth deglaciation CO₂ thresholds tested in `SphereHydrology.cpp` and modeled via dynamic ice-albedo feedback and ice-lid gas-exchange gating in `PlanetHeat.cpp` and `PlanetCarbon.cpp`.

Urey, H. C. (1952). *The Planets: Their Origin and Development.* Yale University Press, New Haven. Informs high-temperature carbonate–silicate thermal decarbonation ($\text{CaCO}_3 + \text{SiO}_2 \to \text{CaSiO}_3 + \text{CO}_2$ above 900 K during runaway Venus/Red Giant heating) in `PlanetCarbon.cpp`.

Lay, T., Hernlund, J., and Buffett, B. A. (2008). Core–mantle boundary heat flow. *Nature Geoscience* 1, 25–32. [DOI](https://doi.org/10.1038/ngeo.2007.44). Lower-mantle CMB thermal boundary-layer scaling in `PlanetHeat.cpp`.

Ohta, K., Yagi, T., Taketoshi, N., Hirose, K., Komabayashi, T., Baba, T., Ohishi, Y., and Hernlund, J. (2012). Lattice thermal conductivity of MgSiO₃ perovskite and post-perovskite at the core–mantle boundary. *Earth and Planetary Science Letters* 349–350, 109–115. [DOI](https://doi.org/10.1016/j.epsl.2012.06.043). Lower-mantle CMB thermal conductivity and diffusivity in `PlanetHeat.cpp`.

Pozzo, M., Davies, C., Gubbins, D., and Alfè, D. (2012). Thermal and electrical conductivity of iron at Earth's core conditions. *Nature* 485, 355–358. [DOI](https://doi.org/10.1038/nature11031). Outer-core adiabatic heat flow (~10 TW) gating thermal geodynamo convection in `PlanetHeat.cpp`.

Christensen, U. R., and Aubert, J. (2006). Scaling properties of convection-driven dynamos in rotating spherical shells and application to planetary magnetic fields. *Geophysical Journal International* 166(1), 97–114. [DOI](https://doi.org/10.1111/j.1365-246X.2006.03009.x). Convective buoyancy-power scaling for surface geodynamo dipole intensity (`magneticFieldMicroT`) in `PlanetHeat.cpp`.

Costa, A., Caricchi, L., and Bagdassarov, N. (2009). A model for the rheology of particle-bearing suspensions and partially molten rocks. *Geochemistry, Geophysics, Geosystems* 10(3), Q03010. [DOI](https://doi.org/10.1029/2008GC002138). Equations 3–6 and Table 1 basaltic/silicate mush parameters ($\phi_* = 1 - \text{CriticalMeltFraction} = 0.65$, $\delta = 7.0$, $\gamma = 5.0$, $\xi = 0.0005$, $B = 2.5$) supply the crystal-suspension relative viscosity $\eta_r(\phi) = (1 + \varphi^\delta)/[1 - F(\varphi, \xi, \gamma)]^{B\phi_*}$ and lock-up framework weight in `PlanetHeat.cpp`, and constrain roof crystal-mush viscosities in `SphereHeatPipes.cpp`.

Karki, B. B., and Stixrude, L. P. (2010). Viscosity of MgSiO₃ liquid at Earth's mantle conditions: Implications for an early magma ocean. *Science* 328(5979), 740–742. [DOI](https://doi.org/10.1126/science.1188327). Liquid silicate magma-ocean viscosity baseline in `PlanetHeat.cpp`.

Solomatov, V. S. (1995). Scaling of temperature- and stress-dependent viscosity convection. *Physics of Fluids* 7(2), 266–274. [DOI](https://doi.org/10.1063/1.868624). Equation 29 supplies the exact stagnant-lid Nusselt number ($\mathrm{Nu} = 0.50\,\theta^{-4/3}\,\mathrm{Ra}^{1/3}$ with Frank-Kamenetskii parameter $\theta = E_a \Delta T / (R T_i^2)$ using `MantleActivationEnergyJmol`) for the mobile-to-stagnant lid convective heat-flow transition in `PlanetHeat.cpp`.

Solomatov, V. S., and Moresi, L.-N. (2000). Scaling of time-dependent stagnant lid convection: Application to small-scale convection on Earth and other terrestrial planets. *Journal of Geophysical Research: Solid Earth* 105(B9), 21795–21817. [DOI](https://doi.org/10.1029/2000JB900197). Non-Newtonian stagnant-lid convection context alongside Solomatov (1995) in `PlanetHeat.cpp`.

Solomatov, V. S. (2007). Magma oceans and primordial mantle differentiation. In *Treatise on Geophysics*, vol. 9, 91–119. [DOI](https://doi.org/10.1016/B978-044452748-6.00141-3) and Priestley, C. H. B. (1959). *Turbulent Transfer in the Lower Atmosphere*. University of Chicago Press. Turbulent high-Rayleigh Nusselt scaling ($\mathrm{Nu} = 0.089\,\mathrm{Ra}^{1/3}$) informs magma-ocean convection in `PlanetHeat.cpp` and internal magma-chamber convection in `SphereHeatPipes.cpp`, while Solomatov (2007) Eqs. 17–18 supply open magma-ocean convective velocity, turnover time $\tau_{\text{magma}} = D / u_{\text{magma}}$, and turbulent thermal fluctuation amplitude in `SphereMantle.cpp`.

Tackley, P. J. (2012). Dynamics and evolution of the deep mantle resulting from thermal, chemical, phase and melting effects. *Earth-Science Reviews* 110(1–4), 1–25. [DOI](https://doi.org/10.1016/j.earscirev.2011.10.001). Deep-mantle bridgmanite viscosity temperature sensitivity at the core–mantle boundary in `PlanetHeat.cpp`.

Wordsworth, R. D., and Pierrehumbert, R. T. (2013). Water loss from terrestrial planets with CO₂-rich atmospheres. *The Astrophysical Journal* 778(2), 154. [DOI](https://doi.org/10.1088/0004-637X/778/2/154). High non-condensable CO₂/N₂ background pressure protecting the radiative tropopause cold trap against premature Hadean ocean loss until $f_{\text{H}_2\text{O}} > 0.10$ in `PlanetHeat.cpp`.

Showman, A. P., Wordsworth, R. D., Merlis, T. M., and Kaspi, Y. (2013). Atmospheric circulation of terrestrial exoplanets. In *Comparative Climatology of Terrestrial Planets*, University of Arizona Press, 277–326. [DOI](https://doi.org/10.2458/azu_uapress_9780816530595-ch12).

Koll, D. D. B., and Abbot, D. S. (2016). Temperature structure and atmospheric circulation of dry tidally locked rocky exoplanets. *The Astrophysical Journal* 825(2), 99. [DOI](https://doi.org/10.3847/0004-637X/825/2/99). Together with Showman et al. (2013), informs pressure-scaled atmospheric horizontal heat-transport conductance in `surfaceThermalResponse` (`PlanetHeat.cpp`).

Eakins, B. W., and Sharman, G. F. (2010). *Volumes of the World's Oceans from ETOPO1*. NOAA National Geophysical Data Center, Boulder, CO. [NGDC report](https://www.ngdc.noaa.gov/mgg/global/etopo1_ocean_volumes.html); Charette, M. A., and Smith, W. H. F. (2010). The volume of Earth's ocean. *Oceanography* 23(2), 112–114. [DOI](https://doi.org/10.5670/oceanog.2010.51); and Hirschmann, M. M. (2006). Water, melting, and the deep Earth H₂O cycle. *Annual Review of Earth and Planetary Sciences* 34, 629–653. [DOI](https://doi.org/10.1146/annurev.earth.34.031405.125211). The modern ETOPO1 ocean volume of $1.335\times 10^{18}\ \mathrm{m^3}$ (cf. $1.332\times 10^{18}\ \mathrm{m^3}$ in Charette & Smith 2010) plus interior mantle/crustal water retention (~$0.405\times 10^{18}\ \mathrm{m^3}$) anchors `EarthOceanVolume = 1.74e18 m³` in `SpherePlanet.cpp` and `ModernOceanVolumeM3 = 1.335e18 m³` in `PlanetEvolution.cpp`.

Hunten, D. M. (1973). The escape of light gases from planetary atmospheres. *Journal of the Atmospheric Sciences* 30(8), 1481–1494. [DOI](https://doi.org/10.1175/1520-0469(1973)030<1481:TEOLGF>2.0.CO;2). Diffusion-limited upper-atmospheric hydrogen escape from tropopause $f_{\text{H}_2\text{O}}$ in `PlanetHeat.cpp`.

Watson, A. J., Donahue, T. M., and Walker, J. C. G. (1981). The dynamics of a rapidly escaping atmosphere: Applications to the evolution of Earth and Venus. *Icarus* 48(2), 150–166. [DOI](https://doi.org/10.1016/0019-1035(81)90101-9). XUV/EUV energy-limited hydrodynamic hydrogen escape combined harmonically with Hunten's diffusion limit in `PlanetHeat.cpp`.

Ribas, I., Guinan, E. F., Güdel, M., and Audard, M. (2005). Evolution of the solar activity over time and effects on planetary atmospheres. I. High-energy irradiances (1–1700 Å). *The Astrophysical Journal* 622(1), 680–694. [DOI](https://doi.org/10.1086/427977). Young-Sun XUV irradiance decay $(t_\odot / 4.57\text{ Gyr})^{-1.23}$ driving early hydrodynamic H escape in `PlanetHeat.cpp`.

Schaefer, L., Wordsworth, R. D., Berta-Thompson, Z., and Sasselov, D. (2016). Predictions of the atmospheric composition of GJ 1132b. *The Astrophysical Journal* 829(2), 63. [DOI](https://doi.org/10.3847/0004-637X/829/2/63). Stoichiometric abiotic O₂ production from water photolysis balanced by magma-ocean and volcanic FeO oxidation sinks in `PlanetHeat.cpp`.

Kasting, J. F. (1988). Runaway and moist greenhouse atmospheres and the evolution of Earth and Venus. *Icarus* 74(3), 472–494. [DOI](https://doi.org/10.1016/0019-1035(88)90116-9). Tropopause cold-trap breakdown gating post-main-sequence moist/runaway greenhouse water loss in `PlanetHeat.cpp`.

Murphy, D. M., and Koop, T. (2005). Review of the vapour pressures of ice and supercooled water for atmospheric applications. *Quarterly Journal of the Royal Meteorological Society* 131(608), 1539–1565. [DOI](https://doi.org/10.1256/qj.04.94). Equation 7 hexagonal-ice sublimation vapor pressure and sublimation latent heat below 273.16 K in `WaterPhase.cpp` (`saturatedWaterPressurePa`, `boilingPointK`, `waterVaporisationHeat`) and `SphereSurfacePhase.cpp`.

These sources inform `PlanetHeat.cpp`. The Stefan balance in `SphereLid.cpp` uses the same silicate latent heat, with the conductive treatment and diffusivity range from Turcotte and Schubert above.

### Clear-sky longwave radiation at temperate surface temperatures

Krissansen-Totton, J., Fortney, J. J., Nimmo, F., and Wogan, N. (2021). Oxygen false positives on habitable zone planets around Sun-like stars. *AGU Advances* 2(2), e2020AV000294. Appendix A.5 and Figure S4 describe the source radiative-convective grid. Each calculation uses 1 bar partial pressure of background N₂, a dry-to-moist tropospheric adiabat and an isothermal stratosphere. The calculation assumes clear skies. [Paper](https://doi.org/10.1029/2020AV000294) · [Archive](https://doi.org/10.5281/zenodo.4539040)

Marcq, E., Salvador, A., Massol, H., and Davaille, A. (2017). Thermal radiation of magma ocean planets using a 1-D radiative-convective model of H₂O-CO₂ atmospheres. *Journal of Geophysical Research: Planets* 122(7), 1539–1553. This is the correlated-`k` radiative transfer model used to calculate the tabulated fluxes. [DOI](https://doi.org/10.1002/2016JE005224)

`TemperateRadiation.cpp` embeds the first 17 surface temperature nodes (250–551.5075 K) and first 4 stratospheric temperature nodes (180–236.6667 K) of `OLR_200_FIX_cold.npy` from the authors' CC0-1.0 repository, enforcing pool-adjacent-violators (PAV) isotonic monotonicity across surface temperature and optically thick stratospheric continuation above 236.6667 K on the red-giant branch. All 34 equivalent surface water column pressures (10–10⁹ Pa) and 24 atmospheric CO₂ partial pressures (10–10⁸ Pa) are retained. The interpolation follows `my_interp` in the authors' companion code using linear weights in pressures and temperatures applied to log₁₀ flux. Pressure coordinates beyond the slice use the closest edge, and stratospheric temperatures above 236.6667 K apply optically thick continuation. Below 250 K, the authors' optional `(T / 250 K)^4` continuation holds effective emissivity fixed. [Pinned array](https://raw.githubusercontent.com/joshuakt/Oxygen-False-Positives/9460352dfc99ce3e01dd015fe0bd5218eb5d7164/OLR_200_FIX_cold.npy) · [Interpolation](https://github.com/joshuakt/Oxygen-False-Positives/blob/9460352dfc99ce3e01dd015fe0bd5218eb5d7164/radiative_functions.py) · [License](https://github.com/joshuakt/Oxygen-False-Positives/blob/9460352dfc99ce3e01dd015fe0bd5218eb5d7164/LICENSE)

Stephens, G. L., Li, J., Wild, M., Clayson, C. A., Loeb, N., Kato, S., L'Ecuyer, T., Stackhouse, P. W., Lebsock, M., and Andrews, T. (2012). An update on Earth's energy balance in light of the latest global observations. *Nature Geoscience* 5, 691–696. [DOI](https://doi.org/10.1038/ngeo1580)

Loeb, N. G., Doelling, D. R., Wang, H., Su, W., Nguyen, C., Corbett, J. G., Liang, L., Mitrescu, C., Rose, F. G., and Kato, S. (2018). Clouds and the Earth's Radiant Energy System (CERES) Energy Balanced and Filled (EBAF) Top-of-Atmosphere (TOA) Edition-4.0 Data Product. *Journal of Climate* 31(2), 895–918. [DOI](https://doi.org/10.1175/JCLI-D-17-0208.1). Together with Stephens et al. (2012), benchmarks the modern Earth all-sky Bond albedo (~0.30) and longwave cloud radiative effect (~16–26 W/m²) produced by `PlanetClouds.cpp` and `CloudRadiation.cpp` against the clear-sky KT21 grid in `PlanetHeat.cpp`.

To reproduce `@simulation/assets/climate/olr-krissansen-totton-2021.csv`, verify the source array's SHA-256 `1ba6ce54ae7306a5b82ac35a9767ec8802cfd548d283e6a051c9df94cea5b2d7`. Slice the source array as `[:17, :4, :, :]` in C order. Apply Python `math.log10` to each flux in W/m², round each result to binary32 and format with `.9g`. Write one row of 24 comma-delimited CO₂ values per temperature, stratosphere and water node, with a trailing comma and LF after each row. The resulting CSV SHA-256 is `b868b058e36138dd6238ea3f705e3e5c16434d88cbc190eff46a9ab3e97e649b`.

### Magmatic heat transport and dissolved water

Moore, W. B., and Webb, A. A. G. (2013). Heat-pipe Earth. *Nature* 501, 501–505. [DOI](https://doi.org/10.1038/nature12473). Ascending mantle melts above the shallow pressure-dependent solidus. `SphereHeatPipes.cpp` estimates melt production from resolved divergent upwelling. The same extracted mass carries sensible and latent heat.

McKenzie, D., and Bickle, M. J. (1988). The volume and composition of melt generated by extension of the lithosphere. *Journal of Petrology* 29(3), 625–679. The adiabatic ascent and integrated melt production under lithospheric extension inform the passive calculation in `SphereMeltSupply.cpp`. Accepted solid face flux measures the newly opened lid area and bounds passive spreading. Its signed depth-mean includes opposing mantle flow. [DOI](https://doi.org/10.1093/petrology/29.3.625)

Conrad, C. P., and Behn, M. D. (2010). Constraints on lithosphere net rotation and asthenospheric viscosity from global mantle flow models and seismic anisotropy. *Geochemistry, Geophysics, Geosystems* 11(5). Figure 1 separates density-driven mantle shear below a rigid plate from plate-driven shear. `SphereMeltSupply.cpp` assigns buoyant ascent the positive mantle divergence left after the solid opening. The reduced shear profile rises from zero relative motion at the lid to that remaining divergence one asthenospheric shear depth below it, using the same 200 km layer as basal traction. Continuity sets the radial flow. `MantleMelting.cpp` integrates the same dry adiabat with this depth weighting for melt volume, latent-cooled sensible heat, water and carbon. Hydrous wedge melting keeps its own pressure and fluid supply. [DOI](https://doi.org/10.1029/2009GC002970)

Raddick, M. J., Parmentier, E. M., and Scheirer, D. S. (2002). Buoyant decompression melting: A possible mechanism for intraplate volcanism. *Journal of Geophysical Research: Solid Earth* 107(B10), 2228. The modeled intraplate ascent motivates allowing the resolved buoyant flow to cross the solidus below a stationary lid. DeRivean uses the resolved thermal flow and the finite, mixed mantle reservoirs, so mantle fertility is represented on the scale of the interior inventory. [DOI](https://doi.org/10.1029/2001JB000617)

Davies, G. F. (1988). Ocean bathymetry and mantle convection: 1. Large-scale flow and hotspots. *Journal of Geophysical Research: Solid Earth* 93(B9), 10467–10480. Heat carried by hotspots is a separate contribution to mantle convection. The inferred present-Earth fraction provides context for the active plume model. [DOI](https://doi.org/10.1029/JB093iB09p10467)

Sleep, N. H. (1990). Hotspots and mantle plumes: Some phenomenology. *Journal of Geophysical Research: Solid Earth* 95(B5), 6715–6736. Equations 4–5 express excess heat flux as volume flux times density, specific heat and temperature excess. `SphereMeltSupply.cpp` applies this relation to the positive potential-temperature anomaly and modeled fluid entering the dry melting column. The reduced source bounds active magmatic enthalpy by that flux and scales rock, water and carbon transfer together. The bulk mantle energy balance debits the accepted melt enthalpy once. [DOI](https://doi.org/10.1029/JB095iB05p06715)

Lourenço, D. L., Rozel, A. B., Ballmer, M. D., and Tackley, P. J. (2020). Plutonic-Squishy Lid: A New Global Tectonic Regime Generated by Intrusive Magmatism on Earth-Like Planets. *Geochemistry, Geophysics, Geosystems* 21, e2019GC008756. [DOI](https://doi.org/10.1029/2019GC008756). Section 2.2 informs the elevated Hadean/Archean active-plume heat-transport regime in `SphereHeatPipes.cpp`; conductive cooling uses the silicate diffusivity range in Turcotte and Schubert above.

Crisp, J. A. (1984). Rates of magma emplacement and volcanic output. *Journal of Volcanology and Geothermal Research* 20(3–4), 177–211. [DOI](https://doi.org/10.1016/0377-0273(84)90039-8). Global intrusive-to-extrusive ratios and intraplate plume magma fluxes constrain `SphereHeatPipes.cpp` and `SphereMeltSupply.cpp`.

Dalton, C. A., Langmuir, C. H., and Gale, A. (2014). Geophysical and geochemical evidence for deep temperature variations beneath mid-ocean ridges. *Science* 344(6179), 80–83. [DOI](https://doi.org/10.1126/science.1249466). Modest lateral temperature variations along spreading ridges motivate weighting passive ridge decompression toward ambient asthenosphere in `SphereMeltSupply.cpp`.

Hildreth, W., and Moorbath, S. (1988). Crustal contributions to arc magmatism in the Andes of Central Chile. *Contributions to Mineralogy and Petrology* 98(4), 455–489. [DOI](https://doi.org/10.1007/BF00372365). Deep crustal MASH (melting, assimilation, storage and homogenization) zones inform mature continental-arc differentiation in `SphereHeatPipes.cpp`.

Jagoutz, O., and Kelemen, P. B. (2015). Role of arc processes in the formation of continental crust. *Annual Review of Earth and Planetary Sciences* 43, 363–404. [DOI](https://doi.org/10.1146/annurev-earth-040809-152345). Fractional crystallization of hydrous arc basalt into buoyant felsic crust plus dense garnet-pyroxenite cumulate residue that founders into the mantle informs `SphereHeatPipes.cpp`.

Bower, D. J., Hakim, K., Sossi, P. A., and Sanan, P. (2022). Retention of water in terrestrial magma oceans and carbon-rich early atmospheres. *The Planetary Science Journal* 3, 93. [DOI](https://doi.org/10.3847/PSJ/ac5fb1). Equation 1 and Table 1 supply the square-root water solubility and the peridotite coefficient of 534 ppmw per square root bar. `MantleWater.cpp` uses water partial pressure as the fugacity proxy. Equation C1 informs the conversion between gas mass and partial pressure in `WaterPhase.cpp`.

Bower, D. J., Kitzmann, D., Wolf, A. S., Sanan, P., Dorn, C., and Oza, A. V. (2019). Linking the evolution of terrestrial interiors and an early outgassed atmosphere to astrophysical observations. *Astronomy & Astrophysics* 631, A103. Equation 1 and Table 1 supply the linear CO₂ solubility from Pan et al. (1991), expressed as a mass fraction of (4.4 × 10⁻¹²) per pascal. Appendix A supplies the conversion between column weight and partial pressure for a well-mixed atmosphere. `WaterPhase.cpp` closes this conversion for the coupled water and carbon budgets. [DOI](https://doi.org/10.1051/0004-6361/201935710)

Carone et al. (2025), MagmOc 2.0, cited under the magma ocean energy balance above. Equations 1–4 give the coupled magma and gas mass balance and the incorporation of carbon into new crystals. Table 2 supplies a CO₂ solid-to-melt partition ratio of 0.002. `PlanetCarbon.cpp` uses this ratio and the solved candidate melt concentration for fractional crystallization. Initially solid mantle starts with its share of the seeded inventory. [DOI](https://doi.org/10.1051/0004-6361/202450307)

Hamano, K., Abe, Y., and Genda, H. (2013). Emergence of two types of terrestrial planet on solidification of magma ocean. *Nature* 497, 607–610. [DOI](https://doi.org/10.1038/nature12163). The model uses a crystal partition coefficient of 10⁻⁴ and 1% trapped interstitial melt. `MantleWater.cpp` uses exact analytical Rayleigh fractionation (`1 - f^{D_eff}`) coupled to Bower et al. (2022) confining-pressure solubility crossover once the magma-ocean lid closes, ensuring step-size invariance across final freeze while retaining recycled solid-mantle water when melt is zero.

#### Water partition at magmatic emplacement

Shishkina, T. A., Botcharnikov, R. E., Holtz, F., Almeev, R. R., and Portnyagin, M. V. (2010). Solubility of H₂O- and CO₂-bearing fluids in tholeiitic basalts at pressures up to 500 MPa. *Chemical Geology* 277, 115–125. Figure 5a supplies the pure-H₂O saturation fit of $0.2351 P^{0.5758}$ mass percent at 1250 °C and 50–500 MPa, with $P$ in MPa. `MagmaticWater.cpp` uses this tholeiite as the reference melt and continues above 500 MPa with Katz et al. Eq. 17. The capacity stays at its 2 GPa value beyond their directly constrained range. [DOI](https://doi.org/10.1016/j.chemgeo.2010.07.014)

Stolper, E. (1982). The speciation of water in silicate melts. *Geochimica et Cosmochimica Acta* 46, 2609–2620. The hydroxyl-forming reaction informs the dilute square-root pressure term below 50 MPa. The molecular and hydroxyl terms match the basalt fit's value and slope there. [DOI](https://doi.org/10.1016/0016-7037(82)90381-7)

Aubaud, C., Hauri, E. H., and Hirschmann, M. M. (2004). Hydrogen partition coefficients between nominally anhydrous minerals and basaltic melts. *Geophysical Research Letters* 31, L20611. The measurements span ratios of 0.0017 in olivine, 0.019 in orthopyroxene and 0.023 in clinopyroxene. The model uses 0.01 as an effective ratio of water concentration in mafic crystals to that in melt. [DOI](https://doi.org/10.1029/2004GL021341)

#### Ridge conductive cooling and dike ascent

Bown, J. W., and White, R. S. (1994). Variation with spreading rate of oceanic crustal thickness and geochemistry. *Earth and Planetary Science Letters* 121(3–4), 435–449. Conductive heat loss capping shallow decompression melting at ultraslow spreading rates informs the spreading-rate axial roof depth in `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1016/0012-821X(94)90082-5)

Montési, L. G. J., and Behn, M. D. (2007). Mantle flow and melting underneath oblique and ultraslow mid-ocean ridges. *Geophysical Research Letters* 34, L24307. Equations 2–5 relate normal spreading rate and thermal diffusivity to the axial conductive lid thickness in `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/2007GL031067)

Huppert, H. E., and Sparks, R. S. J. (1988). The generation of granitic magmas by intrusion of basalt into continental crust. *Journal of Petrology* 29(3), 599–624. Table 1 supplies the liquid basalt reference density (2,700 kg/m³) and kinematic viscosity (0.1 m²/s, dynamic viscosity 270 Pa·s) used in `DikeAscent.cpp`. [DOI](https://doi.org/10.1093/petrology/29.3.599)

Davis, T., Rivalta, E., and Dahm, T. (2020). Critical Fluid Injection Volumes for Uncontrolled Fracture Ascent. *Geophysical Research Letters* 47, e2020GL087774. Equations 4–5 supply the dike head radius and critical launch volume in `DikeAscent.cpp`. [DOI](https://doi.org/10.1029/2020GL087774)

Davis, T., Rivalta, E., Smittarello, D., and Katz, R. F. (2023). Ascent rates of 3-D fractures driven by a finite batch of buoyant fluid. *Journal of Fluid Mechanics* 954, A12. Equation 2.2 supplies the critical volume prefactor in `DikeAscent.cpp`. [DOI](https://doi.org/10.1017/jfm.2022.986)

Rivalta, E., and Dahm, T. (2006). Acceleration of buoyancy-driven fractures and magmatic dikes beneath the free surface. *Geophysical Journal International* 166(3), 1424–1439. Section 5.2 gives an effective dike-scale fracture toughness of 100 MPa·m¹ᐟ² used in `DikeAscent.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.2006.02962.x)

Taisne, B., and Jaupart, C. (2009). Dike propagation through layered rocks. *Journal of Geophysical Research: Solid Earth* 114, B09203. Finite-head buoyancy averaging through stratified crustal and mantle layers informs `DikeAscent.cpp` and `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1029/2008JB006228)

Lister, J. R. (1994a). The solidification of buoyancy-driven flow in a flexible-walled channel. Part 1. Constant-volume release. *Journal of Fluid Mechanics* 272, 21–44. Equation 3.3c and §5 supply the Stefan wall chill factor and constant-volume thermal freezing reach in `DikeAscent.cpp`. [DOI](https://doi.org/10.1017/S0022112094004362)

O'Neill, C., Lenardic, A., Jellinek, A. M., and Kiefer, W. S. (2007). Melt propagation and volcanism in mantle convection simulations, with applications for Martian volcanic and atmospheric evolution. *Journal of Geophysical Research: Planets* 112, E07003. Sections 2.4–2.5 supply the delivered extrusive fraction from Lister's solidification reach in `DikeAscent.cpp`. [DOI](https://doi.org/10.1029/2006JE002799)

Ochs, F. A. III, and Lange, R. A. (1999). The Density of Hydrous Magmatic Liquids. *Science* 283(5406), 1314–1317. The dissolved-water partial molar volume (22.9 cm³/mol) sets hydrous basalt liquid density in `DikeAscent.cpp`. [DOI](https://doi.org/10.1126/science.283.5406.1314)

Lange, R. A., and Carmichael, I. S. E. (1987). Densities of Na₂O-K₂O-CaO-MgO-FeO-Fe₂O₃-Al₂O₃-TiO₂-SiO₂ Liquids: New Measurements and Derived Partial Molar Properties. *Geochimica et Cosmochimica Acta* 51(11), 2931–2946. Anhydrous silicate melt density (`~2700 kg/m³` basaltic vs `~2420 kg/m³` differentiated continental-arc andesitic/dacitic melt) sets conduit buoyancy in `DikeAscent.cpp` and `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1016/0016-7037(87)90368-1)

Almeev, R. R., Holtz, F., Koepke, J., Parat, F., and Botcharnikov, R. E. (2007). The effect of H₂O on olivine crystallization in MORB: Experimental calibration at 200 MPa. *American Mineralogist* 92(4), 670–674. The water-dependent liquidus depression ($39.69\,C^{0.73}$ K up to 4.2 wt% H₂O) sets basalt phase temperatures in `DikeAscent.cpp`. [DOI](https://doi.org/10.2138/am.2007.2484)

Pansino, S., Emadzadeh, A., and Taisne, B. (2019). Dike Channelization and Solidification: Time Scale Controls on the Geometry and Placement of Magma Migration Pathways. *Journal of Geophysical Research: Solid Earth* 124(9), 9580–9599. Table 2 informs the 10¹¹ s episodic dike collection window in `DikeAscent.cpp`. [DOI](https://doi.org/10.1029/2019JB018191)

### Hydrothermal hydration of basaltic crust

Alt, J. C., Laverne, C., Vanko, D. A., Tartarotti, P., Teagle, D. A. H., Bach, W., Zuleger, E., Erzinger, J., Honnorez, J., Pezard, P. A., Becker, K., Salisbury, M. H., and Wilkens, R. H. (1996). Hydrothermal alteration of a section of upper oceanic crust in the eastern equatorial Pacific: A synthesis of results from Site 504. *Proceedings of the Ocean Drilling Program, Scientific Results* 148, 417–434. The altered volcanic and sheeted-dike intervals from Hole 504B inform the model's representative 2 km circulation depth. [DOI](https://doi.org/10.2973/odp.proc.sr.148.159.1996)

Violay, M., Gibert, B., Mainprice, D., Evans, B., Dautria, J.-M., Azaïs, P., and Pezard, P. (2012). An experimental study of the brittle-ductile transition of basalt at oceanic crust pressure and temperature conditions. *Journal of Geophysical Research: Solid Earth* 117, B03213. The study discusses ridge vent temperatures up to about 400 °C. The model uses this temperature as the upper bound for its shallow circulating layer. [DOI](https://doi.org/10.1029/2011JB008884)

Carlson, R. L. (2003). Bound water content of the lower oceanic crust estimated from modal analyses and seismic velocities of oceanic diabase and gabbro. *Geophysical Research Letters* 30(22), 2142. The mean bound water content of diabase dikes supplies the 1.5% mass capacity. [DOI](https://doi.org/10.1029/2003GL018213)

Becker, K., and Fisher, A. T. (2000). Permeability of upper oceanic basement on the eastern flank of the Juan de Fuca Ridge determined with drill-string packer experiments. *Journal of Geophysical Research: Solid Earth* 105(B1), 897–912. The model uses a near-surface permeability of $2\times10^{-14}\ \mathrm{m^2}$ within the range of ocean basement measurements. [DOI](https://doi.org/10.1029/1999JB900250)

Fisher, A. T., and Becker, K. (2000). Channelized fluid flow in oceanic crust reconciles heat-flow and permeability data. *Nature* 403, 71–74. Fault- and outcrop-channelized hydrothermal circulation through thin pelagic cover informs `SphereCrustWater.cpp`. [DOI](https://doi.org/10.1038/47463)

Ranero, C. R., Phipps Morgan, J., McIntosh, K., and Reichert, C. (2003). Bending-related faulting and mantle serpentinization at the Middle America trench. *Nature* 425, 367–373. Fault-hosted fluid pathways, outer-rise bend-fault serpentinization, and the ~5 km buried hydrated gabbro/bend-fault zone beneath the 2 km sheeted-dike layer inform `SphereCrustWater.cpp`, `SphereCrust.cpp`, and `SlabDehydration.cpp`. [DOI](https://doi.org/10.1038/nature01961)

Faccenda, M., Gerya, T. V., and Burlini, L. (2009). Deep slab hydration induced by bending-related variations in tectonic pressure. *Nature Geoscience* 2(11), 790–793. Bending-fault hydration of the lower oceanic crust and uppermost lithospheric mantle informs the damaged-plate deep hydration pathway in `SphereCrustWater.cpp` and `SphereCrust.cpp`. [DOI](https://doi.org/10.1038/ngeo656)

Coogan, L. A., and Gillis, K. M. (2013). Evidence that low-temperature oceanic hydrothermal systems play an important role in the silicate–carbonate weathering cycle and long-term climate regulation. *Geochemistry, Geophysics, Geosystems* 14(6), 1771–1786. Off-axis seafloor basalt carbonation through thin pelagic cover informs `CarbonWeathering.cpp`. [DOI](https://doi.org/10.1002/ggge.20113)

Ingebritsen, S. E., and Manning, C. E. (1999). Geological implications of a permeability-depth curve for the continental crust. *Geology* 27(12), 1107–1110. The observed decline informs the cubic depth dependence used for the porous column's effective permeability in `CrustHydration.cpp`, and its integrated 3.2 power-law vertical resistance informs Darcy crustal dewatering in `CrustFluidDarcy.cpp`. [USGS publication record](https://pubs.usgs.gov/publication/70020946)

Lyubetskaya, T., and Ague, J. J. (2010). Modeling metamorphism in collisional orogens intruded by magmas: I. Thermal evolution. *American Journal of Science* 310(6), 427–458. Appendix equations 2–3 and Table A1 motivate connected porosity (`0.0005`), fluid viscosity (`0.000115 Pa s`), and linearized pore storage for pressure-driven Darcy dewatering in `CrustFluidDarcy.cpp` and `SphereCrust.cpp`. [DOI](https://doi.org/10.2475/06.2010.01)

van Keken, P. E., Hacker, B. R., Syracuse, E. M., and Abers, G. A. (2011). Subduction factory: 4. Depth-dependent flux of H₂O from subducting slabs worldwide. *Journal of Geophysical Research: Solid Earth* 116, B01401. Shallow and deep metamorphic slab dehydration depth-dependence and hydrated slab-crust layering inform `SlabDehydration.cpp`, `SphereSlabPath.cpp`, `SphereSubduction.cpp`, and `SphereCrust.cpp`. [DOI](https://doi.org/10.1029/2010JB007922)

Parai, R., and Mukhopadhyay, S. (2012). How large is the subducted water flux? New constraints on mantle regassing rates. *Earth and Planetary Science Letters* 317–318, 396–406. Global slab dehydration efficiency versus net mantle water regassing informs the shallow and buried return fractions in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1016/j.epsl.2011.11.024)

Hacker, B. R., Abers, G. A., and Peacock, S. M. (2003). Subduction factory 1. Theoretical mineralogy, densities, seismic wave speeds, and H₂O contents. *Journal of Geophysical Research: Solid Earth* 108(B1), 2029. Eclogite density gain and progressive greenschist-to-amphibolite metamorphic dewatering limits inform `SphereColumnLoad.cpp` and `SphereCrust.cpp`. [DOI](https://doi.org/10.1029/2001JB001127)

Syracuse, E. M., and Abers, G. A. (2006). Global compilation of variations in slab depth beneath arc volcanoes and implications. *Geochemistry, Geophysics, Geosystems* 7(5), Q05017. The midpoint of the measured 180–275 km interquartile range for arc–trench distances (Fig. 8b) gives a representative horizontal offset of 227.5 km in `SphereSubduction.cpp`. Their 100 km median slab depth beneath the arc supplies the slab-dehydration depth reference for `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/2005GC001045)

### Attached slab traction

McKenzie, D. (1977). The Initiation of Trenches: A Finite Amplitude Instability. *Island Arcs, Deep Sea Trenches and Back-Arc Basins*, Maurice Ewing Series 1, 57–61. Supplies the intact dipping-interface resistance context in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1029/ME001p0057)

Conrad, C. P., and Hager, B. H. (1999). Effects of plate bending and fault strength at subduction zones on plate dynamics. *Journal of Geophysical Research: Solid Earth* 104(B8), 17551–17571. Weakened subduction-interface bending and shear resistance (~15–20 MPa effective fiber stress across the elastic core) inform the contact threshold in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1029/1999JB900149)

Gurnis, M., Hall, C., and Lavier, L. (2004). Evolving force balance during incipient subduction. *Geochemistry, Geophysics, Geosystems* 5(7), Q07001. Sections 3–4 motivate the bending and buoyancy barrier and using cumulative admitted motion to advance the bulk material. DeRivean uses its solved P1 membrane compression, actual donor area and a representative fixed dip. The pressure history and attached buoyancy feed back into the next solve. [DOI](https://doi.org/10.1029/2003GC000681)

Cloos, M. (1993). Lithospheric buoyancy and collisional orogenesis: Subduction of oceanic plateaus, continental margins, island arcs, spreading ridges, and seamounts. *Geological Society of America Bulletin* 105(6), 715–737. Positive buoyancy of thick felsic crust (>16 km) resists subduction and drives buoyant terrane accretion in `SphereColumnLoad.cpp` and `SphereSubduction.cpp`. [DOI](https://doi.org/10.1130/0016-7606(1993)105<0715:LBACOS>2.3.CO;2)

Cawood, P. A., Kröner, A., Collins, W. J., Kusky, T. M., Mooney, W. D., and Windley, B. F. (2009). Accretionary orogens through Earth history. *Geological Society, London, Special Publications* 318, 1–36. Scraping and accretion of buoyant juvenile-arc felsic crust onto overriding margins during oceanic subduction informs `SphereSubduction.cpp`. [DOI](https://doi.org/10.1144/SP318.1)

van Hunen, J., and van den Berg, A. P. (2008). Plate tectonics on the early Earth: Limitations imposed by strength and buoyancy of subducted lithosphere. *Lithos* 103(1–2), 217–235. Minimum coherent slab thickness and eclogitized basalt negative buoyancy inform `SphereColumnLoad.cpp` and `SphereSubduction.cpp`. [DOI](https://doi.org/10.1016/j.lithos.2007.09.016)

Schellart, W. P., Stegman, D. R., and Freeman, J. (2008). Global trench migration velocities and slab migration induced upper mantle volume fluxes: Constraints to find an Earth reference frame based on minimizing viscous dissipation. *Earth-Science Reviews* 88(1–2), 118–144. Trench migration and slab continuity across adjacent boundaries inform trench-polarity persistence and initiation in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1016/j.earscirev.2008.01.005)


Conrad, C. P., and Lithgow-Bertelloni, C. (2004). The temporal evolution of plate driving forces: Importance of slab suction versus slab pull during the Cenozoic. *Journal of Geophysical Research: Solid Earth* 109, B10407. Sections 2–3 derive pull from the excess weight of a slab mechanically attached to its downgoing plate. `SphereSubduction.cpp` carries the admitted column's mass anomaly into the contact's upper-mantle residence and resolves the horizontal force on that plate toward the trench. The existing slab transit supplies a reduced attachment lifetime. `LidMomentum.cpp` applies this integral force at the next solve, separately from basal mantle traction and the gravitational potential of the remaining surface column. [DOI](https://doi.org/10.1029/2004JB002991)

Conrad, C. P., and Lithgow-Bertelloni, C. (2006). Influence of continental roots and asthenosphere on plate-mantle coupling. *Geophysical Research Letters* 33(5), L05312. Low-viscosity oceanic asthenosphere (`AsthenosphereViscosity = 2.5e19 Pa·s`, `BasalDrag = 1.25e14 Pa·s/m`) and bounded ~2–3× differential basal drag beneath deep cratonic roots inform `Crust.hpp`, `basalDragScale` in `SphereRheology.cpp`, and `LidMomentum.cpp`. [DOI](https://doi.org/10.1029/2005GL025621)

Schellart, W. P. (2004). Quantifying the net slab pull force as a driving mechanism for plate tectonics. *Geophysical Research Letters* 31, L07611. The experiments in §13 report net horizontal slab pull around 8–20% of excess slab weight after bending and mantle resistance. `SphereSubduction.cpp` transmits 14% of excess slab weight while `SphereRheology.cpp` caps net pull at `MaxNetSlabPullNPerM = 5.3e12 N/m` and applies passive LHS-only viscous resistance against sinking (`terminalSlabSpeed = 0.15 m/yr` at modern $T_p$, capped at `0.21 m/yr` in the Archean; see also Goes et al. 2008; Turcotte & Schubert 2014). [DOI](https://doi.org/10.1029/2004GL019528)

Chapman, T., Clarke, G. L., and Daczko, N. R. (2019). The role of buoyancy in the fate of ultra-high-pressure eclogite. *Scientific Reports* 9, 19925. The warm and cool neutral-buoyancy pressures of approximately 2.0 and 2.5 GPa anchor basalt densification in `SphereSlabPath.cpp`. Their 1.6–2.4 GPa eclogite-facies range informs the width of a reduced phase transition, centred on the local neutral density. The model integrates compaction over the basalt layer and the current positions of the buried rock at fixed lithology mass. The straight path uses the arc depth and offset from Syracuse and Abers (2006). [DOI](https://doi.org/10.1038/s41598-019-56475-y)

Davies, J. H., Panton, J., et al. (2024). How to assess similarities and differences between mantle circulation models and Earth using disparate independent observations: Data and Analysis, version 1.0.0. *Zenodo*, CC BY 4.0. `MaficReaction.cpp` adapts `seis_tables.tar.gz`, SHA-256 `f5592e5f2ef6bf1f1e43ce0f2d7f25f556325f373d55c349e643892c9924e0df`, subtracting lherzolite density from basaltic-crust density on the 0–6 GPa (0.1 GPa step) × 300–1800 K (50 K step) knots and interpolating bilinearly to compute equilibrium mafic densification in `SphereColumnLoad.cpp` and `SphereCrust.cpp`. [Data DOI](https://doi.org/10.5281/zenodo.13960492) · [License](https://creativecommons.org/licenses/by/4.0/)

Morgan, G. T., Davies, J. H., Myhill, R., Wookey, J., and Panton, J. (2025). A method for the prediction of seismic discontinuity topography from thermochemical mantle circulation models. *Geophysical Journal International* 243(2), ggaf344. Section 2.2 describes the Perple_X calculations and the basaltic and lherzolitic bulk compositions underlying the density-contrast table in `MaficReaction.cpp`. [DOI](https://doi.org/10.1093/gji/ggaf344)

Petersen, S. E., Hoisch, T. D., and Porter, R. C. (2021). Assessing the role of water in Alaskan flat-slab subduction. *Geochemistry, Geophysics, Geosystems* 22(5), e2021GC009734. `MaficReaction.cpp` uses the separation of dry and saturated MORB neutral-buoyancy pressures in Data Set S1 to approximate the hydrated reaction branch as a temperature-dependent pressure shift of the dry curve. [DOI](https://doi.org/10.1029/2021GC009734) · [Data DOI](https://doi.org/10.5281/zenodo.4670347)

Ahrens, T. J., and Schubert, G. (1975). Gabbro-eclogite reaction rate and its geophysical significance. *Reviews of Geophysics* 13(2), 383–400. Dry solid-state diffusion requires higher temperatures than diffusion through water-bearing grain boundaries. Their model informs the 600–800 °C dry window, 150–300 °C shallow chlorite-bearing hydrated window, and 400–550 °C deeper amphibole-bearing hydrated window in `SphereSlabPath.cpp`, `MaficReaction.cpp`, `SphereColumnLoad.cpp`, and `SphereCrust.cpp`. [DOI](https://doi.org/10.1029/RG013i002p00383)

Austrheim, H. (1987). Eclogitisation of lower crustal granulites by fluid migration through shear zones. *Earth and Planetary Science Letters* 81(2–3), 221–232. [DOI](https://doi.org/10.1016/0012-821X(87)90158-0); and Rubie, D. C. (1990). Role of kinetics in the formation and preservation of eclogites. In *Eclogite Facies Rocks*, ed. D. A. Carswell, Blackie, Glasgow, 111–140. [DOI](https://doi.org/10.1007/978-94-010-9263-0_5). Catalytic trace grain-boundary metamorphic fluid (`0.15 wt%` bulk H₂O) driving full gabbro-to-eclogite transformation informs the shared `EclogiteCatalyticWaterFraction` constant in `MaficReaction.hpp`, used uniformly by `SphereSlabPath.cpp`, `SphereColumnLoad.cpp`, and `SphereCrust.cpp`.

Knight, B. S., Davies, J. H., and Capitanio, F. A. (2021). Timescales of successful and failed subduction: insights from numerical modelling. *Geophysical Journal International* 225(1), 261–276. Their models show how thermal diffusion weakens cold slab pull at low convergence rates. `SphereSlabPath.cpp` represents the loss of the thermal density anomaly through the first conductive mode across the admitted thickness. [DOI](https://doi.org/10.1093/gji/ggaa410)

### Partial melting and differentiation of hydrated basalt

Moyen, J.-F. (2011). The composite Archaean grey gneisses: Petrological significance, and evidence for a non-unique tectonic setting for Archaean crustal growth. *Lithos* 123, 21–36. The pressure classification of tonalite, trondhjemite and granodiorite (TTG) informs the melting windows adopted in the later models. [DOI](https://doi.org/10.1016/j.lithos.2010.09.015)

Moyen, J.-F., and Martin, H. (2012). Forty years of TTG research. *Lithos* 148, 312–336. Low- to medium-pressure TTG production conditions (~0.80 GPa onset in thickened hydrated Archean basaltic plateaus) inform the minimum TTG pressure in `CrustPetrology.cpp` and `SphereCrustMelt.cpp`. [DOI](https://doi.org/10.1016/j.lithos.2012.06.010)

Palin, R. M., White, R. W., Green, E. C. R., Diener, J. F. A., Powell, R., and Holland, T. J. B. (2016). High-grade metamorphism and partial melting of basic and intermediate rocks. *Journal of Metamorphic Geology* 34(9), 871–892. Phase equilibria for metabasalt dehydration melting inform `CrustPetrology.cpp`. [DOI](https://doi.org/10.1111/jmg.12212)

Rozel, A. B., Golabek, G. J., Jain, C., Tackley, P. J., and Gerya, T. (2017). Continental crust formation on early Earth controlled by intrusive magmatism. *Nature* 545, 332–335. Intrusive heating and the low- and medium-pressure TTG windows inform `SphereCrustMelt.cpp` and `CrustPetrology.cpp`. [DOI](https://doi.org/10.1038/nature22042)

Sizova, E., Gerya, T., Stüwe, K., and Brown, M. (2015). Generation of felsic crust in the Archean: A geodynamic modeling perspective. *Precambrian Research* 271, 198–224. The pressure-dependent hydrated-basalt solidus and liquidus enter `CrustPetrology.cpp` in the corrected form given by Jain et al. [DOI](https://doi.org/10.1016/j.precamres.2015.10.005)

Jain, C., Rozel, A. B., Tackley, P. J., Sanan, P., and Gerya, T. V. (2019). Growing primordial continental crust self-consistently in global mantle convection models. *Gondwana Research* 73, 96–122. Appendix B supplies the basalt melting curves and Appendix C supplies the pressure–temperature bounds for TTG. Section 2.3 supplies a density contrast of 190 kg/m³ for eclogite relative to olivine. The model applies that contrast to its 3,300 kg/m³ mantle to obtain the dense residue used in isostasy and in the Eclogite material. Section 2.4.2, Eq. 23, ties the depletion of fertile basalt to the mass of extracted felsic melt. `SphereCrustMelt.cpp` uses Rapp's 40% yield bound in that relation, so each kilogram extracted leaves 1.5 kg of depleted residue and depletes 2.5 kg of the fertile host. The remaining heated basalt retains its fertility and bound water. [DOI](https://doi.org/10.1016/j.gr.2019.03.015)

Pourteau, A., Doucet, L. S., Blereau, E. R., Volante, S., Johnson, T. E., Collins, W. J., Li, Z.-X., and Champion, D. C. (2020). TTG generation by fluid-fluxed crustal melting: Direct evidence from the Proterozoic Georgetown Inlier, NE Australia. *Earth and Planetary Science Letters* 550, 116548. The 1.7 mass percent saturation and 220 K dry-to-saturated solidus contrast in Fig. 5a supply the endpoints of the model's linear hydration approximation. [DOI](https://doi.org/10.1016/j.epsl.2020.116548)

Rapp, R. P., and Watson, E. B. (1995). Dehydration melting of metabasalt at 8–32 kbar: Implications for continental growth and crust-mantle recycling. *Journal of Petrology* 36(4), 891–931. The experimental minimum pressure of 0.8 GPa sets the lower calculation bound, and upper-amphibolite breakdown near 800 °C (`1073.15 K`) informs crustal hydration depth in `SphereCrust.cpp` and shallow stalled-slab thermal softening in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1093/petrology/36.4.891)

Mackwell, S. J., Zimmerman, M. E., and Kohlstedt, D. L. (1998). High-temperature deformation of dry diabase with application to tectonics on Venus. *Journal of Geophysical Research: Solid Earth* 103(B1), 975–984. High-temperature ductile softening of mafic/basaltic crust above ~800 °C (`1073.15 K`) alongside Rapp & Watson (1995) informs stalled shallow-slab thermal unbending in `SphereSubduction.cpp`. [DOI](https://doi.org/10.1029/97JB02671)

Rapp, R. P. (1995). Amphibole-out phase boundary in partially melted metabasalt, its control over liquid fraction and composition, and source permeability. *Journal of Geophysical Research: Solid Earth* 100(B8), 15601–15610. Reported high-silica melt yields inform the 40% upper bound for the extractable felsic mass fraction. [DOI](https://doi.org/10.1029/95JB00913)

### Fractional crystallization of hydrous arc basalt

Nandedkar, R. H. (2014). *Evolution of hydrous mantle-derived calc-alkaline liquids by fractional crystallization at 0.7 and 0.4 GPa — an experimental study*. ETH Zürich, doctoral thesis 21411. Tables 5.2–5.3 give the 0.4 GPa RN28-2 endpoint (920 °C, 21.8 wt% residual liquid at 64 wt% dry SiO₂) and the early ultramafic cumulate sequence through RN23 (18.0 wt% crystals before plagioclase) normalized to the 0.97 dry parent in `ArcFractionation.cpp`. [DOI](https://doi.org/10.3929/ethz-a-010093734)

Nandedkar, R. H., Ulmer, P., and Müntener, O. (2014). Fractional crystallization of primitive, hydrous arc magmas: an experimental study at 0.7 GPa. *Contributions to Mineralogy and Petrology* 167, 1015. Tables 2–4 and Figure 4 supply the 0.7 GPa 64 wt% SiO₂ interpolation (938 °C, 32.25 wt% liquid by dry parent mass, 39.8 wt% early cumulates through RN7) and 3 wt% nominal RC156 parent water in `ArcFractionation.cpp`. [DOI](https://doi.org/10.1007/s00410-014-1015-5)

Ulmer, P., Kaegi, R., and Müntener, O. (2018). Experimentally derived intermediate to silica-rich arc magmas by fractional and equilibrium crystallization at 1.0 GPa: an evaluation of phase relationships, compositions, liquid lines of descent and oxygen fugacity. *Journal of Petrology* 59(1), 11–58. Tables 2 and 4 supply the 1.0 GPa oxidizing high-Mg basalt 64 wt% SiO₂ interpolation (881 °C, 26.44 wt% liquid after 15% dry olivine correction between RC158c and RC156) and early cumulate mass loss through rk58 in `ArcFractionation.cpp`. [DOI](https://doi.org/10.1093/petrology/egy017)

Müntener, O., and Ulmer, P. (2006). Experimentally derived high-pressure cumulates from hydrous arc magmas and consequences for the seismic velocity structure of lower arc crust. *Geophysical Research Letters* 33(21), L21308. Table 1 gives the 2.60 wt% water loaded with RC158c (~3.045 wt% after dry olivine correction), supplying the 1.0 GPa hydration anchor and dense deep cumulate share used by `ArcFractionation.cpp` and `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1029/2006GL027629)

### Hydrous peridotite melting in the mantle wedge

McKenzie, D. (1969). Speculations on the Consequences and Causes of Plate Motions. *Geophysical Journal of the Royal Astronomical Society* 18(1), 1–32. Constant-viscosity corner flow between the overriding lithospheric roof and the descending slab supplies the one-way solid mantle wedge throughflow in `ArcWedge.cpp`, while analytical slab thermal assimilation shows that most of a cold slab's thermal deficit is carried into the deep mantle rather than fully equilibrated inside the shallow upper mantle, informing `UpperMantleSlabFraction = 0.35` and exact 24 Myr residence-time enthalpy conservation in `SphereTectonics.cpp` (`projectTectonicFeedbackToMantle`). [DOI](https://doi.org/10.1111/j.1365-246X.1969.tb00259.x)

England, P., and Wilkins, C. (2004). A simple analytical approximation to the temperature structure in subduction zones. *Geophysical Journal International* 159(3), 1138–1154. Equation 4, Appendix A4, and Eq. A47 give the analytic corner-flow solution and hottest wedge core temperature as a function of distance from the corner, slab slip rate, and thermal diffusivity in `ArcWedge.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.2004.02419.x)

Cagnioncle, A.-M., Parmentier, E. M., and Elkins-Tanton, L. T. (2007). Effect of solid flow above a subducting slab on water distribution and melting at convergent plate boundaries. *Journal of Geophysical Research: Solid Earth* 112, B09402. Sections 6.1–6.2 tie mantle supply and wedge temperature to continuing slab-driven corner flow, informing swept-area and slip-rate accumulation in `SphereSubduction.cpp` and `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/2007JB004934)

Wada, I., and Wang, K. (2009). Common depth of slab–mantle decoupling: Reconciling diversity and uniformity of subduction zones. *Geochemistry, Geophysics, Geosystems* 10, Q10009. Sections 4.1 and 5.2 distinguish the cold, decoupled forearc from the advecting subarc wedge and establish the ~70–80 km global slab–mantle decoupling depth, motivating sampling ductile corner flow only once the slab reaches arc depth in `SphereSubduction.cpp` and capping the overriding thermal lid above active arcs (`ArcDecouplingDepthM = 70 km`) in `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/2009GC002570)

Grove, T. L., Till, C. B., and Krawczynski, M. J. (2012). The role of H₂O in subduction zone magmatism. *Annual Review of Earth and Planetary Sciences* 40, 413–439. Buoyant slab-derived fluids ascending into the hot core of the sub-arc mantle wedge (~55 km, ~1.8 GPa) and fluxing reactive peridotite at ~0.18 wt% bulk H₂O inform `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1146/annurev-earth-042711-105310)

Syracuse, E. M., van Keken, P. E., Abers, G. A., Suetsugu, D., Bina, C., Inoue, T., Wiens, D., and Jellinek, M. (2010). The global range of subduction zone thermal models. *Physics of the Earth and Planetary Interiors* 183(1–2), 73–90. Sub-arc mantle-wedge corner flow, slab-top conductive thermal boundary-layer heating, and thermal budgets of slabs traversing the 660 km upper mantle inform `wedgePotential` in `SphereMeltSupply.cpp`, `SphereSlabPath.cpp`, and `UpperMantleSlabFraction = 0.35` with localized down-dip cooling in `SphereTectonics.cpp`. [DOI](https://doi.org/10.1016/j.pepi.2010.02.004)

Katz, R. F., Spiegelman, M., and Langmuir, C. H. (2003). A new parameterization of hydrous mantle melting. *Geochemistry, Geophysics, Geosystems* 4(9), 1073. Equations 1–19 and Table 2 supply the equilibrium melting curve across clinopyroxene exhaustion, water partitioning and the pressure-dependent saturation limit in `ArcPetrology.cpp`. Fig. 2 supplies the reference 15 mass percent clinopyroxene. `MagmaticWater.cpp` uses Eqs. 17–18 for the high-pressure saturation continuation and extraction of water by equilibrium batch melting with $D = 0.01$. [DOI](https://doi.org/10.1029/2002GC000433)

`MantleMelting.cpp` reuses the same dry curve for decompressing mantle, extended to 10 GPa (~309 km) with hydrous solidus depression (`waterMassFraction`). It applies Eq. 23 and Table 2 with fixed solid expansivity and density and with cooling from the entropy of fusion, integrating melt fraction, latent-cooled potential temperature weighted by melt production, and Eq. 18 batch water extraction independently at each tabulated column's onset depth.

Herzberg, C., Raterron, P., and Zhang, J. (2000). New experimental observations on the anhydrous solidus for peridotite KLB-1. *Geochemistry, Geophysics, Geosystems* 1(11), 1051. [DOI](https://doi.org/10.1029/2000GC000089) and Hirschmann, M. M. (2000). Mantle solidus: Experimental constraints and the effects of peridotite composition. *Geochemistry, Geophysics, Geosystems* 1(10), 1042. [DOI](https://doi.org/10.1029/2000GC000070). High-pressure KLB-1 peridotite solidus/liquidus flattening above 3.5 GPa constrains the $C^1$ rational continuation to 10 GPa in `ArcPetrology.cpp` and `MantleMelting.cpp`.

### IAPWS 1992: water phase equilibrium

International Association for the Properties of Water and Steam (1992). *Revised Supplementary Release on Saturation Properties of Ordinary Water Substance*, SR1-86(1992). [IAPWS release](https://iapws.org/technical-guidance/release/Supp-sat)
- **Model:** Saturation vapor pressure and saturated liquid and vapor densities (Eqs. 1–3). The difference in saturated enthalpies sets the latent heat (Eqs. 6–7). The column energy integrates the temperature-dependent latent heat over the mass of steam along the saturation curve.
- **Used in:** `@simulation/src/sphere/fn/WaterPhase.cpp` and the surface energy reservoir in `@simulation/src/sphere/fn/PlanetHeat.cpp`.

### Atmosphere–ocean inorganic carbon equilibrium

International Association for the Properties of Water and Steam (2004). *Guideline on the Henry's Constant and Vapor-Liquid Distribution Constant for Gases in H₂O and D₂O at High Temperatures*, G7-04. Eq. 3 and Table 2 supply the CO₂ Henry coefficient along the pure-water saturation curve. The CO₂ fit spans 274.19–642.66 K with limiting continuations to the water triple and critical points. [IAPWS guideline](https://iapws.org/technical-guidance/release/HenGuide)

Fernández-Prini, R., Alvarez, J. L., and Harvey, A. H. (2003). Henry's constants and vapor-liquid distribution constants for gaseous solutes in H₂O and D₂O at high temperatures. *Journal of Physical and Chemical Reference Data* 32, 903–916. This is the correlation underlying G7-04. [DOI](https://doi.org/10.1063/1.1564818)

Weiss, R. F. (1974). Carbon dioxide in water and seawater: the solubility of a non-ideal gas. *Marine Chemistry* 2(3), 203–215. Eq. 12 and Table I supply the seawater-to-freshwater ratio for neutral dissolved CO₂ at 0–40 °C. [DOI](https://doi.org/10.1016/0304-4203(74)90015-2)

Plummer, L. N., and Busenberg, E. (1982). The solubilities of calcite, aragonite and vaterite in CO₂-H₂O solutions between 0 and 90 °C, and an evaluation of the aqueous model for the system CaCO₃-CO₂-H₂O. *Geochimica et Cosmochimica Acta* 46(6), 1011–1040. The freshwater dissociation expressions supply bicarbonate and carbonate speciation through 250 °C. The calcite activity product is fitted to 90 °C. [DOI](https://doi.org/10.1016/0016-7037(82)90056-4)

Millero, F. J., Graham, T. B., Huang, F., Bustos-Serrano, H., and Pierrot, D. (2006). Dissociation constants of carbonic acid in seawater as a function of salinity and temperature. *Marine Chemistry* 100(1–2), 80–94. Eqs. 14–17 and Table 5 supply the salinity shifts of the two dissociation constants on the seawater pH scale over 0–50 °C and salinities 1–50. [DOI](https://doi.org/10.1016/j.marchem.2005.12.001)

Mucci, A. (1983). The solubility of calcite and aragonite in seawater at various salinities, temperatures, and one atmosphere total pressure. *American Journal of Science* 283(7), 780–799. Eq. 19 and Table 7 supply the stoichiometric calcite salinity correction over 5–40 °C and salinities 5–44. [DOI](https://doi.org/10.2475/ajs.283.7.780)

International Association for the Properties of Water and Steam (2024). *Revised Release on the Ionization Constant of H₂O*, R11-24. Eqs. 2–4 and Table 1 supply the water ionization product along the saturated pure-water density curve from SR1-86(1992). [IAPWS release](https://iapws.org/technical-guidance/release/Ionization)

`@simulation/src/sphere/fn/CarbonChemistry.cpp` closes the combined gas and dissolved carbon inventory with carbonate alkalinity and water self-ionization. It uses the well-mixed gas column's partial pressure as CO₂ fugacity and approximates seawater with the fitted salinity shifts. Salinity shifts approach zero in the dilute limit. Ionic terms and salt corrections hold their endpoint values beyond the calibrated warm or high-salinity ranges. These approximations limit the pH and calcite saturation estimates for concentrated brines and hot, high-pressure waters. The aqueous diagnostic includes three dissolved carbon species and a pure-water hydroxide correction. Individual calcium ion pairs, other weak acid buffers and pressure-dependent activity corrections are unresolved.

### Magmatic and slab carbon

Marty, B. (2012). The origins and concentrations of water, carbon, nitrogen and noble gases on Earth. *Earth and Planetary Science Letters* 313–314, 56–66. [DOI](https://doi.org/10.1016/j.epsl.2011.10.040)

Hirschmann, M. M. (2018). Comparative deep Earth volatile cycles: The case for C recycling from exosphere/mantle fractionation of major (H₂O, C, N) volatiles and from H₂O/Ce, CO₂/Ba, and CO₂/Nb exosphere ratios. *Earth and Planetary Science Letters* 502, 262–273. [DOI](https://doi.org/10.1016/j.epsl.2018.06.030)

Dasgupta, R., and Hirschmann, M. M. (2010). The deep carbon cycle and melting in Earth's interior. *Earth and Planetary Science Letters* 298(1–2), 1–13. [DOI](https://doi.org/10.1016/j.epsl.2010.06.039). Together with Marty (2012) and Hirschmann (2018), constrains the primitive Bulk Silicate Earth carbon budget (`200 ppm` CO₂-equivalent) seeded in `PlanetCarbon.cpp` and intrusive/extrusive volcanic carbon degassing in `SphereHeatPipes.cpp`.

Hirschmann, M. M. (2012). Magma ocean influence on early atmosphere mass and composition. *Earth and Planetary Science Letters* 341–344, 48–57. [DOI](https://doi.org/10.1016/j.epsl.2012.06.015)

Hier-Majumder, S., and Hirschmann, M. M. (2017). The origin of volatiles in the Earth's mantle. *Geochemistry, Geophysics, Geosystems* 18(8), 3078–3092. [DOI](https://doi.org/10.1002/2017GC006937). Together with Hirschmann (2012), establishes the ~410 km (~14 GPa) diamond-saturation redox boundary governing the oxidized upper-mantle magma-ocean degassing fraction (`0.166`) in `PlanetCarbon.cpp`.

Sleep, N. H., and Zahnle, K. (2001). Carbon dioxide cycling and implications for climate on ancient Earth. *Journal of Geophysical Research: Planets* 106(E1), 1373–1399. Hadean post-solidification CO₂ inventory (~35–47 bar) and rapid seafloor-carbonation drawdown into a temperate ocean inform `PlanetEvolution.cpp` and `CarbonWeathering.cpp`. [DOI](https://doi.org/10.1029/2000JE001247)

Alt, J. C., and Teagle, D. A. H. (1999). The uptake of carbon during alteration of ocean crust. *Geochimica et Cosmochimica Acta* 63(10), 1527–1535. Stoichiometric hydrothermal carbonation capacity of newly formed oceanic crust (`8.0 Tmol/yr` × normalized spreading rate) informs the seafloor weathering supply cap in `CarbonWeathering.cpp`. [DOI](https://doi.org/10.1016/S0016-7037(99)00123-4)

Saal, A. E., Hauri, E. H., Langmuir, C. H., and Perfit, M. R. (2002). Vapour undersaturation in primitive mid-ocean-ridge basalt and the volatile content of Earth's upper mantle. *Nature* 419, 451–455. Depleted upper-mantle MORB-source carbon reference alongside the primitive BSE inventory in `PlanetCarbon.cpp`. [DOI](https://doi.org/10.1038/nature01073)

Rosenthal, A., Hauri, E. H., and Hirschmann, M. M. (2015). Experimental determination of C, F, and H partitioning between mantle minerals and carbonated basalt, CO₂/Ba and CO₂/Nb systematics of partial melting, and the CO₂ contents of basaltic source regions. *Earth and Planetary Science Letters* 412, 77–87. The bulk peridotite carbon partition coefficient of 0.00055 weights the batch extraction moment in the decompression table and the wedge melt. [DOI](https://doi.org/10.1016/j.epsl.2014.11.044)

Dixon, J. E., Stolper, E. M., and Holloway, J. R. (1995). An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I. Calibration and solubility models. *Journal of Petrology* 36(6), 1607–1631. The 0.5 ppm CO₂ at 1 bar and 1200 °C and 23 cm³/mol volume term set basalt saturation. Treating the exsolved phase as pure CO₂ at the confining pressure approximates the upper bound on carbon retained at extrusion. [Paper](https://digitalcommons.usf.edu/msc_facpub/1337/)

Kelemen, P. B., and Manning, C. E. (2015). Reevaluating carbon fluxes in subduction zones, what goes down, mostly comes up. *Proceedings of the National Academy of Sciences* 112(30), E3997–E4006. Estimated modern input of 39–66 Mt C/yr and volcanic output of 18–43 Mt C/yr inform the fallback half returned to the surface in `PlanetCarbon.cpp` (`stepSlabCarbon` when `useFallbackReturn` is true, i.e., without resolved slab-path compression) alongside `Lan et al. (2023)` P–T carbonate dissolution on resolved slabs. [DOI](https://doi.org/10.1073/pnas.1507889112)

### Kenrick and Crane 1997; Morris et al. 2018: terrestrial colonization by land plants *(reserved for future biosphere model)*
Kenrick, P., Crane, P. R. (1997). The origin and early evolution of plants on land. *Nature* 389, 33–39. doi:10.1038/37918

Morris, J. L., Puttick, M. N., Clark, J. W., Edwards, D., Kenrick, P., Pressel, S., Wellman, C. H., Yang, Z., Schneider, H., Donoghue, P. C. J. (2018). The timescale of early land plant evolution. *Proceedings of the National Academy of Sciences* 115(10), E2274–E2283. doi:10.1073/pnas.1719588115
- **Status:** reference context only — in the current abiotic simulation, `landFlora` stays strictly `0.0` (reserved placeholder in `@simulation/src/sphere/type/SpherePlanet.hpp`, `@simulation/src/sphere/fn/PlanetEvolution.cpp`, `@simulation/src/sphere/fn/SphereQuery.cpp`).

### Bown, Lees and Young 2004: Mesozoic–Cenozoic pelagic calcareous nannoplankton chalk *(reserved for future biosphere model)*
Bown, P. R., Lees, J. A., Young, J. R. (2004). Calcareous nannoplankton evolution and diversity through time. In *Coccolithophores: From Molecular Processes to Global Impact* (eds. H. R. Thierstein, J. R. Young), Springer, 481–508. doi:10.1007/978-3-662-06278-4_18
- **Status:** reference context only — in the current abiotic simulation, `pelagicChalk` stays strictly `0.0` (reserved placeholder in `@simulation/src/sphere/type/SpherePlanet.hpp`, `@simulation/src/sphere/fn/PlanetEvolution.cpp`, `@simulation/src/sphere/fn/SphereQuery.cpp`).

### Mantle structure, stagnant-lid boundary layer and deep crustal hot zones

Mitrovica, J. X., and Forte, A. M. (2004). A new inference of mantle viscosity based upon joint inversion of convection and glacial isostatic adjustment data. *Earth and Planetary Science Letters* 225(1–2), 177–189. Whole-mantle effective convective viscosity (`1.5e21 Pa s` at `Tp = 1600 K`, bridging `UpperMantleRefViscosity = 3.5e20 Pa s` upper mantle and ~20x stiffer lower mantle) informs `mantleSolidLogViscosity` in `PlanetHeat.cpp` and Stokes buoyancy scaling in `SphereMantleSample.cpp`. [DOI](https://doi.org/10.1016/j.epsl.2004.06.005)

Solomatov, V. S. (1995). Scaling of temperature- and stress-dependent viscosity convection. *Physics of Fluids* 7(2), 266–274. Conductive lid thickness as the controlling upper thermal boundary layer (`std::max(boundaryM, depth)` rather than double-counting series boundary layers) informs `LidConductance.cpp`. [DOI](https://doi.org/10.1063/1.868624)

Schubert, G., Turcotte, D. L., and Olson, P. (2001). *Mantle Convection in the Earth and Planets*. Cambridge University Press. Spherical-shell Rayleigh–Bénard convective wavelength selection and mode dispersion inform `SphereMantle.cpp`. [DOI](https://doi.org/10.1017/CBO9780511612879)

Becker, T. W., and Boschi, L. (2002). A comparison of tomographic and geodynamic mantle models. *Geochemistry, Geophysics, Geosystems* 3(1), 1003. Broadband spherical-harmonic mantle thermal heterogeneity spectrum across `l = 2..6` informs the supercritical Rayleigh–Bénard dispersion in `SphereMantle.cpp`. [DOI](https://doi.org/10.1029/2001GC000168)

Eisenstat, S. C., and Walker, H. F. (1996). Choosing the forcing terms in an inexact Newton method. *SIAM Journal on Scientific Computing* 17(1), 16–32. Adaptive linear CG forcing tolerance (`tolScale` during early outer Picard passes) informs `SphereRheology.cpp` and `LidMomentum.cpp`. [DOI](https://doi.org/10.1137/0917003)

Hager, B. H., and O'Connell, R. J. (1979). Kinematic models of large-scale flow in the Earth's mantle. *Journal of Geophysical Research: Solid Earth* 84(B3), 1031–1048. Plate-driven toroidal Couette shearing (`0.5 * v_tor`, projected via Helmholtz decomposition with zero poloidal self-advection) of upper-mantle thermal anomalies informs the coupled plate-velocity advection in `SphereMantle.cpp`, `SpectralBasis.cpp`, and `SphereTectonics.cpp`. [DOI](https://doi.org/10.1029/JB084iB03p01031)

Bermejo, R., and Staniforth, A. (1992). The conversion of semi-Lagrangian advection schemes to quasi-monotone schemes. *Monthly Weather Review* 120(11), 2622–2632. Quasi-monotone transpolar bicubic semi-Lagrangian interpolation (`interpolateMantleCubic`) informs anomaly advection in `SphereMantle.cpp`. [DOI](https://doi.org/10.1175/1520-0493(1992)120<2622:TCATSL>2.0.CO;2)

Ito, K., and Kennedy, G. C. (1971). An experimental study of the basalt–garnet granulite–eclogite transition. In *The Structure and Physical Properties of the Earth's Crust*, AGU Geophysical Monograph Series 14, 303–314. Together with Green & Ringwood (1967), bounds the ~1.15 GPa garnet-granulite to eclogite density transition for mafic lower-crust foundering in `SphereCrust.cpp`. [DOI](https://doi.org/10.1029/GM014p0303)

Annen, C., Blundy, J. D., and Sparks, R. S. J. (2006). The genesis of intermediate and silicic magmas in deep crustal hot zones. *Journal of Petrology* 47(3), 505–539. Deep crustal MASH hot-zone differentiation of hydrous arc basalts into buoyant felsic melts and dense garnet-bearing ultramafic cumulates, plus solid conductive roof cooling and transient host-rock cooling halos (`<= 35 km`; see also Marsh 1989), inform `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1093/petrology/egi084)

### Subduction initiation, trench topography and sharp contact transport

Li, Y., and Gurnis, M. (2024). Rapid shear zone weakening during subduction initiation. *Proceedings of the National Academy of Sciences* 121(44), e2404939121. Localized plastic convergence along candidate plate-boundary faults relative to flanking lithosphere (`lidContactCompression` in `LidContact.cpp` and `LidMomentum.hpp`) and advected, thermally healing fault plastic slip (`faultPlasticSlipM` in `SphereTectonics.cpp`, `SphereCrustTransport.cpp`, `SphereRheology.cpp`, `SphereSubduction.cpp`, `SphereSlabPath.hpp`, characteristic weakening slip `6 km`) weaken brittle yield on inherited shear zones. [DOI](https://doi.org/10.1073/pnas.2404939121)

Buck, W. R., Lavier, L. L., and Poliakov, A. N. B. (2005). Modes of faulting at mid-ocean ridges. *Nature* 434, 719–723. Axial stretching models motivate using localized plastic extension (`localizedOpening` in `LidContact.cpp`, `SphereRheology.hpp`, and `SphereTectonics.cpp`) resolved with the same central-versus-flanking strain stencil used for shortening, bounded by actual chord extension. [DOI](https://doi.org/10.1038/nature03358)

Sizova, E., Gerya, T., Brown, M., and Perchuk, L. L. (2010). Subduction styles in the Precambrian: Insight from numerical experiments. *Lithos* 116(3–4), 209–229. Together with van Hunen & van den Berg (2008), Cloos (1993), and Stern (2002), informs spontaneous coherent oceanic slab subduction (`rock.excessKgM2 > 0`, whole-column negative buoyancy against `MantleDensity`) in `SphereSubduction.cpp` and `continentalJamThicknessM` (Cloos 1993 Fig. 6 equilibrium against a 95 km Stein & Stein 1992 / 7.1 km White et al. 1992 oceanic plate) in `SphereColumnLoad.cpp`. [DOI](https://doi.org/10.1016/j.lithos.2009.05.028)

Zhong, S., and Gurnis, M. (1994). Controls on trench topography from dynamic models of subducted slabs. *Journal of Geophysical Research: Solid Earth* 99(B8), 15683–15695. Dynamic trench drawdown saturation (<= 6.5 km below abyssal plain) from viscous slab suction and free-edge broken-plate decoupling inform `updateSphereElevation` in `SphereSurface.cpp`. [DOI](https://doi.org/10.1029/94JB00809)

Billen, M. I., and Gurnis, M. (2001). A low viscosity wedge in subduction zones. *Earth and Planetary Science Letters* 193(1–2), 227–236. Mantle-wedge viscous decoupling and local flexural trench half-wavelength $\pi\alpha$ controlling trench depth inform `updateSphereElevation` in `SphereSurface.cpp`. [DOI](https://doi.org/10.1016/S0012-821X(01)00482-4)

Gaskell, P. H., and Lau, A. K. C. (1988). Curvature-compensated convective transport: SMART, a new boundedness-preserving transport algorithm. *International Journal for Numerical Methods in Fluids* 8(6), 617–641. Bounded compressive advection at steep material discontinuities informs the ocean–continent margin flux blend in `SphereCrustTransport.cpp`. [DOI](https://doi.org/10.1002/fld.1650080602)

Ubbink, O., and Issa, R. I. (1999). A method for capturing sharp fluid interfaces on arbitrary meshes. *Journal of Computational Physics* 153(1), 26–50. Bounded ULTIMATE-QUICKEST normalized-variable flux reconstruction (`phiUQ`) restricted smoothly to the outer abyssal toe (`low < 200 m && m < 1.5 km && high > 1.5 km`, blended via `toeWeight`) prevents trace numerical felsic films on abyssal plains while leaving graded continental shelves (`1.5–35 km`) governed by monotonic Barth–Jespersen linear reconstruction in `SphereCrustTransport.cpp`. [DOI](https://doi.org/10.1006/jcph.1999.6276)

Anderson, E. M. (1951). *The Dynamics of Faulting and Dyke Formation with Applications to Britain* (2nd ed.). Oliver & Boyd, Edinburgh. Normal-versus-thrust faulting strength asymmetry (~0.30x lower yield in extension than compression) informs `LidStrength.cpp` and `SphereRheology.cpp`.

Evans, B., and Goetze, C. (1979). The temperature variation of hardness of olivine and its implication for polycrystalline yield stress. *Journal of Geophysical Research* 84(B10), 5505–5524. Low-temperature olivine Peierls plasticity law informs `computePeierlsYieldPa` / `tempStrengthAt` in `LidStrength.cpp`. [DOI](https://doi.org/10.1029/JB084iB10p05505)

Gleason, G. C., and Tullis, J. (1995). A flow law for dislocation creep of quartz aggregates determined with the molten salt cell. *Tectonophysics* 247(1–4), 1–23. Wet quartzite dislocation-creep flow law ($A = 1.1\times 10^{-4}\text{ MPa}^{-4}\text{ s}^{-1} = 1.1\times 10^{-28}\text{ Pa}^{-4}\text{ s}^{-1}$, $n = 4.0$, $Q = 223\text{ kJ/mol}$) supplies continental lower-crustal ductile rheology ("jelly sandwich") in `LidStrength.cpp`. [DOI](https://doi.org/10.1016/0040-1951(95)00011-B)

Hubbert, M. K., and Rubey, W. W. (1959). Role of fluid pressure in mechanics of overthrust faulting: I. Mechanics of fluid-filled porous solids and its application to overthrust faulting. *Geological Society of America Bulletin* 70(2), 115–166. Pore-fluid reduction of effective lithospheric Byerlee friction in hydrated crust informs `SphereRheology.cpp`. [DOI](https://doi.org/10.1130/0016-7606(1959)70[115:ROFPIM]2.0.CO;2)

Davies, G. F. (1994). Thermomechanical erosion of the lithosphere by mantle plumes. *Journal of Geophysical Research* 99(B8), 15,709–15,722; and Sleep, N. H. (1994). Lithospheric thinning by midplate mantle plumes and the thermal history of hot plume material ponded at sublithospheric depths. *Journal of Geophysical Research* 99(B5), 9327–9343. Basal convective plume erosion of thick cratonic lithosphere informs `SphereLid.cpp`. [DOI](https://doi.org/10.1029/94JB00119) · [DOI](https://doi.org/10.1029/94JB00240)

Walker, H. F., and Ni, P. (2011). Anderson acceleration for fixed-point iterations. *SIAM Journal on Numerical Analysis* 49(4), 1715–1735; and Spiegelman, M., May, D. A., and Wilson, C. R. (2016). On the solvability of incompressible Stokes with viscoplastic rheologies in geodynamics. *Geochemistry, Geophysics, Geosystems* 17(6), 2213–2238. Safeguarded Anderson-accelerated Picard viscoplastic iteration in `log(lengthSquared)` space informs `SphereRheology.cpp`. [DOI](https://doi.org/10.1137/10078356X) · [DOI](https://doi.org/10.1002/2015GC006228)

Stolper, E., Walker, D., Hager, B. H., and Hays, J. F. (1981). Melt segregation from partially molten source regions: The importance of melt density and source region size. *Journal of Geophysical Research* 86(B7), 6261–6271. Lower density of molten silicate magma (~0.90x solid) informs `SphereColumnLoad.cpp`. [DOI](https://doi.org/10.1029/JB086iB07p06261)

Reuss, A. (1929). Berechnung der Fließgrenze von Mischkristallen auf Grund der Plastizitätsbedingung für Einkristalle. *Zeitschrift für Angewandte Mathematik und Mechanik* 9(1), 49–58. Reuss harmonic compliance averaging (`harmonicTriLength` in `LidMomentumInternal.hpp` / `LidMomentum.cpp`) and stress-consistent nodal strain partitioning (`recoverLidMomentumStrain` in `LidContact.cpp`) preserve narrow 1-cell fault localization. [DOI](https://doi.org/10.1002/zamm.19290090104)

Burov, E. B., and Watts, A. B. (2006). The long-term strength of continental lithosphere: "jelly sandwich" or "crème brûlée"? *GSA Today* 16(1), 4–10. Weak wet-quartz lower crust between brittle upper crust and strong upper mantle ("jelly sandwich") informs `LidStrength.cpp`. [DOI](https://doi.org/10.1130/1052-5173(2006)016<4:TLTSOC>2.0.CO;2)

Mei, S., Suzuki, A. M., Kohlstedt, D. L., Dixon, N. A., and Durham, W. B. (2010). Experimental constraints on the strength of the lithospheric mantle. *Journal of Geophysical Research: Solid Earth* 115, B08204. Quadratic-stress Peierls plasticity prefactor ensuring smooth positive high-stress olivine flow across all temperatures informs `computePeierlsYieldPa` / `tempStrengthAt` in `LidStrength.cpp`. [DOI](https://doi.org/10.1029/2009JB006873)

Giordano, D., Russell, J. K., and Dingwell, D. B. (2008). Viscosity of magmatic liquids: A model. *Earth and Planetary Science Letters* 271(1–4), 123–134. Temperature- and dissolved-H₂O-dependent VFT silicate melt viscosity informs `basaltMeltViscosityPaS` in `DikeAscent.cpp`. [DOI](https://doi.org/10.1016/j.epsl.2008.03.038)

Newman, S., and Lowenstern, J. B. (2002). VolatileCalc: a silicate melt–H₂O–CO₂ solution model written in Visual Basic for Excel. *Computers & Geosciences* 28(5), 597–604. Higher H₂O solubility in rhyolitic/felsic melts relative to basalt informs `partitionMagmaticWater` in `MagmaticWater.cpp`. [DOI](https://doi.org/10.1016/S0098-3004(01)00081-4)

Bird, P. (1991). Lateral extrusion of lower crust from under high topography in the isostatic limit. *Journal of Geophysical Research: Solid Earth* 96(B6), 10275–10286. [DOI](https://doi.org/10.1029/91JB00370); Clark, M. K., and Royden, L. H. (2000). Topographic ooze: Building the eastern margin of Tibet by lower crustal flow. *Geology* 28(8), 703–706. [DOI](https://doi.org/10.1130/0091-7613(2000)28<703:TOBTEM>2.0.CO;2); Rey, P., Vanderhaeghe, O., and Teyssier, C. (2001). Gravitational collapse of the continental crust: Definition, regimes and modes. *Tectonophysics* 342(3–4), 435–449. [DOI](https://doi.org/10.1016/S0040-1951(01)00174-3); and Rosenberg, C. L., and Handy, M. R. (2005). Experimental deformation of partially melted granite revisited: Implications for the continental crust. *Journal of Metamorphic Geology* 23(1), 19–28. [DOI](https://doi.org/10.1111/j.1525-1314.2005.00555.x). Lower-crustal pressure-driven channel flow informs `exchangeSphereCrust` in `SphereCrust.cpp`, and the melt-connectivity transition (MCT, ~7% partial melt) through solid-to-liquid transition (SLT, ~20–30% partial melt; Rosenberg & Handy 2005) informs buoyant sub-arc metasediment diapiric relamination in `SphereSubduction.cpp`.

Allen, P. A., and Allen, J. R. (2013). *Basin Analysis: Principles and Application to Petroleum Play Assessment* (3rd ed.). Wiley-Blackwell, ISBN 978-0-470-67376-8. Burial compaction and diagenetic/greenschist lithification of sedimentary basins deeper than ~4 km informs sediment-to-crust compaction in `SphereCrust.cpp`.

White, R., and McKenzie, D. (1989). Magmatism at rift zones: The generation of volcanic continental margins and flood basalts. *Journal of Geophysical Research: Solid Earth* 94(B6), 7685–7729. Decompression melting during continental lithospheric rifting and thinning informs `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/JB094iB06p07685)

White, S. M., Crisp, J. A., and Spera, F. J. (2006). Long-term volumetric eruption rates and magma budgets. *Geochemistry, Geophysics, Geosystems* 7(3), Q03010. Arc intrusive-to-extrusive ratios and brittle-ductile conduit roofs inform `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1029/2005GC001002)

Byerlee, J. (1978). Friction of rocks. *Pure and Applied Geophysics* 116(4–5), 615–626. Exact piecewise rock frictional strength ($\tau = 0.85\,\sigma_n'$ for $\sigma_n' < 200\text{ MPa}$; $\tau = 50\text{ MPa} + 0.60\,\sigma_n'$ for $\sigma_n' \ge 200\text{ MPa}$) supplies `ByerleeLowFriction`, `ByerleeHighFriction`, and `ByerleeHighCohesionPa` in `Crust.hpp`, `LidStrength.cpp`, `SphereRheology.cpp`, and `SphereSlabPath.cpp`. [DOI](https://doi.org/10.1007/BF00876528)

Bürgmann, R., and Dresen, G. (2008). Rheology of the lower crust and upper mantle: Evidence from rock mechanics, geodesy, and field observations. *Annual Review of Earth and Planetary Sciences* 36, 531–567. Reviews lower-crustal quartz-feldspar viscosity bounds contextualizing the Gleason & Tullis (1995) quartzite law in `LidStrength.cpp`. [DOI](https://doi.org/10.1146/annurev.earth.36.031207.124326)

Saffer, D. M., and Tobin, H. J. (2011). Hydrogeology and mechanics of subduction zone forearcs: Fluid flow and pore pressure. *Annual Review of Earth and Planetary Sciences* 39, 157–186. Elevated pore-fluid pressure and weak phyllosilicate/serpentinite gouge reducing effective wet oceanic friction inform `SphereRheology.cpp`. [DOI](https://doi.org/10.1146/annurev-earth-040610-133408)

UNESCO (1981). *Tenth Report of the Joint Panel on Oceanographic Tables and Standards*. UNESCO Technical Papers in Marine Science 36. Standard surface seawater density (`1025 kg/m³`) and liquid water heat capacity (`4184 J/(kg·K)`) inform `Water.hpp`, `SphereSurface.cpp`, and `Impacts.cpp`.

Lister, C. R. B. (1974). On the penetration of water into hot rock. *Geophysical Journal of the Royal Astronomical Society* 39(3), 465–509; and Hardee, H. C. (1980). Solidification in Kilauea Iki lava lake. *Journal of Volcanology and Geothermal Research* 7(3–4), 211–223. Submarine thermal-contraction cracking front advance speed (`HydrothermalCrackSpeedMps = 3.0e-7 m/s`, Table 1 & §4; $\mathrm{Nu}_{\text{hydro}} = u_{\text{crack}} H / \kappa$) and subaerial lava-lake crust solidification inform `coolStock` in `SphereHeatPipes.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.1974.tb05468.x) · [DOI](https://doi.org/10.1016/0377-0273(80)90030-X)

Neukum, G., Ivanov, B. A., and Hartmann, W. K. (2001). Cratering records in the inner Solar System in relation to the lunar reference system. *Space Science Reviews* 96, 55–86; Ivanov, B. A. (2001). Mars/Moon cratering rate ratio estimates. *Space Science Reviews* 96, 87–104; Stuart, J. S., and Binzel, R. P. (2004). Bias-corrected population, size distribution, and impact hazard for the near-Earth objects. *Icarus* 170(2), 295–311; and Marchi, S., Bottke, W. F., Elkins-Tanton, L. T., Bierhaus, M., Wuennemann, K., Morbidelli, A., and Kring, D. A. (2014). Widespread mixing and burial of Earth's Hadean crust by asteroid impacts. *Nature* 511, 578–582. Direct Poisson impactor sampling, present-day Chicxulub cadence (~1 per 100 Myr), and Hadean Late Veneer flux saturation inform `ImpactHistory.cpp`. [DOI](https://doi.org/10.1023/A:1011989004263) · [DOI](https://doi.org/10.1023/A:1011941121102) · [DOI](https://doi.org/10.1016/j.icarus.2004.03.018) · [DOI](https://doi.org/10.1038/nature13539)

Sleep, N. H., Zahnle, K. J., Kasting, J. F., and Morowitz, H. J. (1989). Annihilation of ecosystems by large asteroid impacts on the early Earth. *Nature* 342, 139–142; and Zahnle, K. J., and Sleep, N. H. (2006). Impacts and the early evolution of life. In *Comets and the Origin and Evolution of Life* (eds. P. J. Thomas et al.), Springer, 207–251. Giant-impact ocean vaporization coupling informs `applyCratersToPlanet` in `Impacts.cpp`. [DOI](https://doi.org/10.1038/342139a0)

### Dynamic albedo, hydrological scaling, weathering and carbonate kinetics

Donohoe, A., and Battisti, D. S. (2011). Atmospheric and surface contributions to planetary albedo. *Journal of Climate* 24(16), 4402–4418; and Stephens, G. L., O'Brien, D., Webster, P. J., Pilewski, P., Kato, S., and Li, J. (2015). The albedo of Earth. *Reviews of Geophysics* 53(1), 141–163. Clear-sky vs cloudy planetary Bond albedo decomposition combining magma, ocean, sea-ice, snow, land, and cloud cover informs `localBondAlbedo` in `SpectralAir.cpp` and benchmarks `PlanetClouds.cpp` / `CloudRadiation.cpp`. [DOI](https://doi.org/10.1175/2011JCLI3946.1) · [DOI](https://doi.org/10.1002/2014RG000449)

Held, I. M., and Hou, A. Y. (1980). Nonlinear axially symmetric circulations in a nearly inviscid atmosphere. *Journal of the Atmospheric Sciences* 37(3), 515–533. Rotation-rate scaling of the Hadley cell meridional extent ($\phi_H \propto \Omega^{-1/2}$) informs wind and rainfall belts in `SphereClimate.cpp`, `SphereOcean.cpp`, and `SpectralAir.cpp`. [DOI](https://doi.org/10.1175/1520-0469(1980)037<0515:NASCIA>2.0.CO;2)

Held, I. M., and Soden, B. J. (2006). Robust responses of the hydrological cycle to global warming. *Journal of Climate* 19(21), 5686–5699; and Allen, M. R., and Ingram, W. J. (2002). Constraints on future changes in climate and the hydrologic cycle. *Nature* 419, 224–232. Radiative-convective Clausius–Clapeyron precipitation scaling (~2–3%/K) informs `evaluateClimate` in `SphereClimate.cpp`. [DOI](https://doi.org/10.1175/JCLI3990.1) · [DOI](https://doi.org/10.1038/nature01092)

West, A. J. (2012). Thickness of the chemical weathering zone and implications for erosional and climatic drivers of weathering and for carbon-cycle feedbacks. *Geology* 40(9), 811–814. Exhumation-rate-limited continental silicate weathering supply informs `landSupplyRateMolM2Yr` in `CarbonWeathering.cpp`. [DOI](https://doi.org/10.1130/G33041.1)

Millero, F. J. (1995). Thermodynamics of the carbon dioxide system in the oceans. *Geochimica et Cosmochimica Acta* 59(4), 661–677. Equation 63 seawater-scale water ionization shift $pK_w^*(T, S)$ informs `waterIonization` in `CarbonChemistry.cpp`. [DOI](https://doi.org/10.1016/0016-7037(94)00354-O)

Ellis, A. J. (1959). The solubility of calcite in carbon dioxide solutions. *American Journal of Science* 257(5), 354–365. High-temperature retrograde calcite solubility above 90 °C informs `calciteSolubility` in `CarbonChemistry.cpp`. [DOI](https://doi.org/10.2475/ajs.257.5.354)

Duan, Z., and Zhang, Z. (2006). Equation of state of the H₂O, CO₂, and H₂O–CO₂ systems up to 10 GPa and 2573.15 K: Molecular dynamics simulations with ab initio potential surface. *Geochimica et Cosmochimica Acta* 70, 2311–2324. Equations 9–11 and Table 4 supply pure CO₂ fugacity for the 1200 °C Dixon pressure table through 100 MPa in `BasaltCarbonSolubility.cpp`. [DOI](https://doi.org/10.1016/j.gca.2006.02.009)

Pan, V., Holloway, J. R., and Hervig, R. L. (1991). The pressure and temperature dependence of carbon dioxide solubility in tholeiitic basalt melts. *Geochimica et Cosmochimica Acta* 55(6), 1587–1595. Table 2 (543 ppm at 100 MPa; 0.77 and 1.21 wt% at 1 and 1.5 GPa) and Figure 7 (~0.33 and 1.60 wt% at 0.5 and 2 GPa) close high-pressure basalt CO₂ solubility above 100 MPa in `BasaltCarbonSolubility.cpp`. [DOI](https://doi.org/10.1016/0016-7037(91)90130-W)

Zhong, S., and Mucci, A. (1989). Calcite and aragonite precipitation from seawater solutions of various salinities: Precipitation rates and overgrowth compositions. *Chemical Geology* 78(3–4), 283–299; and Zeebe, R. E., and Westbroek, P. (2003). A simple model for the CaCO₃ saturation state of the ocean: The "Strangelove," the "Neritan," and the "Cretan" Ocean. *Geochemistry, Geophysics, Geosystems* 4(12), 1104. Kinetic calcite precipitation $P = k_p (\Omega - 1)^n$ and buried vs reactive marine carbonate pools inform `stepPlanetCarbon` in `PlanetCarbon.cpp`. [DOI](https://doi.org/10.1016/0009-2541(89)90064-8) · [DOI](https://doi.org/10.1029/2003GC000538)

Pedlosky, J. (1996). *Ocean Circulation Theory*. Springer, Berlin. Main thermocline depth (`600 m`) and first-baroclinic-mode surface intensification of wind-driven gyres inform `SphereOcean.cpp`. [DOI](https://doi.org/10.1007/978-3-662-03204-6)

### Mantle depletion, cratonic root buoyancy and trench sediment capacity

Nielsen, T. K., and Hopper, J. R. (2004). From rift to drift: Mantle melting during continental breakup. *Geochemistry, Geophysics, Geosystems* 5(7), Q07003. Section 2.3 and Table 1 give the 440 K solidus derivative (`440 D / (1 - D)`) for extracted basalt share `D` in `ArcPetrology.cpp` and `MantleMelting.cpp`. [DOI](https://doi.org/10.1029/2003GC000662)

Xie, S., and Tackley, P. J. (2004). Evolution of helium and argon isotopes in a convecting mantle. *Physics of the Earth and Planetary Interiors* 146(3–4), 417–439. Section 2.3.1 caps thermally allowed melt fraction as extractable basalt is depleted in `ArcPetrology.cpp` and `MantleMelting.cpp`. [DOI](https://doi.org/10.1016/j.pepi.2004.04.003)

Nakagawa, T., Tackley, P. J., Deschamps, F., and Connolly, J. A. D. (2012). Radial 1-D seismic structures in the deep mantle in mantle convection simulations with self-consistently calculated mineralogy. *Geochemistry, Geophysics, Geosystems* 13, Q11002. Table 1 gives the `0.17` extractable MORB fraction (`PrimordialBasaltFraction`) in `Crust.hpp` and `SphereMeltSupply.cpp`. [DOI](https://doi.org/10.1029/2012GC004325)

Schutt, D. L., and Lesher, C. E. (2006). Effects of melt depletion on the density and seismic velocity of garnet and spinel lherzolite. *Journal of Geophysical Research: Solid Earth* 111, B05401. Section 5.1 [20] gives the pressure-dependent compositional density anomaly of melt-depleted lithospheric mantle (1–7 GPa, 0–35% depletion) in `SphereColumnLoad.cpp` and `SphereCrust.cpp`. Compositional buoyancy enters the Conrad & Molnar (1997) Eq. 61 Rayleigh–Taylor lid stability rate (`unstableLidAfter`) in `SphereLid.cpp` and `SphereCrust.cpp` on the same basis as twice the depth-mean thermal density anomaly. [DOI](https://doi.org/10.1029/2003JB002950)

Lallemand, S., Peyret, M., Arcay, D., and Heuret, A. (2024). Accretion versus erosion and sediment transfer balance near the subduction interface. *Comptes Rendus Géoscience* 356, 27–51. Figure 4 and Supplementary Table S2 give the 625 m median solid sediment thickness admitted into the subduction channel (`TrenchSedimentCapacityM` in `Crust.hpp`), partitioning subducted basal sediment from accreted front cover in `SphereSubduction.cpp`. [DOI](https://doi.org/10.5802/crgeos.252)

### Subduction P–T dehydration, carbonate dissolution, sediment melting and slab bending

Hacker, B. R. (2008). H₂O subduction beyond arcs. *Geochemistry, Geophysics, Geosystems* 9, Q03001. Figure 1(a) and Table 1 supply the equilibrium pressure–temperature mineral water capacity grid (`0.5–4.0 GPa`, `300–800 °C`, using `0.03 wt%` / 300 ppm nominally anhydrous omphacite + garnet retention for the `<0.1 wt%` anhydrous eclogite field from Table 1) and water-saturated solidus used in `SlabDehydration.cpp`, `SphereSlabPath.cpp`, and `SphereSubduction.cpp` to liberate prograde pore fluid to volcanic arcs while retaining mineral-bound water in cold slabs. [DOI](https://doi.org/10.1029/2007GC001707)

Lan, C., Tao, R., Huang, F., Jiang, R., and Zhang, L. (2023). High-pressure experimental and thermodynamic constraints on the solubility of carbonates in subduction zone fluids. *Earth and Planetary Science Letters* 603, 117989. Figure 5D and Table EA2 supply the `0.5–5.0 GPa` × `300–800 °C` aqueous carbonate carbon solubility grid (`slabCarbonateMolPerKgWater` in `SlabCarbonate.cpp`), used in `SphereSlabPath.cpp`, `SphereSubduction.cpp`, and `PlanetCarbon.cpp` to partition sub-arc CO₂ degassing from deep mantle carbonate recycling. [DOI](https://doi.org/10.1016/j.epsl.2023.117989)

Hermann, J., and Spandler, C. (2008). Sediment melts at sub-arc depths: an experimental study. *Journal of Petrology* 49(4), 717–740. Tables 1–2 and Figures 7d and 9 supply wet pelite solidus (`700–725 °C` across `2.5–3.5 GPa`), dry melt fractions, and melt water saturation (`25–6 wt%`) in `SedimentMelting.cpp` and `SphereSubduction.cpp`, routing melted subducted pelitic sediment into overriding arc `magmaticCrust.felsic`. [DOI](https://doi.org/10.1093/petrology/egm073)

Hacker, B. R., Kelemen, P. B., and Behn, M. D. (2011). Differentiation of the continental crust by relamination. *Earth and Planetary Science Letters* 307(3–4), 501–516. [DOI](https://doi.org/10.1016/j.epsl.2011.05.024); and Behn, M. D., Kelemen, P. B., Hirth, G., Hacker, B. R., and Massonne, H.-J. (2011). Diapirs as the source of the sediment signature in arc lavas. *Nature Geoscience* 4(9), 641–646. [DOI](https://doi.org/10.1038/ngeo1214). Melt-lubricated diapiric detachment of buoyant subducted metasediment (up to ~80% of restite above melt connectivity, Hacker et al. 2011 §3.3 & Fig. 6; Behn et al. 2011 Fig. 3) informs sub-arc felsic relamination (`relaminateFelsic`) in `SphereSubduction.cpp`, while cold unmelted sediment stays coupled to the slab and recycles into the deep mantle.

Lallemand, S., Heuret, A., Faccenna, C., and Funiciello, F. (2008). Subduction dynamics as revealed by trench migration. *Tectonics* 27, TC3014. Equations 3–5 supply the elastic-plastic slab-bending force per trench metre $D(T_{e,\text{bend}})/(2 R_{\text{bend}}^2)$ (`slabBendingForceNPerM`, `slabHingeResistanceNPerM`, `activeSlabPullThresholdKgPerM` in `SphereSlabPath.hpp`), the megathrust decoupling ramp in `SphereRheology.cpp`, the broken-plate hinge criterion in `SphereSurface.cpp`, and equilibrium buoyant-exhumation stop depth in `SphereSlabPath.cpp` and `SphereSubduction.cpp`. [DOI](https://doi.org/10.1029/2007TC002212)

### Core cooling and exponential inner-core crystallization

Barnes, R., Luger, R., Deitrick, R., Driscoll, P., Quinn, T. R., Fleming, D. P., Smotherman, H., McDonald, D. V., Wilhelm, C., Garcia, R., Barth, P., Guyer, B., Meadows, V. S., Bitz, C. M., Gupta, P., Domagal-Goldman, S. D., and Armstrong, J. (2020). VPLanet: The Virtual Planet Simulator. *Publications of the Astronomical Society of the Pacific* 132, 024502. Appendix K and Table 10 supply the core mass (`1.95e24 kg`), heat capacity (`840 J/(kg·K)` with `0.8` adiabatic factor), iron latent heat (`750 kJ/kg`), and exponential core adiabat vs Lindemann iron solidus in $r^2$ (`CoreAdiabatM = 6.34e6 m`, `IronSolidusM = 7.0e6 m`, `CoreGruneisen = 1.3`, `CentralSolidusK = 5600 K`, yielding onset at `~4143 K`) used in `@simulation/src/sphere/fn/CoreHeat.cpp` alongside lower-mantle bridgmanite CMB boundary-layer conductance (`Lay et al. 2008`; `Mitrovica & Forte 2004`; `Tackley 2012`; `Ohta et al. 2012`; `Nimmo 2015`) and simultaneous implicit core–mantle exchange in `PlanetHeat.cpp`. [DOI](https://doi.org/10.1088/1538-3873/ab3ce8)

## Surface, Glacial & Magmatic Processes

Hallet, B., Hunter, L., and Bogen, J. (1996). Rates of erosion and sediment evacuation by glaciers: A review of field data and their implications. *Global and Planetary Change* 12(1–4), 213–235. [DOI](https://doi.org/10.1016/0921-8181(95)00021-6); Egholm, D. L., Nielsen, S. B., Pedersen, V. K., and Lesemann, J.-E. (2009). Glacial effects limiting mountain height. *Nature* 460, 884–887. [DOI](https://doi.org/10.1038/nature08263); and Koppes, M. N., and Montgomery, D. R. (2009). The relative efficacy of fluvial and glacial erosion over modern to orogenic timescales. *Nature Geoscience* 2, 644–647. [DOI](https://doi.org/10.1038/ngeo616). Temperate alpine glacial quarrying and abrasion ("glacial buzzsaw", `~0.1–2 mm/yr` on steep peaks above `0 °C`) versus cold-based polar ice-sheet protection on flat cratons (`slope -> 0`, `< -20 °C`) inform `entrainGlacialBed` and sub-freezing ice-flux routing in `SphereRivers.cpp`.

Culling, W. E. H. (1960). Analytical theory of erosion. *The Journal of Geology* 68(3), 336–344. [DOI](https://doi.org/10.1086/626663); Roering, J. J., Kirchner, J. W., and Dietrich, W. E. (1999). Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. *Water Resources Research* 35(3), 853–870. [DOI](https://doi.org/10.1029/1998WR900090); Montgomery, D. R., and Brandon, M. T. (2002). Topographic controls on erosion rates in tectonically active mountain ranges. *Earth and Planetary Science Letters* 201(3–4), 481–489. [DOI](https://doi.org/10.1016/S0012-821X(02)00725-2); and Avouac, J.-P., and Burov, E. B. (1996). Erosion as a driving mechanism of intracontinental mountain growth. *Journal of Geophysical Research: Solid Earth* 101(B8), 17747–17769. [DOI](https://doi.org/10.1029/96JB01344). Mass-conserving nonlinear hillslope creep and threshold bedrock landsliding ($D_{\text{eff}} = D_0 / (1 - (S/S_c)^2)$) above regional macro-relief thresholds inform the conservative edge-based mass-wasting pass in `SphereRivers.cpp`.

Marsh, B. D. (1989). Magma chambers. *Annual Review of Earth and Planetary Sciences* 17, 439–474. [DOI](https://doi.org/10.1146/annurev.ea.17.050189.002255). Solid conductive roof cooling (capped at the `<= 35 km` transient host-rock halo alongside Annen et al. 2006 above), internal Rayleigh–Bénard magma-chamber convection ($\mathrm{Nu} = \max(1, 0.089\,\mathrm{Ra}^{1/3})$ throttled by roof solidification-front crystal-mush viscosities `BasaltMushViscosityPaS = 1e11 Pa·s` and `FelsicMushViscosityPaS = 1e13 Pa·s`), and conservative asthenospheric drainage of excess mafic magma columns deeper than `solidLid` inform `stepSphereHeatPipes` in `SphereHeatPipes.cpp`.

## Lithospheric Mechanics & Mantle-Plate Coupling

### Volumetric locking regularization and composite bulk compliance

Hughes, T. J. R. (2000). *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis*. Dover Publications, ISBN 978-0-486-41181-1. Section 4.2 analyzes volumetric locking on equal-order linear (P1) triangular elements when bulk stiffness exceeds shear stiffness by an order of magnitude; this informs Maxwell-relaxed bulk evaluation in `@simulation/src/sphere/fn/SphereRheology.cpp` (`columnStressFromLoad`) and Reuss harmonic triangle bulk averaging in `@simulation/src/sphere/fn/LidMomentum.cpp` (`prepareLidMomentumForcing`).

Reuss, A. (1929). Berechnung der Fließgrenze von Mischkristallen auf Grund der Plastizitätsbedingung für Einkristalle. *Zeitschrift für Angewandte Mathematik und Mechanik (ZAMM)* 9(1), 49–58. Harmonic (iso-stress) Reuss series compliance averaging informs `harmonicTriLength` shear and bulk weights in `@simulation/src/sphere/fn/LidMomentum.cpp` and the intact-to-fault-zone viscosity cap in `@simulation/src/sphere/fn/LidStrength.cpp`. [DOI](https://doi.org/10.1002/zamm.19290090104)

### Subducted slab upper-mantle thermal assimilation and continental blanketing

Stein, C. A., and Stein, S. (1996). Thermo-mechanical evolution of oceanic lithosphere: Implications for the subduction process and deep earthquakes. In *Subduction: Top to Bottom* (eds. G. E. Bebout et al.), Geophysical Monograph Series 96, American Geophysical Union, 1–17. Together with McKenzie (1969) and Syracuse et al. (2010) (credited above), thermal budgets of slabs traversing the 660 km upper mantle inform `UpperMantleSlabFraction = 0.35`, exact 24 Myr residence-time enthalpy conservation, and the localized down-dip cooling kernel in `@simulation/src/sphere/fn/SphereTectonics.cpp`. [DOI](https://doi.org/10.1029/GM096p0001)

Coltice, N., Phillips, B. R., Bertrand, H., Ricard, Y., and Rey, P. (2007). Global warming of the mantle at the origin of flood basalts over supercontinents. *Geology* 35(5), 391–394. Sub-continental thermal blanketing warming of ~100 K over ~100–300 Myr beneath large continents informs the balance between continental blanketing and upper-mantle slab cooling in `@simulation/src/sphere/fn/SphereTectonics.cpp` and `@simulation/test/MantleConvection.cpp`. [DOI](https://doi.org/10.1130/G23240A.1)

### Oceanic asthenosphere viscosity, plate rigidity, and slab-pull dynamics

Becker, T. W. (2006). On the effect of temperature and strain-rate dependent viscosity on global mantle flow, net rotation, and plate-driving forces. *Geophysical Journal International* 167(2), 943–957. Together with Conrad & Lithgow-Bertelloni (2006) (credited above), constrains low-viscosity oceanic asthenosphere (`AsthenosphereViscosity = 2.5e19 Pa·s`, `BasalDrag = 1.25e14 Pa·s/m`) and bounded ~2–3× cratonic keel drag contrast in `@simulation/src/sphere/constant/Crust.hpp` and `@simulation/src/sphere/fn/SphereRheology.cpp`. [DOI](https://doi.org/10.1111/j.1365-246X.2006.03172.x)

Zhong, S., and Gurnis, M. (1996). Interaction of weak faults and non-Newtonian rheology produces plate tectonics in a 3D model of mantle flow. *Nature* 383, 245–247. Strong intact oceanic plate interiors (Byerlee friction under Brace & Kohlstedt 1980 hydrostatic pore pressure and exact three-regime Anderson stress ratios, maintaining rigid screening length $\lambda \ge 5{,}000\text{ km}$) juxtaposed with narrow weak plate-boundary fault zones (`damage` / `inheritedFault` floored at physical `MinFaultFriction = 0.04` and derived megathrust compliance `MegathrustViscosityPaS / MaximumLithosphereViscosity` with intact subducting stress-guide continuity) inform `@simulation/src/sphere/fn/LidStrength.cpp` and `@simulation/src/sphere/fn/SphereRheology.cpp`. [DOI](https://doi.org/10.1038/383245a0)

Goes, S., Capitanio, F. A., and Morra, G. (2008). Evidence of lower-mantle slab penetration phases in plate motions. *Nature* 451, 981–984; and Turcotte, D. L., and Schubert, G. (2014). *Geodynamics* (3rd ed.), Cambridge University Press, ISBN 978-0-521-18623-0. Together with Schellart (2004) and Foley & Bercovici (2014) (credited above), inform the net horizontal slab-pull ceiling (`MaxNetSlabPullNPerM = 5.3e12 N/m`), Stokes boundary-layer terminal slab sinking velocity scaling $v_{\text{term}} = v_{\text{ref}} / \eta_{\text{ratio}}^{2/3}$ ($v_{\text{ref}} = 0.15\text{ m/yr}$), Maxwell viscoelastic relaxation horizon $\tau_M (1 - e^{-\Delta t / \tau_M})$ with $\tau_M = \eta / G$ (§7.9; `LithosphereShearModulusPa = 28 GPa`), and elastic-plastic slab bending moment equivalence (§3.18) in `@simulation/src/sphere/constant/Crust.hpp`, `@simulation/src/sphere/fn/SphereRheology.cpp`, and `@simulation/src/sphere/fn/SphereSlabPath.cpp`. [DOI](https://doi.org/10.1038/nature06691)

### Magma-assisted continental rifting and impact lithospheric fracturing

Buck, W. R. (2004). Consequences of asthenospheric variability on continental rifting. In *Rheology and Deformation of the Lithosphere at Continental Margins* (eds. G. D. Karner, B. Taylor, N. W. Driscoll, and D. L. Kohlstedt), Columbia University Press, 1–30; Bialas, R. W., Buck, W. R., and Qin, R. (2010). How much magma is required to rift a continent? *Earth and Planetary Science Letters* 292(1–2), 68–78; and Ebinger, C. J., and Casey, M. (2001). Continental breakup in magmatic provinces: An Ethiopian example. *Geology* 29(6), 527–530. Hydrostatic basaltic magma-filled dike columns (`BasaltLiquidDensityKgM3 = 2691 kg/m³`) driven by sub-continental thermal excess above `MantlePlumeExcessK` over `SilicateSolidusDepthSlope` reduce continental extensional yield toward the hydrostatic density-contrast ratio `(FelsicDensity - BasaltLiquidDensityKgM3) / FelsicDensity` (~0.0508) in `@simulation/src/sphere/fn/LidStrength.cpp` and `@simulation/src/sphere/fn/SphereRheology.cpp`. [DOI](https://doi.org/10.7312/karn12738-002) · [DOI](https://doi.org/10.1016/j.epsl.2010.01.021) · [DOI](https://doi.org/10.1130/0091-7613(2001)029<0527:CBIMPA>2.0.CO;2)

O'Neill, C., Marchi, S., Zhang, S., and Bottke, W. (2017). Impact-driven subduction on the Hadean Earth. *Nature Geoscience* 10, 793–797. Together with Melosh (1989) (credited above), informs whole-lithosphere shock-fracture penetration depth scaling (~0.40 crater radius vs lithospheric thickness) and the basin-forming energy threshold (`>= 10²² J`) in `@simulation/src/sphere/fn/Impacts.cpp`. [DOI](https://doi.org/10.1038/ngeo3029)

### Baroclinic horizontal heat transport, ice-sheet plasticity, marine NaCl cycling, and magmatic province laws

Stone, P. H. (1972). A simplified radiative-dynamical model for the static stability of rotating atmospheres. *Journal of the Atmospheric Sciences* 29(3), 405–418. [DOI](https://doi.org/10.1175/1520-0469(1972)029<0405:ASRDMF>2.0.CO;2); Held, I. M. (1999). The macroturbulence of the troposphere. *Tellus A* 51(1), 59–70. [DOI](https://doi.org/10.3402/tellusa.v51i1.12284); Pierrehumbert, R. T. (2010). *Principles of Planetary Climate*. Cambridge University Press, ISBN 978-0-521-86556-2 (§9.4); Lorenz, E. N. (1967). *The Nature and Theory of the General Circulation of the Atmosphere*. World Meteorological Organization; and Koll, D. D. B., and Abbot, D. S. (2016). Temperature structure and atmospheric circulation of dry tidally locked rocky exoplanets. *The Astrophysical Journal* 825(2), 99. [DOI](https://doi.org/10.3847/0004-637X/825/2/99). Heat-engine wind scaling ($U = (\eta F R_{\text{gas}} T / (C_D p_s))^{1/3}$, Eqs. 7–11 & Table 1) combined with baroclinic eddy diffusivity ($K_{\text{eddy}} = c_e U \min(R_p, L_D)$) supplies horizontal atmospheric conductance $g_{\text{atm}} \propto c_p p_s^{2/3} / (g R_p^2)$ in `@simulation/src/sphere/fn/PlanetHeat.cpp`.

Paterson, W. S. B. (1994). *The Physics of Glaciers* (3rd ed.). Pergamon, ISBN 978-0-08-037944-9; Cuffey, K. M., and Paterson, W. S. B. (2010). *The Physics of Glaciers* (4th ed.). Academic Press, ISBN 978-0-12-369461-4 (§8.10.2, Eq. 8.80); and Trenberth, K. E., Smith, L., Qian, T., Dai, A., and Fasullo, J. (2007). Estimates of the global water budget and its annual cycle using observational and model data. *Journal of Hydrometeorology* 8(4), 758–769. [DOI](https://doi.org/10.1175/JHM600.1). Perfectly plastic basal-yield glacier dome profile ($H_{\max} = \sqrt{2\tau_0 L / (\rho_{\text{ice}} g)}$ with $\tau_0 = 100\text{ kPa}$, $\rho_{\text{ice}} = 917\text{ kg/m}^3$, circular-cap mean thickness $\bar{H} = \frac{8}{15} H_{\max}$) and mass-balance relaxation timescale ($H_{\max}/\text{rate}$ from Clausius–Clapeyron snowfall accumulation and radiative melt flux) govern continental ice-sheet storage in `@simulation/src/sphere/fn/PlanetEvolution.cpp`.

Holland, H. D. (1978). *The Chemistry of the Atmosphere and Oceans*. Wiley-Interscience, ISBN 978-0-471-03509-1 (Ch. 4–5); Knauth, L. P. (2005). Temperature and salinity history of the Precambrian ocean: implications for the course of microbial evolution. *Palaeogeography, Palaeoclimatology, Palaeoecology* 219(1–2), 53–69. [DOI](https://doi.org/10.1016/j.palaeo.2004.10.014); and Hay, W. W., Migdisov, A., Balukhovsky, A. N., Wold, C. N., Flögel, S., and Söding, E. (2006). Evaporites and the salinity of the ocean during the Phanerozoic: Implications for climate, ocean circulation and life. *Palaeogeography, Palaeoclimatology, Palaeoecology* 240(1–2), 3–46. [DOI](https://doi.org/10.1016/j.palaeo.2006.03.044). Marine NaCl weathering–evaporite cycling (~150 Myr residence time, 35 g/kg evaporite-buffered equilibrium scaled by continental land fraction and Held & Soden 2006 hydrological runoff plus early-ocean hydrothermal leaching) governs dissolved ocean salt mass in `@simulation/src/sphere/fn/PlanetEvolution.cpp`.

Macdonald, K. C. (1982). Mid-ocean ridges: Fine scale tectonic, volcanic and hydrothermal processes within the plate boundary zone. *Annual Review of Earth and Planetary Sciences* 10, 155–190. [DOI](https://doi.org/10.1146/annurev.ea.10.050182.001103); and Perfit, M. R., and Chadwick, W. W., Jr. (1998). Magmatism at mid-ocean ridges: Constraints from volcanological and geochemical investigations. In *Faulting and Magmatism at Mid-Ocean Ridges* (eds. W. R. Buck et al.), AGU Geophysical Monograph Series 106, 59–115. [DOI](https://doi.org/10.1029/GM106p0059). Observed 1–2 km mid-ocean ridge axial neovolcanic dike-injection zone width informs `NeovolcanicBeltWidthM = 1500 m` in `@simulation/src/sphere/fn/SphereHeatPipes.cpp`.

Bottinga, Y., and Weill, D. F. (1970). Densities of liquid silicate systems calculated from partial molar volumes of oxide components. *American Journal of Science* 269(2), 169–182. [DOI](https://doi.org/10.2475/ajs.269.2.169); and Lange, R. A., and Carmichael, I. S. E. (1987). Densities of $\text{Na}_2\text{O}$–$\text{K}_2\text{O}$–$\text{CaO}$–$\text{MgO}$–$\text{FeO}$–$\text{Fe}_2\text{O}_3$–$\text{Al}_2\text{O}_3$–$\text{TiO}_2$–$\text{SiO}_2$ liquids: New measurements and derived partial molar properties. *Geochimica et Cosmochimica Acta* 51(11), 2931–2946. [DOI](https://doi.org/10.1016/0016-7037(87)90368-1). Additive partial molar specific-volume mixing between tholeiitic basalt liquid (`BasaltLiquidDensityKgM3`) and anhydrous dacitic/rhyolitic liquid (`SilicicLiquidDensityKgM3 = 2380 kg/m³`, Table 5), plus silicate melt thermal expansion (`MagmaThermalExpansion = 5.0e-5 K⁻¹`), inform differentiated arc melt density and chamber Rayleigh–Bénard convection in `@simulation/src/sphere/fn/SphereHeatPipes.cpp`.

Lourenço, D. L., Rozel, A. B., Ballmer, M. D., and Tackley, P. J. (2020). Plutonic-squishy lid: A new global tectonic regime generated by intrusive magmatism on Earth-like planets. *Geochemistry, Geophysics, Geosystems* 21(4), e2019GC008756. [DOI](https://doi.org/10.1029/2019GC008756). Together with Moore & Webb (2013), Davies (1988), and Sleep (1990), informs the parallel conductive–advective magma heat-pipe partition (`f_adv = q_req / (q_avail + q_req)`) between mobile-lid CMB-powered plumes and stagnant/squishy-lid mantle heat pipes in `@simulation/src/sphere/fn/SphereHeatPipes.cpp`.

Bryan, S. E., and Ernst, R. E. (2008). Revised definition of Large Igneous Provinces (LIPs). *Earth-Science Reviews* 86(1–4), 175–202. [DOI](https://doi.org/10.1016/j.earscirev.2007.08.008); and Mason, B. G., Pyle, D. M., and Oppenheimer, C. (2004). The size and frequency of the largest explosive eruptions on Earth. *Bulletin of Volcanology* 66, 735–748. [DOI](https://doi.org/10.1007/s00445-004-0355-9). LIP areal/volumetric/pulse thresholds ($\ge 10^5\text{ km}^2$, $\ge 10^5\text{ km}^3 = 10^{14}\text{ m}^3$ over a 1–5 Myr main pulse, $\ge 15\text{ Myr}$ distinct-province spacing; Bryan & Ernst 2008 §2 & Table 1) and VEI-8 silicic super-eruption threshold ($\ge 10^3\text{ km}^3 = 10^{12}\text{ m}^3$; Mason et al. 2004) classify volcanic events in `@simulation/src/sphere/fn/SphereHeatPipes.cpp`.

Katz, R. F., Spiegelman, M., and Langmuir, C. H. (2003). A new parameterization of hydrous mantle melting. *Geochemistry, Geophysics, Geosystems* 4(9), 1073. [DOI](https://doi.org/10.1029/2002GC000433). Together with White & McKenzie (1989) and Sleep (1990), supplies exact adiabatic solidus-crossing decompression at the local sub-lid mantle potential temperature ($T_p + \Delta T_{\text{mantle}}$) in `@simulation/src/sphere/fn/SphereMeltSupply.cpp` and `@simulation/src/sphere/fn/MantleMelting.cpp`.
