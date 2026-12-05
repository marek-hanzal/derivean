# Credits: ice sheets, glacial erosion and firn

Part of [Credits](../credits.md); the entry format is explained there.

## Flow and erosion

### Glen 1955: the flow law of ice
Glen, J. W. (1955). The creep of polycrystalline ice. *Proceedings of the Royal Society of London, Series A* 228(1175), 519–538. doi:10.1098/rspa.1955.0066
- **Model:** polycrystalline ice creep with stress exponent $n = 3$ and Shallow Ice Approximation (SIA) diffusivity $D_{\text{ice}} = \frac{2 A(T)}{n+2}(\rho_{\text{ice}} g)^n h^{n+2} |\nabla S|^{n-1}$.
- **Used in:** `@simulation/src/glaciology/constant/Ice.hpp`, `@simulation/src/glaciology/fn/ShallowIceFlow.cpp`, `@simulation/src/glaciology/fn/GlacialBasalHeat.cpp`.

### Paterson 1994; Cuffey and Paterson 2010: physics of glaciers, Arrhenius creep, and closed basal energy balance
Paterson, W. S. B. (1994). *The Physics of Glaciers* (3rd ed.). Pergamon, Oxford. ISBN 978-0-08-037944-9.

Cuffey, K. M., Paterson, W. S. B. (2010). *The Physics of Glaciers* (4th ed.). Academic Press, Burlington, MA. ISBN 978-0-12-369461-4.
- **Model:** glacier ice density ($\rho_{\text{ice}} = 917\text{ kg/m}^3$, Table 2.1), thermal conductivity ($k_{\text{ice}} = 2.1\text{ W/(m}\cdot\text{K)}$) and diffusivity ($1.09 \times 10^{-6}\text{ m}^2/\text{s}$, Table 10.1), two-regime Arrhenius Glen rate factor ($A(-10^\circ\text{C}) = 3.5 \times 10^{-25}\text{ Pa}^{-3}\text{ s}^{-1}$, $Q_c = 60 / 115\text{ kJ/mol}$, §3.4.6 Table 3.4), Clausius–Clapeyron pressure-melting point ($T_{\text{pmp}} = 273.15 - \beta_{\text{CC}} \rho_{\text{ice}} g h$, $\beta_{\text{CC}} = 7.42 \times 10^{-8}\text{ K/Pa}$ pure / $9.8 \times 10^{-8}\text{ K/Pa}$ air-saturated, §9.2.1), closed basal energy balance ($q_{\text{net}} = q_{\text{geo}} + q_{\text{fric}} - q_{\text{cond}}$ with strict zero-melt freezing gate when $q_{\text{net}} \le 0$), plastic basal yield stress ($\tau_0 = 100\text{ kPa}$, §8.10.2), and elevation-desert snowfall attenuation (§5.2).
- **Used in:** `@simulation/src/glaciology/constant/Ice.hpp`, `@simulation/src/glaciology/fn/GlacialBasalHeat.cpp`, `@simulation/src/glaciology/fn/IceMassBalance.cpp`, `@simulation/src/glaciology/fn/ShallowIceFlow.cpp`, `@simulation/src/hydrology/fn/GlacialErosion.cpp`.

### Hock 2003; Reeh 1991: positive-degree-day glacier surface mass balance
Hock, R. (2003). Temperature index melt modelling in mountain areas. *Journal of Hydrology* 282(1–4), 104–115. doi:10.1016/S0022-1694(03)00257-9

Reeh, N. (1991). Parameterization of melt rate and surface temperature on the Greenland ice sheet. *Polarforschung* 59(3), 113–128.
- **Model:** annual sinusoidal positive-degree-day (PDD) snow-vs-rain partition, sequential snow/ice melt factors ($f_{\text{snow}} = 4\text{ mm w.e./(day}\cdot\text{K)}$, $f_{\text{ice}} = 8\text{ mm w.e./(day}\cdot\text{K)}$, Hock 2003 Table 2), and radiation-enhanced summer melt from local orbital summer-solstice shortwave anomalies (Hock 2003 Eq. 5 with melting glacier surface absorptivity $1 - \alpha \approx 0.55$, Cuffey & Paterson 2010 Table 5.2).
- **Used in:** `@simulation/src/glaciology/constant/Ice.hpp`, `@simulation/src/glaciology/fn/IceMassBalance.cpp`.

### Huybers 2006: integrated summer insolation and obliquity pacing of glacial cycles
Huybers, P. (2006). Early Pleistocene glacial cycles and the integrated summer insolation forcing. *Science* 313(5786), 508–511. doi:10.1126/science.1125249
- **Model:** seasonal/regional obliquity redistribution and integrated summer ablation forcing drive glacial–interglacial ice-sheet swings without altering global annual-mean TOA insolation.
- **Used in:** `@simulation/src/glaciology/fn/IceMassBalance.cpp`, `@simulation/src/glaciology/fn/IceMassBalance.hpp`, `@simulation/src/glaciology/fn/StepGlaciology.cpp`.

### Rezvanbehbahani et al. 2019: ice-sheet basal thermal profile and sliding frictional heat
Rezvanbehbahani, S., van der Veen, C. J., Stearns, L. A. (2019). An improved analytical solution for the temperature profile of ice sheets. *Journal of Geophysical Research: Earth Surface* 124(2), 271–286. doi:10.1029/2018JF004774
- **Model:** closed basal heat budget (§5) combining geothermal flux, internal Glen creep dissipation, and basal sliding frictional heating ($q_{\text{slide}} = \tau_b u_{\text{slide}}$) on temperate beds so ice-sheet basal melt, meltwater runoff, and subglacial erosion consume a single consistent basal thermal/sliding state.
- **Used in:** `@simulation/src/glaciology/fn/GlacialBasalHeat.cpp`, `@simulation/src/glaciology/fn/StepGlaciology.cpp`, `@simulation/src/hydrology/fn/GlacialErosion.cpp`.

### Peltier 1974; Lambeck 1993; Haskell 1935: viscoelastic Glacial Isostatic Adjustment (GIA)
Peltier, W. R. (1974). The impulse response of a Maxwell Earth. *Reviews of Geophysics* 12(4), 649–669. doi:10.1029/RG012i004p00649

Lambeck, K. (1993). Glacial rebound of the British Isles—II. A high-resolution, high-precision model. *Geophysical Journal International* 115(3), 960–990. doi:10.1111/j.1365-246X.1993.tb01504.x

Haskell, N. A. (1935). The motion of a viscous fluid under a surface load. *Physics* 6(8), 265–269. doi:10.1063/1.1745329
- **Model:** upper-mantle viscoelastic relaxation timescale $\tau_{\text{GIA}} = 2 \eta_{\text{um}}(T_p) k / (\rho_a g)$ ($\eta_{\text{GIA},0} = 10^{21}\text{ Pa}\cdot\text{s}$ Haskell upper-mantle viscosity, $\tau_{\text{GIA}} \approx 4.9\text{ kyr}$ at continental ice-sheet wavelengths $\lambda \approx 2.5 \times 10^6\text{ m}$; cf. Turcotte & Schubert 2014 §6.10 Eq. 6.191), exact analytical piecewise-linear time-dependent load relaxation ($\dot{w} = (h(t) - w)/\tau_{\text{GIA}}$) integrated over accepted ice substeps, and flexural lithospheric ice-overburden depression with peripheral forebulge and post-glacial rebound.
- **Used in:** `@simulation/src/glaciology/fn/GiaRelaxation.cpp`, `@simulation/src/glaciology/fn/StepGlaciology.cpp`, `@simulation/src/isostasy/fn/SurfaceElevation.cpp`.

### Herman et al. 2015: erosion by sliding ice
Herman, F., Beyssac, O., Brughelli, M., et al. (2015). Erosion by an Alpine glacier. *Science* 350(6257), 193–195. doi:10.1126/science.aab2386
- **Model:** bed lowering as 2.7 × 10⁻⁷ · u² m/yr with u the sliding speed.
- **Used in:** `@simulation/src/landscape/fn/Glacial.cpp:18`; `docs/handoff/relief.md:136`.

### Boulton and Hindmarsh 1987: viscous deforming till
Boulton, G. S., Hindmarsh, R. C. A. (1987). Sediment deformation beneath glaciers: rheology and geological consequences. *Journal of Geophysical Research* 92(B9), 9059–9082. doi:10.1029/JB092iB09p09059
- **Model:** deforming depth as N^−1.8, 0.5 m at 50 kPa (Breiðamerkurjökull). The valley glaciers of the finer levels carry their loose bed as a layer of that depth moving at half the sliding speed, 0.5 · u · h m²/yr per metre of width.
- **Used in:** `@simulation/src/landscape/fn/Glacial.cpp:23`, `:177`; `docs/handoff/relief.md:138`; `docs/handoff/icesheet.md:285`; rig `.out/icesheet/drumlin/` (not delivered).
- **Approximations:** the depth is held at 0.5 m whatever the effective pressure; at 4–64 m cells and 20–100 kyr steps the capacity exceeds any cover, so a sliding glacier sweeps its bed of loose cover in a cold step.

## The bed under the ice (design and rigs, not in the tree)

### Tulaczyk, Kamb and Engelhardt 2000; Iverson, Hooyer and Baker 1998: Coulomb-plastic till
Tulaczyk, S., Kamb, W. B., Engelhardt, H. F. (2000). Basal mechanics of Ice Stream B, West Antarctica: 1. Till mechanics. *Journal of Geophysical Research* 105(B1), 463–481. doi:10.1029/1999JB900329

Iverson, N. R., Hooyer, T. S., Baker, R. W. (1998). Ring-shear studies of till deformation: Coulomb-plastic behavior and distributed strain in glacier beds. *Journal of Glaciology* 44(148), 634–642. doi:10.3189/S0022143000002136
- **Model:** a till bed yields at μ · N, the effective pressure; weighed as the alternative to the viscous bed.
- **Used in:** `docs/handoff/icesheet.md:90` (analysis only).

### Hindmarsh 1998; Fowler 2000; Fowler 2009; Fowler and Chapwanya 2014; Stokes et al. 2013: drumlin instability
Hindmarsh, R. C. A. (1998). Drumlinization and drumlin-forming instabilities: viscous till mechanisms. *Journal of Glaciology* 44(147), 293–314. doi:10.3189/S002214300000263X

Fowler, A. C. (2000). An instability mechanism for drumlin formation. In: *Deformation of Glacial Materials*, Geological Society, London, Special Publications 176, 307–319. doi:10.1144/GSL.SP.2000.176.01.23

Fowler, A. C. (2009). Instability modelling of drumlin formation incorporating lee-side cavity growth. *Proceedings of the Royal Society A* 465(2109), 2681–2702. doi:10.1098/rspa.2008.0490

Fowler, A. C., Chapwanya, M. (2014). An instability theory for the formation of ribbed moraine, drumlins and mega-scale glacial lineations. *Proceedings of the Royal Society A* 470(2171), 20140185. doi:10.1098/rspa.2014.0185

Stokes, C. R., Fowler, A. C., Clark, C. D., Hindmarsh, R. C. A., Spagnolo, M. (2013). The instability theory of drumlin formation and its explanation of their varied composition and internal structure. *Quaternary Science Reviews* 62, 77–96. doi:10.1016/j.quascirev.2012.11.011
- **Model:** drumlins as an instability of the ice–till–water system, growing at a preferred spacing of a few hundred metres and stretching with ice speed; the linear stage of Fowler and Chapwanya was verified in a rig, the nonlinear stage needs Fowler 2009's cavities and was parked (lead, 26 Nov).
- **Used in:** `docs/handoff/icesheet.md:286`, `:289`, `:298`, `:300`; `docs/handoff/README.md:60`; rig `.out/icesheet/drum/`.
- **Note:** `icesheet.md:286` cites a UPSpace repository handle for Fowler and Chapwanya; the DOI above is the journal's.

## Glacial cycles

### Walker et al. 2009: the base of the Holocene
Walker, M., Johnsen, S., Rasmussen, S. O., Popp, T., Steffensen, J.-P., Gibbard, P., Hoek, W., Lowe, J., Andrews, J., Björck, S., Cwynar, L. C., Hughen, K., Kershaw, P., Kromer, B., Litt, T., Lowe, D. J., Nakagawa, T., Newnham, R., Schwander, J. (2009). Formal definition and dating of the GSSP (Global Stratotype Section and Point) for the base of the Holocene using the Greenland NGRIP ice core, and selected auxiliary records. *Journal of Quaternary Science* 24(1), 3–17. doi:10.1002/jqs.1227
- **Model:** Earth's present interglacial began 11 700 yr b2k. A finer level ends its window with the warm steps the world's own interglacial spans since `lastTermination`, at least one; Earth's span is shorter than one step of the Local (100 kyr) or Site (20 kyr) level, so the tail is one step there, not the last fifth of the window.
- **Used in:** `@simulation/src/landscape/fn/Replay.cpp:34`; `docs/handoff/relief.md:140`.

## Firn (approved, not yet written)

### Herron and Langway 1980: firn densification
Herron, M. M., Langway, C. C. (1980). Firn densification: an empirical model. *Journal of Glaciology* 25(93), 373–385. doi:10.3189/S0022143000015239
- **Model:** densification of seasonal snow to firn (from about 550 kg/m³) and to glacier ice, from temperature and accumulation.
- **Used in:** planned, `docs/handoff/engine.md:154`.

## Sea ice and ice–albedo feedback

### Millero 1978: freezing point of seawater
Millero, F. J. (1978). Freezing point of seawater. Annex 6 in *Eighth Report of the Joint Panel on Oceanographic Tables and Standards*, UNESCO Technical Papers in Marine Science 28, 29–35.
- **Model:** salinity-dependent seawater freezing-point depression $T_f(S) \approx 273.15 - 0.054\,S$ K for ocean salinity $S$ in g/kg.
- **Used in:** `@simulation/src/sphere/fn/SphereOcean.cpp`; `@simulation/src/water/fn/FreshwaterIce.cpp`; `@simulation/src/terrain/fn/TerrainMaterial.cpp`; `@simulation/src/terrain/type/TerrainColumn.hpp`; `@render/shader/water/Water.frag.slang`.

### Maykut 1982: Arctic pack-ice heat exchange and equilibrium thickness
Maykut, G. A. (1982). Large-scale heat exchange and ice production in the central Arctic. *Journal of Geophysical Research: Oceans* 87(C10), 7971–7984. doi:10.1029/JC087iC10p07971
- **Model:** thermodynamic equilibrium thickness scaling of consolidated Arctic pack ice ($2\text{--}6\text{ m}$ slab growing as $\sqrt{\Delta T}$ below $T_f(S)$ alongside Stefan 1891) and hydrostatic Archimedes buoyancy ($\rho_{\text{ice}} = 917\text{ kg/m}^3$, Cuffey & Paterson 2010; $\rho_{\text{sw}} = 1025\text{ kg/m}^3$, UNESCO 1981); also informs the 10 K seasonal-to-perennial sea-ice transition and compact pack-ice lead fraction in `planet.md`.
- **Used in:** `@simulation/src/terrain/fn/TerrainMaterial.cpp` (`applyFloatingSeaIce`); `@engine/src/terrain/fn/Column.cpp`; `@engine/src/game/fn/Spawn.cpp`; `@engine/src/game/fn/Game.cpp`.

### Budyko 1969; Sellers 1969: ice–albedo climate feedback
Budyko, M. I. (1969). The effect of solar radiation variations on the climate of the Earth. *Tellus* 21(5), 611–619. doi:10.3402/tellusa.v21i5.10109

Sellers, W. D. (1969). A global climatic model based on the energy balance of the earth-atmosphere system. *Journal of Applied Meteorology* 8(3), 392–400. doi:10.1175/1520-0450(1969)008<0392:AGCMBO>2.0.CO;2
- **Model:** positive planetary radiative cooling feedback as high-albedo sea ice expands over polar oceans and suppresses air-sea heat exchange and evaporation.
- **Used in:** `@simulation/src/sphere/fn/SphereOcean.cpp`; `@simulation/src/sphere/fn/SpectralAir.cpp`.

### Perovich et al. 2002: sea-ice broadband shortwave albedo
Perovich, D. K., Grenfell, T. C., Light, B., Hobbs, P. V. (2002). Seasonal evolution of the albedo of multiyear Arctic sea ice. *Journal of Geophysical Research: Oceans* 107(C10), 8044. doi:10.1029/2000JC000438
- **Model:** characteristic broadband shortwave albedo ($\alpha_{\mathrm{ice}} \approx 0.62$) of bare/snow-dusted Arctic sea ice compared to open seawater ($\approx 0.07$).
- **Used in:** `@simulation/src/sphere/fn/SpectralAir.cpp`.

### Squire et al. 1995: ocean wave attenuation in sea ice
Squire, V. A., Dugan, J. P., Wadhams, P., Rottier, P. J., Liu, A. K. (1995). Of ocean waves and sea ice. *Annual Review of Fluid Mechanics* 27, 115–168. doi:10.1146/annurev.fl.27.010195.000555
- **Model:** strong attenuation of wind-sea and ocean swell amplitude under pack ice while astronomical tides continue to propagate beneath floating ice.
- **Used in:** `@engine/src/game/fn/GameWater.cpp`.

## Seasonal freshwater lake and river ice

### Stefan 1891: freezing-degree-day ice thickness growth
Stefan, J. (1891). Über die Theorie der Eisbildung, insbesondere über die Eisbildung im Polarmeere. *Annalen der Physik* 278(2), 269–286. doi:10.1002/andp.18912780206
- **Model:** conductive ice sheet thickness grows proportionally to the square root of accumulated freezing degree-days ($h_i = \alpha \sqrt{\mathrm{FDD}}$) and undercooling $\sqrt{\Delta T}$ for marine pack ice.
- **Used in:** `@simulation/src/water/fn/FreshwaterIce.cpp`; `@simulation/src/terrain/fn/TerrainMaterial.cpp` (`applyFloatingSeaIce`).

### Ashton 1986: river and lake ice engineering
Ashton, G. D. (Ed.) (1986). *River and Lake Ice Engineering*. Water Resources Publications, Littleton, CO. ISBN 0-918334-59-4.
- **Model:** empirical freshwater lake Stefan coefficient ($\alpha \approx 0.027\text{ m}\cdot(^\circ\text{C}\cdot\text{day})^{-1/2}$), depth thermal inertia against brief frosts, and turbulent river-flow delay of surface freeze-up.
- **Used in:** `@simulation/src/water/fn/FreshwaterIce.cpp`; `@simulation/src/water/fn/WaterFlow.cpp`; `@render/shader/water/Water.frag.slang`.

### Gold 1971: safe bearing capacity of freshwater black ice
Gold, L. W. (1971). Use of ice covers for transportation. *Canadian Geotechnical Journal* 8(2), 170–181. doi:10.1139/t71-018
- **Model:** safe foot-bearing black-ice thickness threshold ($h_i \ge 0.10\text{ m}$) separating thin unsafe skim ice from walkable frozen lakes, rivers, and consolidated marine pack-ice onset.
- **Used in:** `@simulation/src/water/fn/FreshwaterIce.cpp`; `@simulation/src/terrain/fn/TerrainMaterial.cpp` (`applyFloatingSeaIce`); `@engine/src/game/fn/Player.cpp`; `@engine/src/physics/service/JoltPlayer.cpp`.

### Bueler et al. 2005: exact similarity solutions and verification of the Shallow Ice Approximation
Bueler, E., Lingle, C. S., Kallen-Brown, J. A., Covey, D. N., and Bowman, L. N. (2005). Exact solutions and verification of numerical models for isothermal ice sheets. *Journal of Glaciology* 51(173), 291–306. doi:10.3189/172756505781829449
- **Model:** isothermal Glen ($n = 3$) Halfar/Bueler similarity ice-dome evolution verifying nonlinear diffusivity $D \propto H^5 |\nabla S|^2$, mass conservation, and temporal convergence of the unconditionally stable Backward-Euler + midpoint Picard SIA solver.
- **Used in:** `@simulation/src/glaciology/fn/ShallowIceFlow.cpp`, `@simulation/src/glaciology/fn/ShallowIceImplicit.cpp`.
- **Checked by:** `@simulation/test/Glaciology.cpp` (Probe 8), `@simulation/test/MultiResPreGatesContracts.cpp` (Bueler dome, `dt` vs `2 × dt/2`, and large-`dt` unconditional stability).

## Alpine glaciers, U-shaped troughs, snow shedding and periglacial patterned ground

### Hallet 1979; Harbor 1992; MacGregor et al. 2000: sliding abrasion, U-shaped glacial troughs, and hanging valleys

Hallet, B. (1979). A theoretical model of glacial abrasion. *Journal of Glaciology* 23(89), 39–50. [DOI](https://doi.org/10.3189/S0022143000029725)

Harbor, J. M. (1992). Numerical modeling of the development of U-shaped valleys by glacial erosion. *Geological Society of America Bulletin* 104(10), 1364–1375. [DOI](https://doi.org/10.1130/0016-7606(1992)104<1364:NMOTDO>2.3.CO;2)

MacGregor, K. R., Anderson, R. S., Anderson, S. P., Waddington, E. D. (2000). Numerical simulations of glacial-valley longitudinal profile evolution. *Geology* 28(11), 1031–1034. [DOI](https://doi.org/10.1130/0091-7613(2000)28<1031:NSOGLP>2.0.CO;2)

- **Model:** basal sliding-velocity-squared abrasion ($E_g \propto u_s^2$) scaled by ice flux and thickness widens and flattens trunk valleys into U-shaped glacial troughs, carves concave cirques, deposits lateral/terminal moraines, and leaves less-incised tributaries perched as hanging valleys above trunk trough floors.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeGlacial.hpp`, `@simulation/src/geomorphology/fn/CascadeGlacial.cpp`.
- **Checked by:** `testGlacialTroughHangingValleyAndSnowShedding` in `@simulation/test/CascadeReliefContracts.cpp`.

### Gruber 2007: mass-conserving snow shedding off steep headwalls

Gruber, S. (2007). A mass-conserving fast algorithm to parameterize gravitational transport and deposition using digital elevation models. *Water Resources Research* 43(6), W06412. [DOI](https://doi.org/10.1029/2006WR004868)

- **Model:** mass-conserving gravitational snow avalanching strips snow off steep $> 40^\circ$ alpine headwalls and routes it onto valley glaciers and cirque floors below.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeGlacial.cpp`.
- **Checked by:** `testGlacialTroughHangingValleyAndSnowShedding` in `@simulation/test/CascadeReliefContracts.cpp`.

### Kessler and Werner 2003: self-organization of periglacial sorted patterned ground

Kessler, M. A., Werner, B. T. (2003). Self-organization of sorted patterned ground. *Science* 299(5605), 380–383. [DOI](https://doi.org/10.1126/science.1077309)

- **Model:** active-layer freeze–thaw lateral frost-heave sorting in permafrost separates coarse rock clasts from fine frost-susceptible regolith, producing isotropic stone circles/polygons on flat ground ($< 5^\circ$) and downslope-aligned stone stripes on inclined permafrost slopes ($5\text{--}25^\circ$) while conserving sediment and lithology mass.
- **Used in:** `@simulation/src/geomorphology/fn/CascadeGlacial.hpp`, `@simulation/src/geomorphology/fn/CascadeGlacial.cpp`.
- **Checked by:** `testPeriglacialPatternedGround` in `@simulation/test/CascadeReliefContracts.cpp`.
