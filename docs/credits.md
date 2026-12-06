# Scientific, Mathematical, and Engineering Credits

Every physical equation, reference constant, numerical scheme, and library used in DeRivean is credited here alongside its primary source.

## Planetary Geometry & Numerical Methods

- **Du, Q., Gunzburger, M. D., & Ju, L. (2003).** *Constrained Centroidal Voronoi Tessellations for Surfaces.* SIAM Journal on Scientific Computing, 24(5), 1488–1506. https://doi.org/10.1137/S1064827501391576
  - **Informs:** Spherical Centroidal Voronoi Tessellation (SCVT) generator construction via geodesic icosahedral subdivision and Lloyd centroidal relaxation on $S^2$ in `@simulation/src/sphere/fn/BuildVoronoiSphereGrid.cpp`.
- **Ringler, T. D., Thuburn, J., Klemp, J. B., & Skamarock, W. C. (2010).** *A unified approach to energy conservation and potential vorticity dynamics for arbitrarily-structured C-grids.* Journal of Computational Physics, 229(9), 3065–3090. https://doi.org/10.1016/j.jcp.2009.12.007
  - **Informs:** Orthogonal Voronoi-Delaunay dual finite-volume edge geometry (MPAS-style spherical unstructured C-grid foundation) in `@simulation/src/sphere/fn/BuildVoronoiSphereGrid.cpp`, `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, `@render/shader/simulation/PlanetContinuumEdgeFlux.comp.slang`, and `@render/shader/simulation/PlanetContinuumCellUpdate.comp.slang`.
- **Girard, A. (1629) / Van Oosterom, A., & Strackee, J. (1983).** *The Solid Angle of a Plane Triangle.* IEEE Transactions on Biomedical Engineering, BME-30(2), 125–126. https://doi.org/10.1109/TBME.1983.325207
  - **Informs:** Exact spherical Voronoi polygon area computation (`sum(cellArea) == 4 * pi * planetRadius^2`) by summing spherical triangle solid angles in `@simulation/src/sphere/fn/BuildVoronoiSphereGrid.cpp`.
- **LeVeque, R. J. (2002).** *Finite Volume Methods for Hyperbolic Problems.* Cambridge University Press. https://doi.org/10.1017/CBO9780511791253
  - **Informs:** Conservative finite-volume Local Lax-Friedrichs (Rusanov) numerical flux for continuum wave propagation, upwind conservative enthalpy advection, and CFL stability condition in `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, `@render/shader/simulation/PlanetContinuumEdgeFlux.comp.slang`, and `@render/shader/simulation/SurfaceContinuumStep.comp.slang`.
- **Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., & Perthame, B. (2004).** *A Fast and Stable Well-Balanced Scheme with Hydrostatic Reconstruction for Shallow Water Flows.* SIAM Journal on Scientific Computing, 25(6), 2050–2065. https://doi.org/10.1137/S1064827503431090
  - **Informs:** Well-balanced hydrostatic reconstruction over arbitrary bedrock topography $b(x,y)$ in `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, `@render/shader/simulation/PlanetContinuumEdgeFlux.comp.slang`, and `@render/shader/simulation/SurfaceContinuumStep.comp.slang`.
- **Savage, S. B., & Hutter, K. (1989).** *The motion of a finite mass of granular material down a rough incline.* Journal of Fluid Mechanics, 199, 177–215. https://doi.org/10.1017/S0022112089000340
  - **Informs:** Coulomb basal friction ($\mu = \tan\theta_{\text{repose}}$) for granular avalanches and loose sediment flows (sand, snow, gravel, scree, volcanic ash) in `@simulation/src/material/fn/MaterialCatalog.cpp`, `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, `@render/shader/simulation/PlanetContinuumCellUpdate.comp.slang`, and `@render/shader/simulation/SurfaceContinuumStep.comp.slang`.
- **Airy, G. B. (1845).** *Tides and Waves.* Encyclopaedia Metropolitana, Vol. 5, pp. 241–396.
  - **Informs:** Deep-fluid gravity wave dispersion $\omega(k) = \sqrt{g k}$ and orbital velocity initialization across the 4-domain GPU surface continuum in `@engine/src/gpu/fn/BuildGpuInitialBuffers.cpp` and `@engine/src/gpu/constant/GpuSurfaceDomainConstants.hpp`.
- **Berger, M. J., & Oliger, J. (1984).** *Adaptive Mesh Refinement for Hyperbolic Partial Differential Equations.* Journal of Computational Physics, 53(3), 484–512. https://doi.org/10.1016/0021-9991(84)90073-1
  - **Informs:** Race-free two-way nested 8:1 power-of-two `512 × 512` GPU surface domains (perimeter-culled coarse-to-fine halo relaxation and conservative `8 × 8` fine-to-coarse restriction from `0.125 m` voxels out to `32.8 km` horizon) in `@render/shader/simulation/SurfaceContinuumCouple.comp.slang` and `@render/src/simulation/fn/SurfaceComputeDispatch.cpp`.
- **Berger, M. J., & Colella, P. (1989).** *Local Adaptive Mesh Refinement for Shock Hydrodynamics.* Journal of Computational Physics, 82(1), 64–84. https://doi.org/10.1016/0021-9991(89)90035-1
  - **Informs:** Conservative coarse-fine interface refluxing across exterior coarse border rings (`D_coarse \ D_fine`) so two-way coupling conserves composite non-overlapping physical volume and enthalpy in `@render/shader/simulation/SurfaceCouplingReflux.comp.slang` and `@render/src/simulation/fn/SurfaceComputeDispatch.cpp`.
- **Steele, G. L., Lea, D., & Flood, C. H. (2014).** *Fast Splittable Pseudorandom Number Generators.* OOPSLA '14, 453–472. https://doi.org/10.1145/2660193.2660195
  - **Informs:** Deterministic `SplitMix64` hash used solely to seed initial physical/thermal heterogeneity in `@simulation/src/math/fn/DeterministicHash.hpp`.
- **Kahn, A. B. (1962).** *Topological sorting of large networks.* Communications of the ACM, 5(11), 558–562. https://doi.org/10.1145/368996.369025
  - **Informs:** Deterministic min-heap topological sort and cycle detection for the Simulation Pass DAG validator in `@simulation/src/pipeline/fn/CompileSimulationGraph.cpp`.

## Magma Ocean Physics & Material Properties

- **Solomatov, V. S. (2000).** *Fluid Dynamics of a Terrestrial Magma Ocean.* In R. M. Canup & K. Righter (Eds.), *Origin of the Earth and Moon* (pp. 323–338). University of Arizona Press. https://doi.org/10.2307/j.ctv1v7zdmm.23
  - **Informs:** Post-Theia terrestrial magma ocean baseline properties (reference silicate melt temperature ~`2200 K`, density ~`2900 kg/m^3`, specific heat capacity ~`1200 J/(kg·K)`, thermal expansion ~`3e-5 /K`, solidus/liquidus reference bounds) in `@simulation/src/material/fn/MaterialCatalog.cpp` and `@simulation/src/planet/type/PlanetConfiguration.hpp`.
- **Elkins-Tanton, L. T. (2012).** *Magma Oceans in the Inner Solar System.* Annual Review of Earth and Planetary Sciences, 40, 113–139. https://doi.org/10.1146/annurev-earth-042711-105503
  - **Informs:** Terrestrial post-giant-impact global silicate magma ocean initial thermal regime (`~2000–2500 K`) in `@simulation/src/planet/fn/InitializePlanetState.cpp`.
- **Giordano, D., Russell, J. K., & Dingwell, D. B. (2008).** *Viscosity of magmatic liquids: A model.* Earth and Planetary Science Letters, 271(1–4), 123–134. https://doi.org/10.1016/j.epsl.2008.03.038
  - **Informs:** Vogel-Fulcher-Tammann (VFT) temperature-dependent silicate melt viscosity law $\log_{10} \eta(T) = A + B / (T - C)$ across ultramafic, basaltic, intermediate, and felsic lithologies in `@simulation/src/material/fn/MaterialCatalog.cpp` and `@render/shader/simulation/PhaseEquilibriumCommon.slang`.
- **Lebrun, T., Massol, H., Chassefière, E., Davaille, A., Marcq, E., Sarda, P., Leblanc, F., & Brandeis, G. (2013).** *Thermal evolution of an early magma ocean in interaction with the atmosphere.* Journal of Geophysical Research: Planets, 118(6), 1155–1176. https://doi.org/10.1002/jgre.20068
  - **Informs:** Magma ocean crystallization across the solidus–liquidus interval, conserved enthalpy-melt fraction coupling with latent heat of fusion ($L_f \approx 400\ \text{kJ/kg}$ for peridotite), and rheological transition to solidified crust in `@simulation/src/material/fn/PhaseEquilibrium.cpp`, `@simulation/src/material/fn/RadiativeTransfer.cpp`, and `@render/shader/simulation/PhaseEquilibriumCommon.slang`.
- **Voller, V. R., & Prakash, C. (1987).** *A fixed grid numerical modelling methodology for convection-diffusion mushy region phase-change problems.* International Journal of Heat and Mass Transfer, 30(8), 1709–1719. https://doi.org/10.1016/0017-9310(87)90317-6
  - **Informs:** Fixed-grid total-enthalpy phase-change formulation ($h\theta = h(T + \phi_m L_f / c_p)$) and mushy-zone momentum immobilization conserving mass and total enthalpy without front tracking in `@simulation/src/material/fn/PhaseEquilibrium.cpp`, `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, and `@render/shader/simulation/PhaseEquilibriumCommon.slang`.
- **Voller, V. R., Cross, M., & Markatos, N. C. (1987).** *An enthalpy method for convection/diffusion phase change.* International Journal for Numerical Methods in Engineering, 24(1), 271–284. https://doi.org/10.1002/nme.1620240119
  - **Informs:** Authoritative enthalpy-first state transfer across planet-to-surface landings, replay origins, and exposed shift fallbacks (preserving latent heat on isothermal freezing plateaus and across liquidus/solidus kinks) in `@simulation/src/planet/fn/InspectPlanetState.cpp`, `@engine/src/gpu/fn/BuildGpuSurfaceDomains.cpp`, `@render/src/simulation/fn/SurfaceRegionPersistence.cpp`, and `@render/src/simulation/fn/SurfaceComputeDispatch.cpp`.
- **Roscoe, R. (1952).** *The viscosity of suspensions of rigid spheres.* British Journal of Applied Physics, 3(8), 267–269. https://doi.org/10.1088/0508-3443/3/8/306
  - **Informs:** Einstein–Roscoe crystal-suspension effective viscosity scaling $\eta_{\text{eff}} = \eta_{\text{melt}} (1 - \phi_s / \phi_{\text{crit}})^{-2.5}$ up to the rheological packing lockup threshold $\phi_{\text{crit}} = 0.60$ in `@simulation/src/material/fn/PhaseEquilibrium.cpp` and `@render/shader/simulation/PhaseEquilibriumCommon.slang`.
- **Costa, A., Caricchi, L., & Bagdassarov, N. (2009).** *A model for the rheology of particle-bearing suspensions and partially molten rocks.* Geochemistry, Geophysics, Geosystems, 10(3), Q03010. https://doi.org/10.1029/2008GC002138
  - **Informs:** Rheological lockup transition of partially crystallized silicate magma at critical solid fraction $\phi_{\text{crit}} \approx 0.60$ where viscous liquid flow transitions into solid rock crust in `@simulation/src/material/type/PhaseEquilibriumState.hpp`, `@simulation/src/material/fn/PhaseEquilibrium.cpp`, and `@render/shader/simulation/PhaseEquilibriumCommon.slang`.
- **Schön, J. H. (2015).** *Physical Properties of Rocks: Fundamentals and Principles of Petrophysics* (2nd ed.). Elsevier. https://doi.org/10.1016/C2014-0-03018-3
  - **Informs:** Bulk densities, porosities, hydraulic conductivities, thermal conductivities, specific heat capacities, compressive strengths, and internal friction angles across the 51-material planetary petrology and sediment catalog in `@simulation/src/material/fn/MaterialCatalog.cpp`.
- **Kestin, J., Sokolov, M., & Wakeham, W. A. (1978).** *Viscosity of liquid water in the range −8 °C to 150 °C.* Journal of Physical and Chemical Reference Data, 7(3), 941–948. https://doi.org/10.1063/1.555581
  - **Informs:** Temperature-dependent Newtonian dynamic viscosity and liquid reference parameters for `MaterialIdentifier::Water` in `@simulation/src/material/fn/MaterialCatalog.cpp`.
- **CODATA / IUGG Earth Reference Parameters (Moritz, H., 2000).** *Geodetic Reference System 1980.* Journal of Geodesy, 74, 128–133. https://doi.org/10.1007/s001900050278
  - **Informs:** Mean planetary radius (`6,371,000 m`) and standard surface gravity (`9.80665 m/s^2`) in `@simulation/src/planet/type/PlanetConfiguration.hpp`.

## Thermal Optics, Radiative Transfer & GPU-Driven Rendering

- **Stefan, J. (1879).** *Über die Beziehung zwischen der Wärmestrahlung und der Temperatur.* Sitzungsberichte der Mathematisch-Naturwissenschaftlichen Classe der Kaiserlichen Akademie der Wissenschaften, 79, 391–428.
  - **Informs:** $T^4$ thermal radiation emission scaling law for planetary and surface cooling into deep space in `@simulation/src/material/fn/RadiativeTransfer.cpp` and `@render/shader/simulation/RadiativeTransferCommon.slang`.
- **Boltzmann, L. (1884).** *Ableitung des Stefan'schen Gesetzes, betreffend die Abhängigkeit der Wärmestrahlung von der Temperatur aus der electromagnetischen Lichttheorie.* Annalen der Physik, 258(6), 291–294. https://doi.org/10.1002/andp.18842580616
  - **Informs:** Thermodynamic derivation of the net radiative heat flux law $q_{\text{rad}} = \varepsilon \sigma (T^4 - T_{\text{space}}^4)$ and exact closed-form cooling integrator in `@simulation/src/material/fn/RadiativeTransfer.cpp`, `@simulation/src/planet/fn/AdvancePlanetContinuum.cpp`, `@render/shader/simulation/RadiativeTransferCommon.slang`, `@render/shader/simulation/PlanetRadiativeJump.comp.slang`, and `@render/shader/simulation/SurfaceRadiativeJump.comp.slang`.
- **Tiesinga, E., Mohr, P. J., Newell, D. B., & Taylor, B. N. (2021).** *CODATA Recommended Values of the Fundamental Physical Constants: 2018.* Reviews of Modern Physics, 93(2), 025010. https://doi.org/10.1103/RevModPhys.93.025010
  - **Informs:** Exact SI 2019 Stefan-Boltzmann constant $\sigma = 5.670374419 \times 10^{-8}\ \text{W}\cdot\text{m}^{-2}\cdot\text{K}^{-4}$ in `@simulation/src/material/constant/ThermodynamicConstants.hpp` and `@render/shader/simulation/RadiativeTransferCommon.slang`.
- **Fixsen, D. J. (2009).** *The Temperature of the Cosmic Microwave Background.* The Astrophysical Journal, 707(2), 916–920. https://doi.org/10.1088/0004-637X/707/2/916
  - **Informs:** Deep-space radiative equilibrium sink temperature $T_{\text{space}} = 2.7255\ \text{K}$ in `@simulation/src/material/constant/ThermodynamicConstants.hpp`, `@simulation/src/planet/type/PlanetConfiguration.hpp`, and GPU radiative shaders.
- **Planck, M. (1901).** *Über das Gesetz der Energieverteilung im Normalspektrum.* Annalen der Physik, 309(3), 553–563. https://doi.org/10.1002/andp.19013090310
  - **Informs:** Spectral radiance of thermal blackbody emission $B_\lambda(\lambda, T)$ integrated across visible wavelengths (`380–780 nm`) in `@simulation/src/material/fn/BlackbodyRadiation.cpp` and `@render/shader/world/ContinuumSurface.frag.slang`.
- **Wyman, C., Sloan, P.-P., & Shirley, P. (2013).** *Simple Analytic Approximations to the CIE XYZ Color Matching Functions.* Journal of Computer Graphics Techniques (JCGT), 2(2), 1–11. https://jcgt.org/published/0002/02/01/
  - **Informs:** Piecewise Gaussian analytic approximation to the CIE 1931 2-degree standard observer color matching functions $\bar{x}(\lambda), \bar{y}(\lambda), \bar{z}(\lambda)$ used to convert Planck spectral radiance to linear sRGB in `@simulation/src/material/fn/BlackbodyRadiation.cpp`.
- **Reinhard, E., Stark, M., Shirley, P., & Ferwerda, J. (2002).** *Photographic Tone Reproduction for Digital Images.* ACM Transactions on Graphics (SIGGRAPH 2002), 21(3), 267–276. https://doi.org/10.1145/566654.566575
  - **Informs:** High-dynamic-range display luminance compression in `@render/shader/world/ContinuumSurface.frag.slang`.
- **Gribb, G., & Hartmann, K. (2001).** *Fast Extraction of Viewing Frustum Planes from the World-View-Projection Matrix.* Game Developers Conference / DirectX Technical Paper.
  - **Informs:** Reversed-Z clip-space frustum plane extraction for GPU Compute frustum culling (`SurfaceEmitVisibleQuads.comp.slang`) in `@render/src/world/service/WorldRenderer.cpp`.

## Planetary Astronomy, Tidal Spin Evolution & Insolation

- **Darwin, G. H. (1879).** *On the precession of a viscous spheroid, and on the remote history of the Earth.* Philosophical Transactions of the Royal Society of London, 170, 447–538. https://doi.org/10.1098/rstl.1879.0073
  - **Informs:** Continuous Earth–Moon tidal recession ODE ($da/dt \propto a^{-11/2}$) and spin–orbit angular momentum exchange driving smooth planetary spin-down in `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp`.
- **Goldreich, P., & Soter, S. (1966).** *Q in the Solar System.* Icarus, 5(1–6), 375–389. https://doi.org/10.1016/0019-1035(66)90051-0
  - **Informs:** Tidal dissipation $Q$ formulation of continuous lunar semi-major axis evolution $a(t) = (a_0^{13/2} + \frac{13}{2}\kappa t)^{2/13}$ and exact analytical spin phase integration in `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp`.
- **Farhat, M., Auclair-Desrotour, P., Boué, G., & Laskar, J. (2022).** *The resonant tidal evolution of the Earth-Moon distance.* Astronomy & Astrophysics, 665, L1. https://doi.org/10.1051/0004-6361/202243445
  - **Informs:** Post-Theia initial Earth–Moon distance ($a_0 \approx 4 R_\oplus$) and continuous 4.5 Gyr spin-down calibration from ~5.18 h early Hadean day to 24.0 h present day in `@simulation/src/astronomy/type/PlanetaryOrbitConfiguration.hpp` and `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp`.
- **Williams, J. G. (1994).** *Contributions to the Earth's obliquity rate, precession, and nutation.* The Astronomical Journal, 108(2), 711–724. https://doi.org/10.1086/117108
  - **Informs:** Earth principal moment of inertia ($I_\oplus \approx 8.034 \times 10^{37}\ \text{kg}\cdot\text{m}^2$) and present sidereal rotation rate ($\Omega_{\text{now}} = 7.2921159 \times 10^{-5}\ \text{rad/s}$) in `@simulation/src/astronomy/type/PlanetaryOrbitConfiguration.hpp`.
- **Gough, D. O. (1981).** *Solar interior structure and luminosity variations.* Solar Physics, 74, 21–34. https://doi.org/10.1007/BF00151270
  - **Informs:** Continuous Faint Young Sun main-sequence solar constant evolution $S(t) = S_{\text{now}} / [1 + \frac{2}{5}(1 - t / t_\odot)]$ (~972 W/m² at Year 0 to 1361 W/m² at 4.568 Gyr) in `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp`.
- **Kopp, G., & Lean, J. L. (2011).** *A new, lower value of total solar irradiance: Evidence and climate significance.* Geophysical Research Letters, 38(1), L01706. https://doi.org/10.1029/2010GL045777
  - **Informs:** Present-day 1 AU total solar irradiance constant ($S_{\text{now}} = 1361.0\ \text{W/m}^2$) in `@simulation/src/astronomy/type/PlanetaryOrbitConfiguration.hpp`.
- **Berger, A. (1978).** *Long-Term Variations of Daily Insolation and Quaternary Climatic Changes.* Journal of the Atmospheric Sciences, 35(12), 2362–2367. https://doi.org/10.1175/1520-0469(1978)035<2362:LTVODI>2.0.CO;2
  - **Informs:** Axial obliquity ($\varepsilon = 23.4393^\circ$) solar declination and exact Milankovitch daily-mean insolation with sunset hour angle $H_0 = \arccos(-\tan\phi\tan\delta)$ across normal day/night, polar day, and polar night in `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp` and `@render/shader/simulation/SolarInsolationCommon.slang`.
- **United States Naval Observatory (USNO) Astronomical Applications Department.** *Approximate Solar Coordinates & Computing Altitude and Azimuth from Right Ascension and Declination.* https://aa.usno.navy.mil/faq/sun_approx and https://aa.usno.navy.mil/faq/alt_az
  - **Informs:** Equatorial right ascension transformation $\alpha = \operatorname{atan2}(\cos\varepsilon \sin\lambda, \cos\lambda)$ (evaluated in smooth unwrapped form) and local solar hour angle for the tilted circular orbit in `@simulation/src/astronomy/fn/PlanetaryAstronomy.cpp`.

## Third-Party Libraries & Fonts

- **SDL3** (`libsdl3`, zlib License) — Native windowing, input, and `SDL_GPU` hardware graphics & compute abstraction. https://libsdl.org/
- **Shader Slang** (`slangc`, Apache-2.0 with LLVM Exception) — Build-time compilation of `.slang` compute and graphics shaders to Metal MSL and DXIL. https://shader-slang.org/
- **RmlUi** (MIT License) — Embedded HTML/CSS-style C++ diagnostic HUD. https://mikke89.github.io/RmlUiDoc/
- **GLM** (MIT License) — Graphics vector and matrix math. https://github.com/g-truc/glm
- **Inter** (Rasmus Andersson, SIL OFL 1.1) and **JetBrains Mono** (JetBrains, SIL OFL 1.1) — Embedded HUD typefaces.
