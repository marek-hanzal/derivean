# Credits: atmosphere, haze, clouds and snow

Part of [Credits](../credits.md); the entry format is explained there. The sky's light as drawn is under [rendering](rendering.md).

## The stepped atmosphere

### Arakawa 1966: the energy-conserving Jacobian
Arakawa, A. (1966). Computational design for long-term numerical integration of the equations of fluid motion: two-dimensional incompressible flow. Part I. *Journal of Computational Physics* 1(1), 119–143. doi:10.1016/0021-9991(66)90015-5
- **Model:** advection of vorticity by a Jacobian that keeps energy and enstrophy from piling up at the grid scale.
- **Used in:** `@simulation/src/atmosphere/fn/Circulation.cpp:62` (cited by name only).

### Robert 1966, Asselin 1972 and Williams 2009: the leapfrog filter
Robert, A. J. (1966). The integration of a low order spectral form of the primitive meteorological equations. *Journal of the Meteorological Society of Japan, Ser. II* 44(5), 237–245. doi:10.2151/jmsj1965.44.5_237

Asselin, R. (1972). Frequency filter for time integrations. *Monthly Weather Review* 100(6), 487–490. doi:10.1175/1520-0493(1972)100<0487:FFFTI>2.3.CO;2

Williams, P. D. (2009). A proposed modification to the Robert–Asselin time filter. *Monthly Weather Review* 137(8), 2538–2546. doi:10.1175/2009MWR2724.1
- **Model:** the Robert–Asselin–Williams filter damping the computational mode of the leapfrog step, strength 0.1.
- **Used in:** `@simulation/src/atmosphere/fn/Circulation.cpp:15` (cited by name only); on the sphere `@simulation/src/atmosphere/fn/SphereFlow.cpp:17`, `SphereFlow.hpp:37`; `docs/handoff/atmosphere-sphere.md:87`.
- **Checked by:** `@simulation/test/AtmosphereSphereStep.cpp:79` (a window ending in a shorter step, with the restart, against equal steps).
- **Limits:** the leapfrog and the filter take the three time levels as equally spaced; on the sphere the step is part of the flow's state and a change of it restarts with a forward step (`@simulation/src/atmosphere/fn/SphereFlow.hpp:25`).

### Alduchov and Eskridge 1996: the Magnus formula
Alduchov, O. A., Eskridge, R. E. (1996). Improved Magnus form approximation of saturation vapor pressure. *Journal of Applied Meteorology* 35(4), 601–609. doi:10.1175/1520-0450(1996)035<0601:IMFAOS>2.0.CO;2
- **Model:** saturation vapour density by the Magnus form, tabulated at compile time.
- **Used in:** `@simulation/src/climate/fn/Moisture.hpp:10`, `:35`. The code names only "the Magnus formula"; its coefficients (610.94 Pa, 17.625, 243.04 °C) are this paper's.

### WMO International Cloud Atlas: the ten genera
World Meteorological Organization. *International Cloud Atlas: Manual on the Observation of Clouds and Other Meteors* (WMO-No. 407). WMO, Geneva; online edition 2017 onwards. https://cloudatlas.wmo.int/ (unverified: edition year)
- **Model:** the ten cloud genera and their typical base and top heights.
- **Used in:** `@simulation/src/atmosphere/type/Cloud.hpp:12`, `@engine/src/game/fn/SphereClouds.cpp`; `docs/handoff/brief/clouds.md:21`.
- **Checked by:** `@simulation/test/Clouds.cpp:70`, one scene per genus.

## Light through clean air

### Bucholtz 1995: Rayleigh extinction of clean air
Bucholtz, A. (1995). Rayleigh-scattering calculations for the terrestrial atmosphere. *Applied Optics* 34(15), 2765. doi:10.1364/AO.34.002765
- **Model:** 1.16 × 10⁻⁵ /m at 550 nm at sea level.
- **Used in:** `@simulation/src/atmosphere/constant/Light.hpp:13`, `@render/src/sky/fn/SkyLight.cpp`.
- **Checked by:** `@simulation/test/Haze.cpp:148`, clean air sees 337 km.
- **Approximations:** the dispersion of the refractive index (about +0.05 on the exponent) is left out (`Light.hpp:15`).

### Rayleigh 1871: the inverse fourth power
Strutt, J. W. (Lord Rayleigh) (1871). On the light from the sky, its polarization and colour. *Philosophical Magazine*, 4th series, 41. Reprinted in *Scientific Papers* vol. 1, Cambridge University Press, 87–103, doi:10.1017/CBO9780511703966.009. (unverified: Philosophical Magazine pages)
- **Model:** scattering by clean air as λ⁻⁴.
- **Used in:** `@simulation/src/atmosphere/constant/Light.hpp:14`.

### Mie 1908: scattering by particles
Mie, G. (1908). Beiträge zur Optik trüber Medien, speziell kolloidaler Metallösungen. *Annalen der Physik* 330(3), 377–445. doi:10.1002/andp.19083300302
- **Model:** mass extinction, spectrum and single-scattering albedo of each aerosol kind, computed offline and stored as constants.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:11`, `:14`, `:16`.
- **Note:** the Mie code or tables the constants were computed with are not recorded ([gaps](../credits.md#gaps)).

## Haze: optics, growth and removal

### Petters and Kreidenweis 2007: κ hygroscopicity
Petters, M. D., Kreidenweis, S. M. (2007). A single parameter representation of hygroscopic growth and cloud condensation nucleus activity. *Atmospheric Chemistry and Physics* 7(8), 1961–1971. doi:10.5194/acp-7-1961-2007
- **Model:** a particle at relative humidity h holds 1 + κ·h/(1 − h) times its dry volume.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:12`; `docs/handoff/atmosphere.md:19`.

### Köhler 1936: droplet activation
Köhler, H. (1936). The nucleus in and the growth of hygroscopic droplets. *Transactions of the Faraday Society* 32, 1152–1161. doi:10.1039/TF9363201152
- **Model:** every haze kind is large enough to activate at a cloud's supersaturation (κ-Köhler), so it rains out with the low band's water.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:44` (cited by name only).

### Koehler et al. 2009: κ of mineral dust
Koehler, K. A., Kreidenweis, S. M., DeMott, P. J., et al. (2009). Hygroscopicity and cloud droplet activation of mineral dust aerosol. *Geophysical Research Letters* 36(8). doi:10.1029/2009GL037348
- **Model:** κ = 0.03 for dust.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:32`.

### Zieger et al. 2017: κ of sea salt
Zieger, P., Väisänen, O., Corbin, J. C., et al. (2017). Revising the hygroscopicity of inorganic sea salt particles. *Nature Communications* 8, 15883. doi:10.1038/ncomms15883
- **Model:** κ = 1.1 for sea salt.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:34`.

### Dubovik et al. 2002: absorption of Saharan dust
Dubovik, O., Holben, B., Eck, T. F., et al. (2002). Variability of absorption and optical properties of key aerosol types observed in worldwide locations. *Journal of the Atmospheric Sciences* 59(3), 590–608. doi:10.1175/1520-0469(2002)059<0590:VOAAOP>2.0.CO;2
- **Model:** refractive index of dust, 1.53 + 0.0010i to 0.0025i by colour.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:19`; `docs/handoff/atmosphere.md:19`.

### Stokes 1851: settling
Stokes, G. G. (1851). On the effect of the internal friction of fluids on the motion of pendulums. *Transactions of the Cambridge Philosophical Society* 9(2), 8–106.
- **Model:** fall speed of a swollen particle in air.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:47` (cited by name only).

### Wesely et al. 1985: dry deposition
Wesely, M. L., Cook, D. R., Hart, R. L., Speer, R. E. (1985). Measurements and parameterization of particulate sulfur dry deposition over grass. *Journal of Geophysical Research* 90(D1), 2131–2143. doi:10.1029/JD090iD01p02131
- **Model:** deposition velocity of 0.002 u* for accumulation-mode sulphate.
- **Used in:** `@simulation/src/atmosphere/fn/Haze.cpp:48`.

## Haze: sources

### Fécan, Marticorena and Bergametti 1999: moisture and the dust threshold
Fécan, F., Marticorena, B., Bergametti, G. (1999). Parametrization of the increase of the aeolian erosion threshold wind friction velocity due to soil moisture for arid and semi-arid areas. *Annales Geophysicae* 17(1), 149–157. doi:10.1007/s00585-999-0149-7
- **Model:** the threshold friction velocity rises with the gravimetric moisture of a sand without clay.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:19`, `:104`; `docs/handoff/atmosphere.md:19`.

### Gong 2003: sea spray
Gong, S. L. (2003). A parameterization of sea-salt aerosol source function for sub- and super-micron particles. *Global Biogeochemical Cycles* 17(4). doi:10.1029/2003GB002079
- **Model:** spray flux integrated over wet radii up to 4 µm at 80 % humidity, as U^3.41.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:24`, `@simulation/src/atmosphere/fn/Haze.cpp:34`.

### Nightingale et al. 2000 and Saltzman et al. 1993: dimethyl sulphide from the sea
Nightingale, P. D., Malin, G., Law, C. S., et al. (2000). In situ evaluation of air-sea gas exchange parameterizations using novel conservative and volatile tracers. *Global Biogeochemical Cycles* 14(1), 373–387. doi:10.1029/1999GB900091

Saltzman, E. S., King, D. B., Holmen, K., Leck, C. (1993). Experimental determination of the diffusion coefficient of dimethylsulfide in water. *Journal of Geophysical Research* 98(C9), 16481–16486. doi:10.1029/93JC01858
- **Model:** the transfer velocity against wind, scaled to the Schmidt number of DMS in sea water.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:30`, `:31`, `:110`.

### Lana et al. 2011: DMS in the sea
Lana, A., Bell, T. G., Simó, R., et al. (2011). An updated climatology of surface dimethlysulfide concentrations and emission fluxes in the global ocean. *Global Biogeochemical Cycles* 25(1). doi:10.1029/2010GB003850 (the title's spelling is the journal's)
- **Model:** Earth's mean surface concentration, 2.3 nM, until the sea has life of its own.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:32`.

### Chin et al. 1996: sulphur to sulphate
Chin, M., Jacob, D. J., Gardner, G. M., et al. (1996). A global three-dimensional model of tropospheric sulfate. *Journal of Geophysical Research* 101(D13), 18667–18690. doi:10.1029/96JD01221
- **Model:** about 0.4 of DMS sulphur ends as sulphate aerosol.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:34`.

### Guenther et al. 1993, 1995 and 2006: plant emissions
Guenther, A. B., Zimmerman, P. R., Harley, P. C., et al. (1993). Isoprene and monoterpene emission rate variability: model evaluations and sensitivity analyses. *Journal of Geophysical Research* 98(D7), 12609–12617. doi:10.1029/93JD00527

Guenther, A., Hewitt, C. N., Erickson, D., et al. (1995). A global model of natural volatile organic compound emissions. *Journal of Geophysical Research* 100(D5), 8873–8892. doi:10.1029/94JD02950

Guenther, A., Karl, T., Harley, P., et al. (2006). Estimates of global terrestrial isoprene emissions using MEGAN (Model of Emissions of Gases and Aerosols from Nature). *Atmospheric Chemistry and Physics* 6(11), 3181–3210. doi:10.5194/acp-6-3181-2006
- **Model:** isoprene against leaf temperature and light (1993), monoterpenes always (1995), canopy emission factors of a mixed cover at 30 °C and full light (MEGAN, 2006).
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:40`, `:41`, `:118`.

### Kroll et al. 2006, Griffin et al. 1999 and Hallquist et al. 2009: secondary organic aerosol
Kroll, J. H., Ng, N. L., Murphy, S. M., et al. (2006). Secondary organic aerosol formation from isoprene photooxidation. *Environmental Science & Technology* 40(6), 1869–1877. doi:10.1021/es0524301

Griffin, R. J., Cocker, D. R., Flagan, R. C., Seinfeld, J. H. (1999). Organic aerosol formation from the oxidation of biogenic hydrocarbons. *Journal of Geophysical Research* 104(D3), 3555–3567. doi:10.1029/1998JD100049

Hallquist, M., Wenger, J. C., Baltensperger, U., et al. (2009). The formation, properties and impact of secondary organic aerosol: current and emerging issues. *Atmospheric Chemistry and Physics* 9(14), 5155–5236. doi:10.5194/acp-9-5155-2009
- **Model:** yields of about 3 % for isoprene and 10 % for monoterpenes.
- **Used in:** `@simulation/src/atmosphere/fn/HazeSources.cpp:42`, `:43`.

## The atmosphere on the sphere (S4a)

The barotropic core on the cubed sphere, `docs/handoff/atmosphere-sphere.md`. Putman and Lin 2007 (the grid's non-orthogonality) and Williamson et al. 1992 (the test cases) are under [astronomy and geometry](astronomy-geometry.md); the leapfrog filter is above.

### Charney, Fjørtoft and von Neumann 1950: the barotropic vorticity equation
Charney, J. G., Fjørtoft, R., von Neumann, J. (1950). Numerical integration of the barotropic vorticity equation. *Tellus* 2(4), 237–254. doi:10.3402/tellusa.v2i4.8607 (the original Wiley record is doi:10.1111/j.2153-3490.1950.tb00336.x)
- **Model:** ∂ζ/∂t = −∇·(v (ζ + f)) with the wind from the stream function, ζ = Δψ, f = 2Ω sin φ.
- **Used in:** `@simulation/src/atmosphere/fn/SphereFlow.hpp:30`, `@simulation/src/atmosphere/type/SphereFlow.hpp:12`; `docs/handoff/atmosphere-sphere.md:83`.
- **Checked by:** `@simulation/test/AtmosphereSphereFlow.cpp:57` (the Rossby–Haurwitz wave), `:116` (steady solid rotation), `@simulation/test/AtmosphereSphereDrift.cpp:42` (unforced drift over 30 days).

### Hermeline 2000; Domelevo and Omnes 2005: the discrete duality Laplacian
Hermeline, F. (2000). A finite volume method for the approximation of diffusion operators on distorted meshes. *Journal of Computational Physics* 160(2), 481–499. doi:10.1006/jcph.2000.6466

Domelevo, K., Omnes, P. (2005). A finite volume method for the Laplace equation on almost arbitrary two-dimensional grids. *ESAIM: Mathematical Modelling and Numerical Analysis* 39(6), 1203–1249. doi:10.1051/m2an:2005047
- **Model:** the Laplacian as the energy ½ Σ diamond |∇ψ|² over diamonds of two cell centres and an edge's two vertices, with the gradient on each diamond from the differences across and along the edge; symmetric and positive on distorted meshes.
- **Used in:** `@simulation/src/atmosphere/fn/SphereOperators.hpp:50`, `@simulation/src/atmosphere/fn/SphereOperators.cpp:131`; `docs/handoff/atmosphere-sphere.md:24`, `:26`.
- **Checked by:** `@simulation/test/AtmosphereSphere.cpp:101` (symmetry, null space, positivity, the split product the solver uses), `:61` (the faces' interiors shared, still symmetric bit for bit), `:175` (local error by place), `@simulation/test/AtmosphereSpherePoisson.cpp:36` (second-order solutions).
- **Approximations:** the vertex unknowns are not solved for but replaced by least-squares fits of the cell values, so the operator is cell-centred; its local error at face edges stays at about a tenth of the value, while the solution is second order.

### Hestenes and Stiefel 1952: conjugate gradients
Hestenes, M. R., Stiefel, E. (1952). Methods of conjugate gradients for solving linear systems. *Journal of Research of the National Bureau of Standards* 49(6), 409–436. doi:10.6028/jres.049.044
- **Model:** preconditioned conjugate gradients on the symmetric stiffness, restricted to fields of zero mean.
- **Used in:** `@simulation/src/atmosphere/type/SpherePoisson.hpp:27`, `@simulation/src/atmosphere/fn/SpherePoisson.cpp:55`; `docs/handoff/atmosphere-sphere.md:46`.
- **Checked by:** `@simulation/test/AtmosphereSpherePoisson.cpp:36`, `:64` (null mode), `:94` (unconverged solves reported, the true residual), `:121` (the recursive residual reported from 1e-10 up).

### Brandt 1977: multigrid
Brandt, A. (1977). Multi-level adaptive solutions to boundary-value problems. *Mathematics of Computation* 31(138), 333–390. doi:10.1090/S0025-5718-1977-0431719-X
- **Model:** a V-cycle over the quadtree's coarser levels with Chebyshev–Jacobi smoothing (the two entries below), as the conjugate gradients' preconditioner.
- **Used in:** `@simulation/src/atmosphere/type/SpherePoisson.hpp:29`, `@simulation/src/atmosphere/fn/SphereMultigrid.hpp:9`; `docs/handoff/atmosphere-sphere.md:48`.
- **Checked by:** `@simulation/test/AtmosphereSpherePoisson.cpp:36`, iterations independent of the level; `@simulation/test/AtmosphereSphereMultigrid.cpp:24`, the V-cycle symmetric and positive.

### Adams, Brezina, Hu and Tuminaro 2003: polynomial smoothing
Adams, M., Brezina, M., Hu, J., Tuminaro, R. (2003). Parallel multigrid smoothing: polynomial versus Gauss–Seidel. *Journal of Computational Physics* 188(2), 593–610. doi:10.1016/S0021-9991(03)00194-3
- **Model:** a Chebyshev polynomial in D⁻¹K as the multigrid smoother in place of Gauss–Seidel, damping the upper part of the spectrum, with no order among the cells. The interval here, [0.2, 1.05] · λmax with λmax from 12 power steps, is Neon's proposal (`.out/review-mailbox/from-neon/DREV-NEON-002-02.txt`), not the paper's values.
- **Used in:** `@simulation/src/atmosphere/fn/SphereMultigrid.cpp:13`; `docs/handoff/atmosphere-sphere.md:50`.
- **Checked by:** `@simulation/test/AtmosphereSpherePoisson.cpp:36` (iterations independent of the level), `@simulation/test/AtmosphereSphereMultigrid.cpp:24` (the V-cycle symmetric and positive), `:82` (λmax's estimate).

### Saad 2003: the Chebyshev iteration
Saad, Y. (2003). *Iterative Methods for Sparse Linear Systems*, 2nd ed. SIAM, Philadelphia. doi:10.1137/1.9780898718003. Algorithm 12.1, "Chebyshev Acceleration", §12.3.2, p. 399.
- **Model:** the three-term recurrence of the Chebyshev iteration on an interval [α, β] (θ, δ, σ₁ = θ/δ, ρₖ₊₁ = 1/(2σ₁ − ρₖ), dₖ₊₁ = ρₖ₊₁ρₖ dₖ + 2ρₖ₊₁/δ · rₖ₊₁), applied to K with the Jacobi preconditioner D⁻¹, of degree 3.
- **Used in:** `@simulation/src/atmosphere/fn/SphereMultigrid.cpp:19`; `docs/handoff/atmosphere-sphere.md:50`.
- **Checked by:** `@simulation/test/AtmosphereSphereMultigrid.cpp:24`.

### Higham and Mary 2022: mixed-precision preconditioning
Higham, N. J., Mary, T. (2022). Mixed precision algorithms in numerical linear algebra. *Acta Numerica* 31, 347–414. doi:10.1017/S0962492922000022. §8.2, "Iterative methods with low or mixed precision preconditioner", p. 383.
- **Model:** a preconditioner applied in low precision inside a Krylov solver kept in double; the survey's examples include an fp32 multigrid preconditioning an fp64 CG. Here the multigrid V-cycle runs in float32 above its coarsest level, and CG, its residual, its product and the coarsest solve stay in double. The design (residual scaled into range, coarsest in double) is Neon's proposal (`.out/review-mailbox/from-neon/DREV-NEON-013-01.txt`), which cites no paper; the power-of-two scaling and the bound on the kernel's loads are ours.
- **Used in:** `@simulation/src/atmosphere/type/SpherePoisson.hpp:36`, `@simulation/src/atmosphere/fn/SphereMultigrid.cpp:156`, `@simulation/src/atmosphere/fn/PoissonLevel.hpp:25`; `docs/handoff/atmosphere-sphere.md:52`.
- **Checked by:** `@simulation/test/AtmosphereSphereMultigrid.cpp:24` (symmetric to float32 rounding, positive, within its rounding of the double cycle, exact under power-of-two scaling, finite for a subnormal residual, zero for zero), `:114` (the same CG iterations as the double cycle), `:135` (the float32 product bit for bit as the row sums), `@simulation/test/AtmosphereSpherePoisson.cpp:121` (the reported residual in both precisions).
- **Approximations:** the float32 cycle is symmetric only to its rounding (asymmetry under 4.3e-9 on levels 5 to 8), so plain CG rather than flexible CG relies on it taking the same iterations as the double cycle, which it does from 1e-6 to 1e-12.

### Fischer 1998: projection of successive solutions
Fischer, P. F. (1998). Projection techniques for iterative solution of Ax = b with successive right-hand sides. *Computer Methods in Applied Mechanics and Engineering* 163(1–4), 193–204. doi:10.1016/S0045-7825(98)00012-7 (record checked in Crossref, whose title drops "Ax = b"; the paper itself not read).
- **Model:** the first guess of an iterative solve as the projection, in the energy norm x K x, of the new solution on the span of earlier solutions, so the first guess is never worse in that norm than any of them. Here the span is the last three accepted ψ of the flow, in differences, solved through a 3 × 3 Gram matrix; Fischer builds a K-orthonormal basis instead. Neon's DREV-NEON-019-01 (`.out/review-mailbox/from-neon/DREV-NEON-019-01.txt`) proposed it as the fallback to extrapolation in time.
- **Used in:** `@simulation/src/atmosphere/fn/SphereFlowGuess.cpp:83`, `@simulation/src/atmosphere/fn/SphereFlow.hpp:40`; `docs/handoff/atmosphere-sphere.md:89`.
- **Checked by:** `@simulation/test/AtmosphereSphereStep.cpp:155` (fewer iterations on the Rossby–Haurwitz wave, the flow within the tolerance, the guess's K as the combination of the K dᵢ, restarts), `:29` (a refused step leaves the history).
- **Approximations:** only three levels; a difference whose Cholesky pivot falls below 1e-12 of its diagonal is dropped.

### Holmes and Featherstone 2002: normalised Legendre recursions
Holmes, S. A., Featherstone, W. E. (2002). A unified approach to the Clenshaw summation and the recursive computation of very high degree and order normalised associated Legendre functions. *Journal of Geodesy* 76(5), 279–299. doi:10.1007/s00190-002-0216-2
- **Model:** the 4π-normalised associated Legendre functions by the standard forward column recursions (their eqs. 11–13), for the spherical harmonics of the eddy band.
- **Used in:** `@simulation/src/atmosphere/fn/SphereHarmonics.hpp:7`, `@simulation/src/atmosphere/fn/SphereHarmonics.cpp:9`, the eddy band's shared recursion `@simulation/src/atmosphere/fn/EddyBand.cpp:28`; `docs/handoff/atmosphere-sphere.md:109`.
- **Checked by:** `@simulation/test/AtmosphereSphere.cpp:175` (Δ Y = −l(l + 1)/R² Y), `@simulation/test/AtmosphereSphereBand.cpp:66`, `:73` (the shared recursion against the harmonics mode by mode).

### van Leer 1974; Sweby 1984: the limited tracer flux
van Leer, B. (1974). Towards the ultimate conservative difference scheme. II. Monotonicity and conservation combined in a second-order scheme. *Journal of Computational Physics* 14(4), 361–370. doi:10.1016/0021-9991(74)90019-9

Sweby, P. K. (1984). High resolution schemes using flux limiters for hyperbolic conservation laws. *SIAM Journal on Numerical Analysis* 21(5), 995–1011. doi:10.1137/0721062
- **Model:** upwind flux plus a Lax–Wendroff correction limited by the van Leer limiter of the ratio of successive differences.
- **Used in:** `@simulation/src/atmosphere/fn/SphereTransport.hpp:20`, `@simulation/src/atmosphere/fn/SphereTransport.cpp:10`; `docs/handoff/atmosphere-sphere.md:98`.
- **Checked by:** `@simulation/test/AtmosphereSphereFlow.cpp:157` (mass, bounds, a uniform tracer).
- **Approximations:** the correction runs along one grid line per edge; across the lines the scheme is upwind and diffusive.

### Courant, Friedrichs & Lewy 1928: the Courant limit of the wind step
Courant, R., Friedrichs, K. & Lewy, H. (1928). Über die partiellen Differenzengleichungen der mathematischen Physik. *Mathematische Annalen* 100, 32–74. doi:10.1007/BF01448839
- **Model:** an explicit step is stable only while the flow carries less than a cell's content out of it in one step; here the outflow Courant number summed over a cell's edges, kept below 0.4 for the wind.
- **Used in:** `@simulation/src/atmosphere/fn/SphereTransport.hpp:14`, `@simulation/src/atmosphere/type/SphereHour.hpp:45`; `docs/handoff/atmosphere-sphere.md:130`.
- **Checked by:** `@simulation/test/AtmosphereSphereHour.cpp:73` (a window taken back at its second step and retaken in twice the steps, bit for bit a clean run).
- **Approximations:** 0.4 is the tests' margin for the leapfrog with the filter, not a derived bound.

### Jablonowski & Williamson 2011: biharmonic damping of the flow
Jablonowski, C. & Williamson, D. L. (2011). The pros and cons of diffusion, filters and fixers in atmospheric general circulation models. In Lauritzen, P. H., Jablonowski, C., Taylor, M. A. & Nair, R. D. (eds.), *Numerical Techniques for Global Atmospheric Models*, Lecture Notes in Computational Science and Engineering 80, chapter 13, 381–493. Springer. doi:10.1007/978-3-642-11640-7_13
- **Model:** scale-selective hyperdiffusion −ν ∇⁴ ζ as the grid-scale damping of a global model's vorticity, explicit on the older time level of the leapfrog.
- **Used in:** `@simulation/src/atmosphere/type/SphereDamping.hpp:10`; `docs/handoff/atmosphere-sphere.md:141`.
- **Checked by:** `@simulation/test/AtmosphereSphereDamping.cpp:192` (modes keep 1 − 2Δt ν λ² per two steps and lose ν ‖L m‖²), `:214` (bursts inside, on a face edge, at a vertex).
- **Approximations:** −ν (A⁻¹K)² stands for −ν ∇⁴; it is positive semi-definite but not a consistent ∇⁴ at the seams (`docs/handoff/atmosphere-sphere.md:142`).

### Gershgorin 1931: the certified bound of the damping
Gerschgorin, S. (1931). Über die Abgrenzung der Eigenwerte einer Matrix. *Izvestija Akademii Nauk SSSR, Otdelenie matematičeskich i estestvennych nauk* (VII série) 6, 749–754. https://www.mathnet.ru/eng/im5235
- **Model:** every eigenvalue of a matrix lies in a disc centred at a diagonal entry with radius the row's other magnitudes, so max_i Σ_j |M_ij| bounds them all; here M = A⁻¹K.
- **Used in:** `@simulation/src/atmosphere/type/SphereDamping.hpp:26`, `@simulation/src/atmosphere/fn/SphereDamping.cpp:16`; `docs/handoff/atmosphere-sphere.md:143`.
- **Checked by:** `@simulation/test/AtmosphereSphereDamping.cpp:48` (the bound above the estimate), `:238` (started by the forward step, below 0.976 the fastest mode keeps its sign, above it swings and decays, past 2.06 it grows).

### Neumaier 1974: compensated summation
Neumaier, A. (1974). Rundungsfehleranalyse einiger Verfahren zur Summation endlicher Summen. *ZAMM – Zeitschrift für Angewandte Mathematik und Mechanik* 54(1), 39–51. doi:10.1002/zamm.19740540106
- **Model:** the area means over the sphere summed with a running compensation.
- **Used in:** `@simulation/src/atmosphere/fn/SphereOperators.cpp:220`.
- **Used in (S3b):** the planet's stock totals over crust pieces in key order, `@simulation/src/planet/fn/Pieces.hpp:39`.

### Haurwitz 1940: the Rossby–Haurwitz wave
Haurwitz, B. (1940). The motion of atmospheric disturbances on the spherical Earth. *Journal of Marine Research* 3(3), 254–267. https://elischolar.library.yale.edu/journal_of_marine_research/575 (unverified: pages, given as 254–267 by Williamson et al. 1992 and as 245–267 elsewhere)
- **Model:** the wave of wavenumber 4 as an exact solution of the non-divergent barotropic vorticity equation, turning at ν = (R(3 + R) ω − 2Ω) / ((1 + R)(2 + R)) (Williamson et al. 1992, eq. 136 of the ORNL/TM-11895 report).
- **Checked by:** `@simulation/test/AtmosphereSphereFixture.hpp:59`, `@simulation/test/AtmosphereSphereFlow.cpp:57`, `@simulation/test/AtmosphereSphereStep.cpp:79`; `docs/handoff/atmosphere-sphere.md:102`.

### Phillips 1954; Stone 1978: the supercriticality of a two-layer atmosphere
Phillips, N. A. (1954). Energy transformations and meridional circulations associated with simple baroclinic waves in a two-level, quasi-geostrophic model. *Tellus* 6(3), 273–286. doi:10.1111/j.2153-3490.1954.tb01123.x
Stone, P. H. (1978). Baroclinic adjustment. *Journal of the Atmospheric Sciences* 35(4), 561–571. https://ntrs.nasa.gov/citations/19780052267
- **Model:** a two-layer atmosphere turns a meridional temperature gradient into baroclinic eddies once it passes a critical value (Phillips); the gradient's distance past it, its supercriticality, scales with f / β = a tan φ (Stone), so the same contrast is stable in the tropics and stormy in mid-latitudes. `storminess` takes the gradient times tan φ between a calm and a full contrast of its own (`climate/fn/Zonal.cpp`), a tuned ramp on that measure, not either paper's numbers.
- **Used in:** `@simulation/src/climate/type/Climate.hpp:51` (cited by its idea only), `@simulation/src/climate/fn/Zonal.cpp:53`, `@simulation/src/atmosphere/fn/Season.cpp:57`; on the sphere `@simulation/src/atmosphere/fn/SphereSeason.hpp:23`, `@simulation/src/atmosphere/fn/SphereSeason.cpp:99`.
- **Checked by:** `@simulation/test/AtmosphereSphereSeason.cpp:151` (a band's growth is EddyGrowth · storminess of its centred gradient, the polar bands' of half of it).

### Holton and Hakim 2012: the thermal wind
Holton, J. R., Hakim, G. J. (2012). *An Introduction to Dynamic Meteorology*, 5th edition. Academic Press (International Geophysics 88), section 3.4. ISBN 978-0-12-384866-6. https://shop.elsevier.com/books/an-introduction-to-dynamic-meteorology/holton/978-0-12-384866-6
- **Model:** the vertical shear of the geostrophic wind is proportional to the horizontal temperature gradient, westerly where the air cools poleward. The flat world's season (`atmosphere/fn/Season.cpp:64`) and the sphere's take it as 12 m/s per °C per degree of poleward cooling times sin 2|φ|, at most 12 m/s, a tuned scale rather than the relation's own constants.
- **Used in:** `@simulation/src/atmosphere/fn/Season.cpp:64`; on the sphere `@simulation/src/atmosphere/fn/SphereSeason.hpp:25`, `@simulation/src/atmosphere/fn/SphereSeason.cpp:101`.
- **Checked by:** `@simulation/test/AtmosphereSphereSeason.cpp:150` (0.5 °C per degree shears 6 m/s at 45°), `:158` (four times as steep, held at the limit).

### Holton and Hakim 2012: potential vorticity over terrain
Holton, J. R., Hakim, G. J. (2012). *An Introduction to Dynamic Meteorology*, 5th edition. Academic Press (International Geophysics 88), chapter 4. ISBN 978-0-12-384866-6. https://shop.elsevier.com/books/an-introduction-to-dynamic-meteorology/holton/978-0-12-384866-6
- **Model:** a shallow layer of depth H keeps its potential vorticity (ζ + f) / H, so a column shortened by terrain spins less: to first order in h / H and for ζ ≪ f (the ζ h / H term left out) the background of the carried absolute vorticity gains f h / H. The flat world's `absolute` (`atmosphere/fn/Circulation.cpp:45`) and the sphere's background take it with H = 10 km and the terrain felt to 2 500 m, a tuned depth rather than the atmosphere's.
- **Used in:** `@simulation/src/atmosphere/fn/Circulation.cpp:45` (cited by its idea only); on the sphere `@simulation/src/atmosphere/fn/SphereSurface.hpp:15`, `@simulation/src/atmosphere/fn/SphereSurface.cpp:20`.
- **Checked by:** `@simulation/test/AtmosphereSphereSurface.cpp:119` (a westerly over a mountain loses ζ on the windward slope and gains it in the lee by −t u ∂(f h / H)/∂x, both hemispheres), `:60` (the background over terrain, sea level bit for bit).

## Snow (approved, not yet written)

### Sturm et al. 2010: bulk density of snow
Sturm, M., Taras, B., Liston, G. E., et al. (2010). Estimating snow water equivalent using snow depth data and climate classes. *Journal of Hydrometeorology* 11(6), 1380–1394. doi:10.1175/2010JHM1202.1
- **Model:** snow density by depth, day of the season and snow class (their Table 4); depth per ground cell from SWE.
- **Used in:** planned, `docs/handoff/engine.md:54`, `:131`, `:150`, `:157`.
- **Validation planned:** against the paper's curves and a slope case (`docs/handoff/engine.md:157`).

### Sturm, Holmgren and Liston 1995: snow classes
Sturm, M., Holmgren, J., Liston, G. E. (1995). A seasonal snow cover classification system for local to global applications. *Journal of Climate* 8(5), 1261–1283. doi:10.1175/1520-0442(1995)008<1261:ASSCCS>2.0.CO;2
- **Model:** the snow class from the climate.
- **Used in:** planned, `docs/handoff/engine.md:131`.

### NOAA National Ocean Service: tropical cyclone genesis conditions
NOAA National Ocean Service (2024). *How do hurricanes form?* https://oceanservice.noaa.gov/facts/how-hurricanes-form.html
- **Model:** tropical cyclone genesis and maintenance require warm tropical ocean water, deep atmospheric moisture, and pre-existing wind/disturbance energy rather than dry or cool air.
- **Used in:** `@simulation/src/sphere/fn/StormSystems.cpp` (DREV-024).

### Emanuel 1986: air-sea thermodynamic maintenance of tropical cyclones (WISHE)
Emanuel, K. A. (1986). An air-sea interaction theory for tropical cyclones. Part I: Steady-state maintenance. *Journal of the Atmospheric Sciences* 43(6), 585–604. doi:10.1175/1520-0469(1986)043<0585:AASITF>2.0.CO;2
- **Model:** steady-state tropical cyclones are sustained by surface latent-heat flux from warm ocean water into moist tropical air (wind-induced surface heat exchange, WISHE), so they decay over land, cool seas, or dry air.
- **Used in:** `@simulation/src/sphere/fn/StormSystems.cpp` (DREV-024).

### NOAA JetStream: sea-level vs. station air pressure
NOAA National Weather Service. *JetStream – Air Pressure*. https://www.noaa.gov/jetstream/atmosphere/air-pressure
- **Model:** synoptic pressure maps and inverse-barometer sea-level responses use pressure reduced to mean sea level rather than elevation-reduced local station pressure.
- **Used in:** `@simulation/src/sphere/fn/SpectralAir.cpp`, `@engine/src/game/fn/SphereClouds.cpp`, `@engine/src/game/fn/Sky.cpp` (DREV-020).

### NWS Glossary: meteorological wind direction
NOAA National Weather Service. *Glossary – Wind Direction*. https://forecast.weather.gov/glossary.php?word=Wind+Direction
- **Model:** meteorological wind direction reports the compass direction *from which* the wind is blowing (e.g. a northward flow `(u = 0, v > 0)` is a southerly `"S"` wind).
- **Used in:** meteorological wind convention (native C++ reports east/south wind components in `@engine/src/game/fn/Inspect.cpp` and wind speed in `@app/src/ui/fn/GlobeWeatherSummary.cpp`).

### Locally conservative vapour transport

Rasch, P. J., Williamson, D. L. (1990). Computational aspects of moisture transport in global models of the atmosphere. *Quarterly Journal of the Royal Meteorological Society* 116(495), 1071–1090. doi:10.1002/qj.49711649504
- **Reference:** mass correction for interpolated semi-Lagrangian transport and its constraints.

Lin, S.-J., Rood, R. B. (1996). Multidimensional flux-form semi-Lagrangian transport schemes. *Monthly Weather Review* 124(9), 2046–2070. doi:10.1175/1520-0493(1996)124<2046:MFFSLT>2.0.CO;2
- **Model:** shared tracer fluxes across cell faces preserve the mass of the tracer. `@simulation/src/sphere/fn/WeatherTransport.cpp` uses the flux-form conservation principle with first-order upwind fluxes and explicit substeps.

Lauritzen, P. H., Skamarock, W. C., Prather, M. J., Taylor, M. A. (2012). A standard test case suite for two-dimensional linear transport on the sphere. *Geoscientific Model Development* 5, 887–901. doi:10.5194/gmd-5-887-2012
- **Verification:** motivates the isolated spherical tracer checks for conservation, bounds and transport in `@simulation/test/SphereWeather.cpp`.

### Subin, Riley and Mironov 2012: lake surface exchange

Subin, Z. M., Riley, W. J., Mironov, D. (2012). An improved lake model for climate simulations: Model structure, evaluation, and sensitivity analyses in CESM1. *Journal of Advances in Modeling Earth Systems* 4, M02001. doi:10.1029/2011MS000072
- **Model:** a lake supplies its own surface water and energy fluxes to the overlying atmospheric column. `@simulation/src/sphere/fn/WeatherWater.cpp` places finite lake water in its local atmospheric cell, and `SpectralAir.cpp` exchanges rain and evaporation over that surface. The [spherical weather contract](../simulation/sphere-surface.md#weather) records the simplified lake thermodynamics.

### Met Office: atmospheric rainbow formation conditions
Met Office. *Rainbows*. https://weather.metoffice.gov/learn-about/weather/optical-effects/rainbows
- **Model:** atmospheric rainbows require unobstructed direct sunlight shining from behind the observer onto falling rain droplets ahead at the antisolar angle, so solid overcast blocking the sun behind the observer suppresses the bow and distant rain curtains start at the curtain distance.
- **Used in:** `@render/src/atmosphere/service/AtmospherePass.cpp`, `@render/shader/post/Fog.frag.slang`.

### NOAA NHC / Schott et al. 2012: Saffir–Simpson Hurricane Wind Scale
Schott, T., Landsea, C., Hafele, G., Lorens, J., Taylor, A., Thurm, H., Ward, B., Willis, M., Zaleski, W. (2012). *The Saffir–Simpson Hurricane Wind Scale*. NOAA National Hurricane Center. https://www.nhc.noaa.gov/aboutsshws.php
- **Model:** 1-minute sustained tropical cyclone wind thresholds (33, 43, 50, 58, 70 m/s for Categories 1–5) used to classify live hurricane intensity on the 3D globe weather overview.
- **Used in:** `@app/src/ui/fn/GlobeWeatherSummary.cpp`.

### Tape 1994: atmospheric ice-crystal halos, Bravais parhelia and diamond dust
Tape, W. (1994). *Atmospheric Halos*. Antarctic Research Series, Vol. 64. American Geophysical Union. doi:10.1029/AR064
- **Model:** 22° circular minimum-deviation refraction through 60° hexagonal ice prisms ($n_{\text{ice}} \approx 1.3078\text{–}1.3157$), elevation-dependent horizontal parhelia (sundogs) via Bravais effective refractive index $n'(h) = \sqrt{(n^2 - \sin^2 h)/(1 - \sin^2 h)}$, upper tangent arc, and cold-air diamond-dust crystal optics.
- **Used in:** `@render/src/sky/fn/SkyLight.cpp` (`computeIceOptics`), `@render/src/atmosphere/service/AtmospherePass.cpp`, `@render/shader/sky/Sky.frag.slang`.

### Greenler 1980: ice-halo dispersion and optical geometry
Greenler, R. (1980). *Rainbows, Halos, and Glories*. Cambridge University Press. ISBN 0-521-23605-3.
- **Model:** chromatic inner-red / outer-blue dispersion and sharp inner dark boundary of the 22° halo, parhelia tail along the parhelic circle, and tangent-arc cusp geometry.
- **Used in:** `@render/shader/sky/Sky.frag.slang` (`evalIceOptics`).

### Minnaert 1954: Belt of Venus, Earth's shadow and lunar halos
Minnaert, M. (1954). *The Nature of Light and Colour in the Open Air*. Dover Publications. ISBN 0-486-20196-1.
- **Model:** anti-solar civil-twilight Earth's shadow arch rising geometrically at roughly twice solar depression beneath the pink-lilac backscattered Belt of Venus band, plus scotopic silvery lunar 22° halos in thin cirrostratus.
- **Used in:** `@render/shader/common/Atmosphere.slang` (`evalSkyRadiance`), `@render/shader/sky/Sky.frag.slang`.

Firn densification (Herron and Langway 1980) is under [ice](ice.md).

### Isothermal hydrostatic profile

Fitzpatrick, R. (2016). *Fluid Mechanics*. University of Texas at Austin. Eq. 13.8 gives the exponential pressure profile used in `WeatherSample.cpp`. `SphereClimate.cpp` reduces that profile to the reference height where the area-weighted surface pressure matches the bulk atmosphere. [Isothermal atmosphere](https://farside.ph.utexas.edu/teaching/336L/Fluid/node186.html)

### U.S. Standard Atmosphere 1976: reference tropospheric lapse and scale height
NOAA, NASA, U.S. Air Force (1976). *U.S. Standard Atmosphere, 1976*. NOAA-S/T 76-1562, U.S. Government Printing Office, Washington, D.C.
- **Model:** reference tropospheric lapse rate `6.5 K/km` and scale height `8.4 km` alongside gas-law $H = R T / (M g)$ in `@simulation/src/sphere/constant/Weather.hpp`.

### Eady 1949: baroclinic instability
Eady, E. T. (1949). Long waves and cyclone waves. *Tellus* 1(3), 33–52. doi:10.3402/tellusa.v1i3.8507
- **Model:** baroclinic eddy vorticity growth driven by resolved horizontal temperature gradients $\nabla_H T$ and Coriolis parameter $f$ in `@simulation/src/sphere/fn/SpectralAir.cpp`.

### Ideal-gas heat capacity, ice/liquid saturation and nondilute moist pseudoadiabat

McBride, B. J., Zehe, M. J., and Gordon, S. (2002). *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*. NASA/TP–2002-211556. `@simulation/src/sphere/fn/AirThermodynamics.cpp` evaluates the seven-term $C_p/R$ fit from Eq. 1 with NASA CEA coefficients for N₂, O₂, CO₂ and H₂O(g) over 200–1000 K and 1000–6000 K; the mixture heat capacity follows the species mass fractions. [Technical report](https://ntrs.nasa.gov/citations/20020085330) · [NASA CEA species data](https://github.com/nasa/cea/blob/main/data/thermo.inp)

International Association for the Properties of Water and Steam (2011). *Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water Substance*, R14-08(2011). Eq. 6 supplies ice Ih sublimation pressure from 50 K to the triple point; `@simulation/src/sphere/fn/AirThermodynamics.cpp` derives sublimation heat from the Clausius–Clapeyron slope alongside liquid saturation from [IAPWS SR1-86(1992)](planet.md#iapws-1992-water-phase-equilibrium). [IAPWS release](https://iapws.org/technical-guidance/release/MeltSub)

Ding, F., and Pierrehumbert, R. T. (2016). Convection in condensible-rich atmospheres. *The Astrophysical Journal* 822(1), 24. Eq. 12 supplies the nondilute saturated pseudoadiabat in `@simulation/src/sphere/fn/AirThermodynamics.cpp`, accounting for condensible H₂O vapour effects on mixture pressure, gas constant and heat capacity across `SphereClimate.cpp`, `SpectralAir.cpp`, `WeatherSample.cpp`, `WeatherWater.cpp`, `PlanetEvolution.cpp`, `CloudColumn.cpp`, `MarineCloud.cpp`, and `PlanetClouds.cpp`. [DOI](https://doi.org/10.3847/0004-637X/822/1/24)

### Clear-sky shortwave radiative transfer and surface albedos

Nicholls, H., and Soucasse, L. (2025). *spectral_files/Dayspring/48*. PROTEUS Framework for Planetary Evolution, Zenodo, CC BY 4.0. `@simulation/assets/climate/shortwave-dayspring.inc` (SHA-256 `9ceca3bdd50984c43655e93fc60d9c7df36327cce47983adc138662d11ef5d97`) and `@simulation/src/sphere/fn/ShortwaveAtmosphere.cpp` reduce the 48-band DACE H₂O, CO₂, N₂ line and H₂O–H₂O, N₂–H₂O, N₂–N₂, CO₂–CO₂ continuum opacities (0.1–10⁸ Pa, 100–2895 K) to one passive bolometric layer matching black and white Lambertian ground limits. [Data](https://doi.org/10.5281/zenodo.15721749) · [Nicholls et al. (2024)](https://doi.org/10.1029/2024JE008576)

Heng, K., Mendonça, J. M., and Lee, J.-M. (2014). Analytical models of exoplanetary atmospheres. II. Radiative transfer via the two-stream approximation. *Astrophysical Journal Supplement Series* 215(1), 4. Sections 3.2 and 6.4 supply the energy-conserving hemispheric two-stream closure with diffusivity factor $D = 2$ used in `ShortwaveAtmosphere.cpp` and `CloudRadiation.cpp` (`cloudLayer`, `addCloudReflection`, `cloudReflectedDelta`). [DOI](https://doi.org/10.1088/0067-0049/215/1/4)

Amundsen, D. S., Tremblin, P., Manners, J., Baraffe, I., and Mayne, N. J. (2017). Treatment of overlapping gaseous absorption with the correlated-k method in hot Jupiter and brown dwarf atmosphere models. *Astronomy & Astrophysics* 598, A97. Random overlap of correlated-k gas opacities informs the precomputed `shortwave-dayspring.inc` table used by `ShortwaveAtmosphere.cpp`. [DOI](https://doi.org/10.1051/0004-6361/201629322)

Sneep, M., and Ubachs, W. (2005). Direct measurement of the Rayleigh scattering cross section in various gases. *Journal of Quantitative Spectroscopy and Radiative Transfer* 92(3), 293–310; Graham, R. J., Lichtenberg, T., and Pierrehumbert, R. T. (2022). CO₂ Ocean Bistability on Terrestrial Exoplanets. *Journal of Geophysical Research: Planets* 127, e2022JE007456; and Prša, A., Harmanec, P., Torres, G., et al. (2016). Nominal values for selected solar and planetary quantities. *The Astronomical Journal* 152(2), 41. Band-weighted CO₂, N₂, O₂, and H₂O Rayleigh scattering and 5772 K solar band weights (`SolarShare`) underpin `shortwave-dayspring.inc` and `CloudRadiation.cpp`. [Sneep & Ubachs](https://doi.org/10.1016/j.jqsrt.2004.07.025) · [Graham et al.](https://doi.org/10.1029/2022JE007456) · [Prša et al.](https://doi.org/10.3847/0004-6256/152/2/41)

Goldblatt, C., Robinson, T. D., Zahnle, K. J., and Crisp, D. (2013, corrected 2014). Low simulated radiation limit for runaway greenhouse climates. *Nature Geoscience* 6, 661–667. Pure-steam 27 MPa runaway-greenhouse shortwave absorption (~286–294 W/m² at 340 W/m² incident, independent of ground albedo) validates `ShortwaveAtmosphere.cpp` in `@simulation/test/GeologicalAgeSeek.cpp`. [Paper](https://doi.org/10.1038/ngeo1892) · [Corrigendum](https://doi.org/10.1038/ngeo2296)

Gilbert-Janizek, S., Barnes, R. K., Driscoll, P. E., Wogan, N. F., Mandell, A. M., Birky, J. L., Carone, L., and Garcia, R. (2026). A whole-planet model of the Earth without life for terrestrial exoplanet studies. *The Planetary Science Journal* 7, 216. Section 3.7 supplies broadband ground albedos of `0.10` for open water and `0.60` for sea ice in `CloudRadiation.hpp` (`ShortwaveGroundAlbedo`). [DOI](https://doi.org/10.3847/PSJ/ae9d79)

Baldridge, A. M., Hook, S. J., Grove, C. I., and Rivera, G. (2009). The ASTER spectral library version 2.0. *Remote Sensing of Environment* 113, 711–715; and Coddington, O. M., Richard, E. C., Harber, D., Pilewskie, P., Woods, T. N., Snow, M., Chance, K., Liu, X., and Sun, K. (2023). Version 2 of the TSIS-1 Hybrid Solar Reference Spectrum and Extension to the Full Spectrum. *Earth and Space Science* 10, e2022EA002637. TSIS-1 HSRS solar-weighted reflectances over 400–2500 nm of JPL Ward34 solid basalt (`0.159319`) and JHU Bonsall tonalite H1 (`0.225208`) supply the exposed mafic and felsic rock albedos in `CloudRadiation.hpp` (`ShortwaveGroundAlbedo`). [Baldridge et al.](https://doi.org/10.1016/j.rse.2008.11.007) · [Coddington et al.](https://doi.org/10.1029/2022EA002637)

Nicholls, H., Lichtenberg, T., Bower, D. J., and Pierrehumbert, R. (2024). Magma ocean evolution at arbitrary redox state. *Journal of Geophysical Research: Planets* 129, e2024JE008576; and Essack, Z., Seager, S., and Pajusalu, M. (2020). Low-albedo surfaces of lava worlds. *The Astrophysical Journal* 898, 160. Section 2.3.2 supplies the `0.10` silicate-melt ground albedo in `CloudRadiation.hpp`. [Nicholls et al.](https://doi.org/10.1029/2024JE008576) · [Essack et al.](https://doi.org/10.3847/1538-4357/ab9cba)

### Deep convective clouds, marine stratocumulus and cloud radiative forcing

Ackerman, A. S., and Marley, M. S. (2001). Precipitating condensation clouds in substellar atmospheres. *The Astrophysical Journal* 556(2), 872–884. Equations 4–5 (convective updraft mixing vs sedimentation), Eq. 9 & Table 1 (lognormal size distribution $\sigma = 2$, slip-corrected Stokes + inertial drag settling), and Eq. 16 (geometric-optics cloud extinction) inform `@simulation/src/sphere/fn/CloudColumn.cpp`. [DOI](https://doi.org/10.1086/321540)

Huber, M. L., Perkins, R. A., Laesecke, A., Friend, D. G., Sengers, J. V., Assael, M. J., Metaxa, I. N., Vogel, E., Mareš, R., and Miyagawa, K. (2009). New International Formulation for the Viscosity of H₂O (IAPWS R12-08). *Journal of Physical and Chemical Reference Data* 38(2), 101–125. Alongside U.S. Standard Atmosphere (1976) Eq. 51 dry-air Sutherland viscosity, supplies the dilute-steam viscosity closure in `CloudColumn.cpp`. [DOI](https://doi.org/10.1063/1.3088050)

Wood, R., and Bretherton, C. S. (2006). On the Relationship between Stratiform Low Cloud Cover and Lower-Tropospheric Stability. *Journal of Climate* 19(24), 6425–6432. Equations 4–6 (estimated inversion strength) and Figure 6b (`0.060 K^-1` cover slope over the 10 K range in §2) inform `@simulation/src/sphere/fn/MarineCloud.cpp`. [DOI](https://doi.org/10.1175/JCLI3988.1)

Wyant, M. C., Bretherton, C. S., Rand, H. A., and Stevens, D. E. (1997). Numerical Simulations and a Conceptual Model of the Stratocumulus to Trade Cumulus Transition. *Journal of the Atmospheric Sciences* 54(1), 168–192. The `700 m` marine boundary-layer inversion depth informs `MarineCloud.cpp`. [DOI](https://doi.org/10.1175/1520-0469(1997)054<0168:NSAACM>2.0.CO;2)

Zuidema, P., Westwater, E. R., Fairall, C., and Hazen, D. (2005). Ship-based liquid water path estimates in marine stratocumulus. *Journal of Geophysical Research: Atmospheres* 110(D20), D20206. The `0.15 kg/m²` near-adiabatic liquid-water-path envelope informs `MarineCloud.cpp` and detrained stratiform/anvil cloud path capping in `PlanetClouds.cpp`. [DOI](https://doi.org/10.1029/2005JD005833)

Pierrehumbert, R. T., and Ding, F. (2016). Dynamics of atmospheres with a non-dilute condensible component. *Proceedings of the Royal Society A* 472, 20160107; and Wolf, E. T., and Toon, O. B. (2015). The evolution of habitable climates under the brightening Sun. *Journal of Geophysical Research: Atmospheres* 120(12), 5775–5794. Nondilute H₂O transition scaling and moist-greenhouse cloud stabilization inform `MarineCloud.cpp` (`NearNondiluteRatio`) and dilute marine convective forcing in `PlanetClouds.cpp`. [Pierrehumbert & Ding](https://doi.org/10.1098/rspa.2016.0107) · [Wolf & Toon](https://doi.org/10.1002/2015JD023302)

Pluriel, W., Marcq, E., and Turbet, M. (2019). Modeling the albedo of Earth-like magma ocean planets with H₂O–CO₂ atmospheres. *Icarus* 317, 583–590. Table 4 supplies the 37-band per-optical-depth cloud co-albedo and transport-scattering efficiencies (`SolarCloud`) scaled by geometric-optics extinction optical depth $\tau = Q_{\text{ext}} \frac{3W}{4\rho r_e} = \frac{3W}{2\rho r_e}$ ($Q_{\text{ext}} = 2$) in `@simulation/src/radiation/fn/CloudRadiation.cpp`. [DOI](https://doi.org/10.1016/j.icarus.2018.08.023)

Stephens, G. L. (1978). Radiation profiles in extended water clouds. II: Parameterization schemes. *Journal of the Atmospheric Sciences* 35(11), 2123–2132. Geometric-optics cloud extinction $\tau = 3W/(2\rho r_e)$ (Eq. 5) and broadband thermal-IR cloud emissivity $\varepsilon_{\text{IR}} = 1 - \exp(-0.95\,\tau)$ (Eq. 14, giving $k_{\text{IR}} = 142.5\text{ m}^2/\text{kg}$ at $r_e = 10\,\mu\text{m}$, midpoint of Stephens' $130\text{–}158\text{ m}^2/\text{kg}$) inform `CloudRadiation.cpp` (`prepareCloudOptics`, `cloudLongwaveDeltaWm2`), combined with the Carone et al. (2025) Eddington IR window transmission $2/(2 + \tau_v)$ evaluated on the overlying above-cloud H₂O partial pressure in `PlanetCloudState.cpp` so high clouds retain physical LW trapping while optically thick moist atmospheres attenuate cloud LW forcing cleanly and preserve $d(\mathrm{OLR})/dT > 0$. [DOI](https://doi.org/10.1175/1520-0469(1978)035<2123:RPIEWC>2.0.CO;2)

Windsor, J. D., Robinson, T. D., Kopparapu, R., Young, A., Trilling, D. E., and Llama, J. (2023). A Radiative-convective Model for Terrestrial Planets with Self-consistent Patchy Clouds. *The Planetary Science Journal* 4, 94. Equation 3 informs patchy-cloud area weighting of longwave fluxes and insolation weighting of shortwave fluxes in `@simulation/src/sphere/fn/PlanetClouds.cpp`. [DOI](https://doi.org/10.3847/PSJ/acbf2d)

L'Ecuyer, T. S., Beaudoing, H. K., Rodell, M., et al. (2015). The Observed State of the Energy Budget in the Early Twenty-First Century. *Journal of Climate* 28(21), 8319–8346; Priestley, C. H. B., and Taylor, R. J. (1972). On the Assessment of Surface Heat Flux and Evaporation Using Large-Scale Parameters. *Monthly Weather Review* 100(2), 81–92; Sundqvist, H. (1988). Parameterization of condensation and associated clouds in models for weather prediction and general circulation simulation. In *Physically-Based Modelling and Simulation of Climate and Climatic Change*, NATO ASI Series C 243, 433–461; and Feistel, R., and Wagner, W. (2006). A New Equation of State for H₂O Ice Ih. *Journal of Physical and Chemical Reference Data* 35(2), 1021–1047. Surface/tropospheric convective forcing, equilibrium Bowen latent share $s/(s+\gamma)$, Sundqvist (1988) convective cloud-water conversion timescale (`500 s`), and ice fusion enthalpy inform `PlanetCloudState.cpp`. [L'Ecuyer et al.](https://doi.org/10.1175/JCLI-D-14-00556.1) · [Priestley & Taylor](https://doi.org/10.1175/1520-0493(1972)100<0081:OTAOSH>2.3.CO;2) · [Sundqvist](https://doi.org/10.1007/978-94-009-3041-4_10) · [Feistel & Wagner](https://doi.org/10.1063/1.2183324)

Pierrehumbert, R. T. (2010). *Principles of Planetary Climate*. Cambridge University Press, §2.3.5. Hydrostatic Clausius–Clapeyron water-vapor scale-height reduction along the moist adiabat informs `troposphericVaporKgM2` in `@simulation/src/sphere/fn/PlanetClouds.cpp` and `vaporScaleHeightM` in `@simulation/src/sphere/fn/SphereClimate.cpp`. [DOI](https://doi.org/10.1017/CBO9780511780783)

Lichtenberg, T., Schaefer, L., Krissansen-Totton, J., Miguel, Y., Sergeev, D. E., et al. (2026). Coupled atmospHere Interior modeL Intercomparison (CHILI)—Protocol Version 1.0: A CUISINES Intercomparison Project of Magma Ocean Models. *The Planetary Science Journal* 7(5), 108. Prescribes constant planetary Bond albedo (`0.10`) with cloud radiative effects disabled (clear-sky OLR only), supported via `ScopedRadiativeOverride` in `@simulation/src/sphere/fn/PlanetClouds.cpp` and exercised by `@simulation/tool/InitialAuditCommand.cpp` (`terra initial-audit`). [DOI](https://doi.org/10.3847/PSJ/ae593b)

### Planetary moisture budget, meridional heat transport, and orographic precipitation

Bolton, D. (1980). The computation of equivalent potential temperature. *Monthly Weather Review* 108(7), 1046–1053. [DOI](https://doi.org/10.1175/1520-0493(1980)108<1046:TCOEPT>2.0.CO;2); and Emanuel, K. A. (1994). *Atmospheric Convection*. Oxford University Press, §4.7, ISBN 978-0-19-506630-2. Moist adiabatic lapse rate $\Gamma_m(T, p)$ (implemented in nondilute form via Ding & Pierrehumbert 2016) sets the wet-world tropospheric lapse rate in `@simulation/src/sphere/fn/SphereClimate.cpp`.

Peixoto, J. P., and Oort, A. H. (1992). *Physics of Climate*. American Institute of Physics Press, New York, Ch. 7 & Table 12.1, ISBN 978-0-88318-712-8. Three-cell meridional circulation, global mean precipitation ($1.0\text{ m/yr}$), mean marine surface wind (~$9\text{ m/s}$), global near-surface relative humidity ($0.77$ global / $0.80$ marine), and global runoff-evaporation hydrological closure inform `@simulation/src/sphere/fn/SphereClimate.cpp` and `@simulation/src/sphere/fn/SphereOcean.cpp`.

Flannery, B. P. (1984). Two-dimensional energy balance models with seasonal cycles. *Journal of the Atmospheric Sciences* 41(3), 414–421. [DOI](https://doi.org/10.1175/1520-0469(1984)041<0414:TEBMWS>2.0.CO;2); and Frierson, D. M. W., Held, I. M., and Zurita-Gotor, P. (2007). A gray-radiation aquaplanet moist GCM. Part II: Energy transports in altered climates. *Journal of the Atmospheric Sciences* 64(6), 1959–1976. [DOI](https://doi.org/10.1175/JAS3935.1). Moist static energy meridional diffusivity $D(T) = D_{\text{dry}}(1 + \text{RH}\,(L_v/c_p)\,dq_s/dT)$ scales North (1975) $P_2(\sin\phi)$ pole-to-equator temperature contrast across cold, temperate, and warm climates in `@simulation/src/sphere/fn/SphereOcean.cpp`, `@simulation/src/sphere/fn/SphereClimate.cpp`, and `@simulation/src/sphere/fn/PlanetCarbon.cpp`.

Trenberth, K. E. (1998). Atmospheric moisture residence times and cycling: Implications for rainfall rates and climate change. *Climatic Change* 39(4), 667–694. [DOI](https://doi.org/10.1023/A:1005319109110); Trenberth, K. E. (1999). Atmospheric moisture recycling: Role of advection and local evaporation. *Journal of Climate* 12(5), 1368–1381. [DOI](https://doi.org/10.1175/1520-0442(1999)012<1368:AMRROA>2.0.CO;2); and van der Ent, R. J., Savenije, H. H. G., Schaefli, B., and Steele-Dunne, S. C. (2010). Origin and fate of atmospheric moisture over continents. *Water Resources Research* 46(9), W09525. [DOI](https://doi.org/10.1029/2010WR009127). Atmospheric water-vapor residence time ($\tau_q \approx 9\text{ days}$), net advection moisture length scale ($L_q = U_q \tau_q \approx 2488\text{ km}$), and 40% continental precipitation recycling share govern upwind fetch decay and continentality in `@simulation/src/sphere/fn/SphereClimate.cpp`.

Roe, G. H. (2005). Orographic precipitation. *Annual Review of Earth and Planetary Sciences* 33, 645–671. [DOI](https://doi.org/10.1146/annurev.earth.33.092203.122541); and Smith, R. B., and Barstad, I. (2004). A linear theory of orographic precipitation. *Journal of the Atmospheric Sciences* 61(12), 1377–1391. [DOI](https://doi.org/10.1175/1520-0469(2004)061<1377:ALTOOP>2.0.CO;2). Equation 4 water-vapor scale height $H_v = R_v T^2 / (L_v \Gamma)$ governs exponential upwind rain-shadow moisture depletion ($\exp(-\Delta z_{\text{up}}/H_v)$) and windward adiabatic condensation enhancement ($1 - \exp(-\Delta z_{\text{loc}}/H_v)$) in `@simulation/src/sphere/fn/SphereClimate.cpp`.

Holton, J. R., and Hakim, G. J. (2012) (credited above), §§2.7.2, 5.3, and 6.4, together with Eady (1949), supply tropospheric buoyancy frequency ($N = 0.01\text{ s}^{-1}$), ~15° Ekman boundary-layer cross-isobaric surface wind deflection, and the first baroclinic Rossby deformation radius $L_R = N H / f_{45}$ governing area-conservative implicit Backward-Euler frontal precipitation diffusion ($\sigma = L_R / (2\pi)$) in `@simulation/src/weather/fn/MoistureDiffusion.cpp` and `@simulation/src/weather/fn/ClimateMoisture.cpp`.

Leung, L. R., and Ghan, S. J. (1998). Parameterizing subgrid orographic precipitation and surface cover in climate models. *Monthly Weather Review* 126(12), 3271–3291. [DOI](https://doi.org/10.1175/1520-0493(1998)126<3271:PSOPAS>2.0.CO;2). Informs the directional subgrid orographic barrier descriptors (`ridgeStrike`, `ridgeAnisotropy`, `subgridReliefM`, `passOpenness`, `sectorBarrierM`) and cross-ridge wind blocking ($\sin\theta = |\hat{\mathbf{w}} \times \hat{\mathbf{s}}|$) in `@simulation/src/weather/fn/DirectionalOrography.cpp`, `@simulation/src/weather/fn/ClimateTemperature.cpp`, `@simulation/src/weather/fn/ClimateMoisture.cpp`, and `@simulation/src/weather/fn/SynopticClimate.cpp`.

ECMWF (2019). *IFS Documentation CY46R1 – Part IV: Physical Processes*, Eq. 12.24. European Centre for Medium-Range Weather Forecasts, Reading, UK. [PDF](https://www.ecmwf.int/sites/default/files/elibrary/2019/81141-ifs-documentation-cy46r1-part-iv-physical-processes_1.pdf#page=204). Supplies the moist-static-energy condensation/evaporation latent heating tendency $\Delta T = L_v(T)\,(C - E)/(c_p\,M_{\text{col}})$ coupled into `@simulation/src/weather/fn/SpectralAirMoisture.cpp`.
