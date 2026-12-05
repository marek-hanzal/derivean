# Credits: rendering

Part of [Credits](../credits.md); the entry format is explained there. The renderer draws what the simulation decides; the clean-air and haze optics it reads come from the [atmosphere](atmosphere.md).

### Gibson, Tsai and Parr 1998: visible incandescence

Gibson, C. E., Tsai, B. K., Parr, A. C. (1998). *Radiance Temperature Calibrations*. NIST Special Publication 250-43. [NIST](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication250-43.pdf)

- **Model:** use the Wien limit of Planck spectral radiance and the second radiation constant to convert exposed lava temperatures into visible irradiance. Project the finite emitting footprint toward terrain and water receivers.
- **Used in:** `@render/src/weather/fn/LavaLight.cpp`, `@render/shader/common/LavaLighting.slang`, `@render/shader/common/Volcano.slang`, `@render/shader/common/VolcanicLava.slang`, `@render/shader/terrain/Cube.frag.slang`.
- **Approximations:** three visible bands in place of a full spectral integral, exposure-relative normalization, up to eight emitters, and diffuse local bank reflectance without a separate shadow map per patch.

### Bird and Hulstrom 1981: clear-sky light on the ground
Bird, R. E., Hulstrom, R. L. (1981). *A simplified clear sky model for direct and diffuse insolation on horizontal surfaces*. Technical Report SERI/TR-642-761, Solar Energy Research Institute, Golden, CO. doi:10.2172/6510849
- **Model:** the share of light scattered out of the sun's beam that reaches the ground (0.79), the forward share of haze scattering (0.84), and the split of the haze's transmittance into absorbed and scattered parts.
- **Used in:** `@game/src/sky/fn/clearSky.ts:6`, `:9`, `:42`, `:64`; `docs/architecture.md:85`; `docs/handoff/renderer.md:31`.
- **Approximations:** below a 1° sun the sky light follows Earth's civil twilight instead of the model, which would leave the ground black (`clearSky.ts:9`).

### Kasten and Young 1989: air mass
Kasten, F., Young, A. T. (1989). Revised optical air mass tables and approximation formula. *Applied Optics* 28(22), 4735. doi:10.1364/AO.28.004735
- **Model:** the air mass the sun's light crosses at a given height over the horizon.
- **Used in:** `@game/src/sky/fn/clearSky.ts:22`; `docs/handoff/renderer.md:31`.

### Hapke 1981: diffusive reflectance
Hapke, B. (1981). Bidirectional reflectance spectroscopy: 1. Theory. *Journal of Geophysical Research* 86(B4), 3039–3054. doi:10.1029/JB086iB04p03039
- **Model:** (1 − γ)/(1 + γ) with γ = √(1 − albedo), the light a surface returns to the sky (used in the earlier palette horizon whitening before the physical Rayleigh/Mie/Ozone sky model replaced it in `@game/src/sky/fn/skyLight.ts`).

### Koschmieder 1924: how far one sees through the air
Koschmieder, H. (1924). Theorie der horizontalen Sichtweite. *Beiträge zur Physik der freien Atmosphäre* 12, 33–53.
- **Model:** a dark target fades to 2 % contrast after 3.912 / extinction; the view distance drawn through the haze.
- **Used in:** `@game/src/sky/fn/skyLight.ts:55` (cited by name only); `docs/handoff/atmosphere.md:69`.

### Henyey and Greenstein 1941: the phase function of cloud
Henyey, L. G., Greenstein, J. L. (1941). Diffuse radiation in the Galaxy. *The Astrophysical Journal* 93, 70. doi:10.1086/144246
- **Model:** forward-peaked scattering of sunlight inside cloud.
- **Used in:** `@game/src/clouds/fn/marchNode.ts:88` (cited by name only); `docs/handoff/brief/clouds.md:44`.

### Beer–Lambert attenuation
The exponential loss of the direct beam with optical depth (Bouguer 1729, Lambert 1760, Beer 1852), textbook physics without a single modern source; named in `@game/src/clouds/fn/sunThrough.ts:4` and `docs/handoff/brief/clouds.md:44`.

### Schlick 1994: Fresnel reflectance of water
Schlick, C. (1994). An inexpensive BRDF model for physically-based rendering. *Computer Graphics Forum* 13(3), 233–246. doi:10.1111/1467-8659.1330233
- **Model:** a mirror of the sky at grazing angles, clear when looked into.
- **Used in:** `@game/src/water/fn/sheetSurface.ts:36` (cited by name only).

### Pharr, Jakob and Humphreys 2023 — reflection and transmission at a dielectric interface

Pharr, M., Jakob, W., Humphreys, G. (2023). *Physically Based Rendering: From Theory to Implementation*, 4th ed., §9.3. MIT Press. [Specular Reflection and Transmission](https://www.pbr-book.org/4ed/Reflection_Models/Specular_Reflection_and_Transmission).
- **Model:** the unpolarized Fresnel reflectance and Snell's law for the view ray entering the water.
- **Used in:** `@render/shader/water/Water.frag.slang`.

### Vlachos 2010 — dual-phase flow maps

Vlachos, A. (2010). Water Flow in Portal 2. *Advances in Real-Time Rendering in 3D Graphics and Games*, SIGGRAPH. [Course and slides](https://advances.realtimerendering.com/s2010/index.html).
- **Model:** two phase-offset samples move detail with the current. DeRivean uses a cosine crossfade which reaches zero weight at each sample's period boundary.
- **Used in:** `@render/shader/common/WaterWaves.slang`.

### Pope and Fry 1997: pure-water spectral absorption
Pope, R. M., Fry, E. S. (1997). Absorption spectrum (380–700 nm) of pure water. II. Integrating cavity measurements. *Applied Optics* 36(33), 8710–8723. doi:10.1364/AO.36.008710
- **Model:** red/green/blue water extinction coefficients (`0.42`, `0.068`, `0.019 m⁻¹`) for underwater depth-color absorption and clarity.
- **Used in:** `@simulation/src/water/fn/Waves.cpp:85` (`waterOptics`).

### Johnson et al. 2006: substrate visibility through grain cover

Johnson, J. R., Sohl-Dickstein, J., Grundy, W. M., Arvidson, R. E., Bell, J. F. III, Christensen, P., Graff, T., Guinness, E. A., Kinch, K., Morris, R., and Shepard, M. K. (2006). Radiative transfer modeling of dust-coated Pancam calibration target materials: Laboratory visible/near-infrared spectrogoniometry. *Journal of Geophysical Research: Planets* 111, E12S07. [DOI](https://doi.org/10.1029/2005JE002658).

The optical thickness from grain cross section and filling fraction informs the vertical exposed-area estimate in `@simulation/src/sphere/fn/GlobeMesh.cpp`. The globe mixes the sampled substrate and the cover colours by that area fraction, using an opaque-grain approximation with the material's median diameter.

### Quilez: analytic gradient noise and derivative-weighted mountain erosion
Quilez, I. *Value/Gradient Noise Derivatives* and *Elevated / Rainforest* procedural terrain notes (iquilezles.org/articles/morenoise/).
- **Model:** single-pass analytic 3D noise derivatives combined with accumulated-slope damping `1 / (1 + k · |∇h|)` so alpine ridges stay sharp while lower flanks smooth into aprons.
- **Used in:** `@simulation/src/core/fn/Noise.cpp` (`gradientNoise3Grad`), `@simulation/src/sphere/fn/SphereRelief.cpp` (`sampleSphereRelief`).

### Perlin 1985, 2002; Worley 1996: noise for cloud structure
Perlin, K. (1985). An image synthesizer. *ACM SIGGRAPH Computer Graphics* 19(3), 287–296. doi:10.1145/325165.325247

Perlin, K. (2002). Improving noise. *ACM Transactions on Graphics* 21(3), 681–682. doi:10.1145/566654.566636

Worley, S. (1996). A cellular texture basis function. *Proceedings of SIGGRAPH 96*, ACM, 291–294. doi:10.1145/237170.237267
- **Model:** tileable gradient and cellular noise for the structure below a weather cell (heaped domes, smooth and cellular channels, fine wisps).
- **Used in:** `@game/src/clouds/constant/noise.ts:60`, `:61`, `:71` (cited by name only; which Perlin variant is not stated).
- **Used in (Perlin 2002, S3b):** 3D gradient noise with the quintic fade and twelve edge gradients for the planet on the sphere (plate warp, swell, primordial plumes), `@simulation/src/core/fn/Noise.hpp:16`, `@simulation/src/core/fn/Noise.cpp:83`.
- **Note:** the noise shapes cloud detail inside a simulated weather cell; where and how much cloud there is comes from the simulation (`docs/handoff/brief/clouds.md`).

### Williams 1978: shadow maps
Williams, L. (1978). Casting curved shadows on curved surfaces. *ACM SIGGRAPH Computer Graphics* 12(3), 270–274. doi:10.1145/965139.807402
- **Model:** a depth map seen from the light; a point is in shadow where something lies nearer the light along its ray.
- **Used in:** `@game/src/shadow/constant/cascades.ts:1`, `@game/src/shadow/fn/sunlit.ts:15`; the maps are drawn by `@game/src/shadow/service/SunShadow.ts` with `@game/src/shadow/fn/casterSurface.ts`.
- **Approximations:** the maps hold only faces that look away from the sun (where a ray leaves solid ground), so lit faces cannot shadow themselves.

### Reeves, Salesin and Cook 1987: percentage-closer filtering
Reeves, W. T., Salesin, D. H., Cook, R. L. (1987). Rendering antialiased shadows with depth maps. *ACM SIGGRAPH Computer Graphics* 21(4), 283–291. doi:10.1145/37402.37435
- **Model:** filter the result of the depth comparisons, not the depths, so a shadow's edge is a share of lit samples.
- **Used in:** `@game/src/shadow/fn/sunlit.ts:15` (the comparison sampler's linear filter over four texels).

### Dimitrov 2007: cascaded shadow maps
Dimitrov, R. (2007). *Cascaded Shadow Maps*. NVIDIA Corporation, August 2007. https://developer.download.nvidia.com/SDK/10.5/opengl/src/cascaded_shadow_maps/doc/cascaded_shadow_maps.pdf
- **Model:** several shadow maps of growing extent round the eye, the finest used where it reaches and the next beyond, blended over a band at the border.
- **Used in:** `@game/src/shadow/constant/cascades.ts:1` (four sun cascades, read in `@game/src/shadow/fn/sunlit.ts`); `@game/src/clouds/fn/cloudShadow.ts:11` (the near 16 km and far 96 km cloud maps of `@game/src/clouds/constant/shadow.ts`, drawn by `@game/src/clouds/service/CloudShadow.ts`).
- **Approximations:** the cascades are squares fixed by the levels of cubes, not splits of the view frustum; a coarser sun cascade is still read inside a finer one's square, moved to where the ray leaves it, so a ridge beyond the square casts its shadow in.

### Lysenko 2012: greedy meshing
Lysenko, M. (2012). Meshing in a Minecraft game. *0 FPS* (blog), 30 June 2012. https://0fps.net/2012/06/30/meshing-in-a-minecraft-game/
- **Model:** the exposed faces of a voxel slice cut into as few rectangles as a greedy sweep finds, row by row.
- **Used in:** `@engine/src/voxel/type/Mesh.hpp:23` (`mergeMask`), called by `@engine/src/voxel/fn/Mesh.cpp:10` and `@engine/src/horizon/fn/CubeChunk.cpp:215`.
- **Approximations:** a rectangle grows only along an axis its corner occlusion is constant on, so it is not always the largest the sweep could make.

### cgerikj: binary greedy meshing
cgerikj (2020–). *Binary Greedy Meshing* (v2), GitHub, MIT licence. https://github.com/cgerikj/binary-greedy-meshing (author's name not stated; first release year unverified, the repository dates from February 2020)
- **Model:** solid cells as 64-bit words, faces as a solid bit whose neighbour bit is clear (`solid & ~next`), whole rows tested or cleared a word at a time and set bits walked with a count of trailing zeros.
- **Used in:** `@engine/src/voxel/fn/Mesh.cpp:7` (`meshFaces`, `mergeSolids`). No code is taken; the faces still go through `mergeMask`, so the quads and their order are those of the cell-by-cell walk.
- **Checked by:** `@engine/test/Mesh.cpp` (`testMesh`): the same quads and collider boxes in the same order as a cell-by-cell walk over chunks of every kind of ground.

### NASA/GSFC SVS #4851 (Wright 2020) & ESA/Gaia/DPAC: Deep Star Maps 2020 Milky Way (`milkyway_2020_gal`)
Wright, E. / NASA Goddard Space Flight Center Scientific Visualization Studio (2020). *Deep Star Maps 2020* (SVS #4851, Galactic-coordinate Milky Way integrated from 1.7 billion ESA Gaia DR2 stars with bright foreground Hipparcos/Tycho stars omitted so zero camera diffraction spikes or baked bright star blobs compete with our real 3D Yale BSC5 catalogue). Public domain (Credit: NASA/GSFC SVS & ESA/Gaia/DPAC). https://svs.gsfc.nasa.gov/4851/
- **Data:** 8192 × 4096 WebP (`milkyway.webp`, 4×4 linear-light Lanczos supersampled from the 32,768 × 16,384 Galactic equirectangular master), transformed from J2000 equatorial to Galactic coordinates via the exact IAU 1958 / Hipparcos rotation matrix so dust rifts, the Sagittarius bulge, and Magellanic Clouds align with the 9,096 Yale BSC5 stars.
- **Used in:** `@game/src/sky/asset/milkyway.webp`, `@game/src/sky/fn/radiance.ts`, `@game/src/map/fn/globeShader.ts`.

### NASA/GSFC SVS #4720 (Wright 2019) & LROC: CGI Moon Kit albedo
Wright, E. (2019). *CGI Moon Kit* (SVS #4720, LROC WAC global colour mosaic). NASA Goddard Space Flight Center Scientific Visualization Studio / Lunar Reconnaissance Orbiter Camera.
- **Data:** global lunar surface reflectance (`moon.jpg`), shaded in 3D with Lommel–Seeliger lunar regolith reflectance, Earthshine, and S2 penumbral/umbral eclipses.
- **Used in:** `@game/src/sky/asset/moon.jpg`, `@game/src/sky/service/MoonMesh.ts`.

### Jimenez 2014: Interleaved Gradient Noise & Vogel-disk PCF
Jimenez, J. (2014). *Next Generation Post Processing in Call of Duty: Advanced Warfare*. ACM SIGGRAPH 2014 Advances in Real-Time Rendering course.
- **Model:** per-pixel Interleaved Gradient Noise (IGN) rotating a tiered 8/4/1/1-tap Vogel-disk PCF shadow filter (`sunlit.ts`) and GTAO/SSGI horizon slices (`gtaoSsgi.ts`).
- **Used in:** `@game/src/shadow/fn/sunlit.ts`, `@game/src/sky/fn/gtaoSsgi.ts`.

### Jimenez et al. 2016 & Mayaux 2018: Ground-Truth Ambient Occlusion (GTAO), Multi-Bounce AO & Horizon-Based SSGI
Jimenez, J., Wu, X., Pesce, A., Jarabo, A. (2016). *Practical Real-Time Strategies for Accurate Indirect Occlusion*. ACM SIGGRAPH 2016 Physically Based Shading in Theory and Practice course.

Mayaux, B. (2018). *Horizon-Based Indirect Lighting (HBIL)*.
- **Model:** half-resolution analytic cosine-weighted horizon occlusion integral (GTAO) from reversed Float32 depth, cubic multi-bounce AO albedo compensation, and 1-bounce screen-space indirect radiance integrated over the same horizon rays, denoised with a depth-aware cross-bilateral filter.
- **Used in:** `@game/src/sky/fn/gtaoSsgi.ts`, `@game/src/clouds/service/CloudPass.ts`.

### Spencer et al. 1995 & Stiles–Holladay: ocular veiling glare and ciliary corona
Spencer, G., Shirley, P., Zimmerman, K., Greenberg, D. P. (1995). Physically-based glare effects for digital images. *Proceedings of SIGGRAPH 95*, ACM, 325–334. doi:10.1145/218380.218466
- **Model:** ocular veiling luminance and fine radial ciliary corona gated by 9-tap Gaussian Vogel-disk MSAA depth-buffer solar disc visibility and paired with asymmetric physiological iris exposure adaptation.
- **Used in:** `@game/src/sky/fn/solarGlare.ts`, `@game/src/clouds/service/CloudPass.ts`, `@game/src/sky/service/Daylight.ts`, `@game/src/scene/service/CubeScene.ts`.

### Gerstner 1802, Pierson & Moskowitz 1964, Cox & Munk 1954, Bruneton et al. 2010, Green 1837 & McCowan 1894: legacy ocean and lake rendering
Gerstner, F. J. (1802). *Theorie der Wellen*. Abhandlungen der Königlichen Böhmischen Gesellschaft der Wissenschaften.
Pierson, W. J., Moskowitz, L. (1964). A proposed spectral form for fully developed wind seas based on the similarity theory of S. A. Kitaigorodskii. *Journal of Geophysical Research* 69(24), 5181–5190.
Bruneton, E., Neyret, F., Holzschuch, N. (2010). Real-time Realistic Ocean Lighting using Seamless Transitions from Geometry to BRDF. *Computer Graphics Forum (Eurographics)* 29(2), 487–496.
- **Model:** 6-train directional Gerstner trochoidal wave spectrum driven by S2 local wind, lunar spring-neap tides (`Tide.cpp`), and inverse-barometer storm surge; depth-limited shoaling/breaking (Green's law & McCowan $H/d \le 0.78$); radial dispersive impulses for splashes/landslides/earthquakes/volcanoes; coastal voxel swash with porous infiltration & aerodynamic evaporation; concentric raindrop impact ripples; anisotropic pixel-footprint Nyquist normal filtering & Cox–Munk microfacet roughness transition; per-pixel 3D near-plane waterline meniscus + underwater volumetric optics; and universal cellular Voronoi aerated whitewater foam across oceans, lakes, rivers, and vertical cascades.
- **Used in:** `@engine/src/water/fn/VoxelWaveField.cpp` (McCowan 1894 3D plunging breaking crests); legacy `@game/src/water/fn/waveSurface.ts`, `@game/src/water/service/WaveField.ts`, `@game/src/water/fn/waterFoam.ts`, `@game/src/water/fn/sheetSurface.ts`, `@game/src/water/fn/voxelWaterSurface.ts`, `@game/src/water/fn/underwater.ts`.

Bruneton et al.'s transition from resolved geometry to unresolved roughness also informs the current water shader. A pixel-footprint filter fades slopes and a scalar broadens the sun and moon reflection lobe in `@render/shader/common/WaterWaves.slang`.

### Wrenninge 2013, Schneider 2015 & Hillaire 2016: physically-based volumetric clouds
Wrenninge, M. (2013). *Art-Directable Volumetric Cloud Lighting (Oz: The Great and Powerful)*. Sony Pictures Imageworks / SIGGRAPH Course.
Schneider, A., Vos, N. (2015). *The Real-Time Volumetric Cloudscapes of Horizon: Zero Dawn*. ACM SIGGRAPH 2015 Advances in Real-Time Rendering course.
Hillaire, S. (2016). *Physically Based Sky, Atmosphere and Cloud Rendering in Frostbite*. ACM SIGGRAPH 2016.
- **Model:** 3-band WMO Earth-curved spherical volumetric cloud march with 4-octave Oz multi-scattering, Schneider Beer–Powder dark-edge sculpting, dual-lobe Mie silver-lining phase function, altitude-dependent twilight/Earth-shadow solar transmittance, moonlit silver linings, polar aurora underglow, single-band local shadow + 2D upper-band cast shadow, and IGN temporal reprojection.
- **Used in:** `@game/src/clouds/fn/marchNode.ts`, `@game/src/clouds/constant/density.ts`, `@game/src/clouds/service/CloudPass.ts`, `@game/src/clouds/service/CloudShadow.ts`.

### Möller and Trumbore 1997: ray-triangle intersection
Möller, T., Trumbore, B. (1997). Fast, minimum storage ray-triangle intersection. *Journal of Graphics Tools* 2(1), 21–28. doi:10.1080/10867651.1997.10487468
- **Model:** direct barycentric ray-triangle intersection against the displaced 3D globe icosahedral relief mesh for exact picking and screen-to-globe cursor/teleport alignment.
- **Used in:** `@game/src/map/fn/globeLookup.ts` (DREV-033).

### Lekner and Dorf 1988: darkening of wet porous surfaces
Lekner, J., Dorf, M. C. (1988). Why some things are darker when wet. *Applied Optics* 27(7), 1278–1280. doi:10.1364/AO.27.001278
- **Model:** internal total reflection inside thin liquid pore films increases optical path absorption and darkens wet granular sand, soil, and mud albedos proportionally to porosity and pore moisture saturation, paired with water-film Fresnel specular sheen.
- **Used in:** `@render/shader/terrain/Cube.frag.slang`.

### Mobley 1994: ocean radiative transfer and wave-crest subsurface scattering
Mobley, C. D. (1994). *Light and Water: Radiative Transfer in Natural Waters*. Academic Press, San Diego, 592 pp. ISBN 0-12-502750-8.
- **Model:** slope-dependent downwelling radiance transmission, wave-trough sky-view darkening, and forward subsurface scattering through elevated ocean wave crests so basin swells remain optically readable at steep viewing angles where surface Fresnel reflectance is small.
- **Used in:** `@render/shader/water/Water.frag.slang`.

### Losasso and Hoppe 2004: geometry clipmaps for concentric distant terrain LOD
Losasso, F., Hoppe, H. (2004). Geometry clipmaps: terrain rendering using nested regular grids. *ACM Transactions on Graphics (SIGGRAPH 2004)* 23(3), 769–776. doi:10.1145/1015706.1015799
- **Model:** nested power-of-2 concentric regular grid rings centered on the viewer, stepping outward from the local voxel cutout to the planetary horizon with T-junction-free 2:1 ring stitching and downward seam skirts; every vertex elevation and material is sampled strictly from authoritative simulation state (`planet::samplePlanetTerrain`) with exact ECEF spherical curvature projection and paired with Koschmieder/Rayleigh–Mie aerial perspective haze (`Atmosphere.airFade`) and Schlick (1994) water Fresnel reflection.
- **Used in:** `@engine/src/terrain/type/HorizonMesh.hpp`, `@engine/src/terrain/fn/BuildHorizonMesh.cpp`, `@render/src/horizon/service/HorizonTerrainRenderer.cpp`, `@render/shader/terrain/HorizonTerrain.vert.slang`, `@render/shader/terrain/HorizonTerrain.frag.slang`.
