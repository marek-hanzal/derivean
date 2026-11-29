# Credits: audio, acoustics and natural recordings

Part of [Credits](../credits.md). Records the acoustic models, real-time DSP algorithms, and CC0 natural field recordings embedded in [`@audio`](../../@audio). Static audio libraries (`libopus`, `libopusfile`, `libogg`, `SDL3`) are listed in [libraries](libraries.md).

## Physical acoustics and DSP methods

- **Cramer, O. (1993).** "The variation of the specific heat ratio and the speed of sound in air with temperature, pressure, humidity, and CO₂ concentration." *Journal of the Acoustical Society of America* 93(5), 2510–2516, doi:10.1121/1.405827.
  - **Model:** Ideal-gas temperature scaling of the speed of sound $c(T)$ with water-vapour mole-fraction humidity adjustment.
  - **Used in:** `@audio/src/physics/fn/Acoustics.hpp` (`speedOfSound`), `@audio/src/scene/fn/FrameToAcoustics.cpp` (`enqueuePhysicalThunder`).
  - **Checked by:** `testAcousticPhysics` in `@app/test/NativeTests.cpp`.
  - **Approximations:** Uses a linearized humidity factor (~+0.34 % at saturation near 20 °C) and omits CO₂ and pressure terms, which shift $c$ by less than 0.1 % in tropospheric conditions.

- **ISO 9613-1:1993.** *Acoustics — Attenuation of sound during propagation outdoors — Part 1: Calculation of the absorption of sound by the atmosphere.* International Organization for Standardization, Geneva (https://www.iso.org/standard/17426.html).
  - **Model:** Full O₂ and N₂ molecular relaxation frequencies ($f_{rO}, f_{rN}$), saturation vapour pressure (Annex B), and attenuation coefficient $\alpha(f)$ in dB/m as an exact function of temperature, relative humidity, and atmospheric pressure (`frame.weather.pressure`), solved by log-frequency bisection to the equivalent 2-pole low-pass cutoff.
  - **Used in:** `@audio/src/physics/fn/Acoustics.hpp` (`iso9613AlphaDbPerMeter`, `airAbsorptionCutoffHz`).
  - **Checked by:** `testAcousticPhysics` in `@app/test/NativeTests.cpp`.

- **Maekawa, Z. (1968).** "Noise reduction by screens." *Applied Acoustics* 1(3), 157–173, doi:10.1016/0003-682X(68)90020-0.
  - **Model:** Fresnel barrier diffraction attenuation $A(N) = 10\log_{10}(3 + 20N)$ with $N = 2\delta f / c$ from terrain excess path length $\delta$ over intervening coastal cliffs, ridges, and dunes — shadowing high surf foam while allowing low wave rumble to bend over the ridge.
  - **Used in:** `@engine/src/game/fn/Sky.cpp` (`oceanBarrierDelta`), `@audio/src/physics/fn/Acoustics.hpp` (`maekawaBarrierCutoffHz`, `maekawaBarrierGain`), `@audio/src/scene/fn/FrameToAcoustics.cpp`.
  - **Checked by:** `testAcousticPhysics`, `testAudioEngineSynthesis` in `@app/test/NativeTests.cpp`.

- **Delany, M. E., & Bazley, E. N. (1970).** "Acoustical properties of fibrous absorbent materials." *Applied Acoustics* 3(2), 105–116, doi:10.1016/0003-682X(70)90031-9.
  - **Model:** Porous surface acoustic absorption scaling from hard bare rock ($\alpha \approx 0.04$) through sand/soil ($\alpha \approx 0.34$) to deep fresh snowpack ($\alpha \approx 0.82$), governing canyon reflection decay/damping and the natural muffled quiet of snowy landscapes.
  - **Used in:** `@engine/src/game/fn/Sky.cpp` (`groundAbsorption`), `@audio/src/scene/fn/FrameToAcoustics.cpp`.
  - **Checked by:** `testSceneAcousticsAndSynthesis` in `@audio/test/AudioTests.cpp`, `testAudioEngineSynthesis` in `@app/test/NativeTests.cpp`.
  - **Approximations:** Uses a per-material broadband absorption table blended with live snowpack depth rather than evaluating full frequency-dependent complex flow-resistivity impedance per octave.

- **Brown, C. P., & Duda, R. O. (1998).** "A structural model for binaural sound synthesis." *IEEE Transactions on Speech and Audio Processing* 6(5), 476–488, doi:10.1109/89.709673; incorporating **Woodworth, R. S. (1938)**, *Experimental Psychology*, Henry Holt and Company, New York, pp. 520–523 (spherical-head Interaural Time Delay $\Delta t = (a/c)(\theta + \sin\theta)$).
  - **Model:** Analytical 1-pole/1-zero per-ear spherical head-shadowing IIR filter plus fractional-sample contralateral ITD delay line for spatial 3D localization of thunder, splashes, tornadoes, and coastal ocean surf.
  - **Used in:** `@audio/src/dsp/type/BinauralPanner.hpp`, `@audio/src/dsp/type/Voices.hpp`, `@audio/src/dsp/type/NoiseOsc.hpp`, `@audio/src/service/AudioEngine.cpp`.
  - **Checked by:** `testIso9613MaekawaAndBinaural` in `@audio/test/AudioTests.cpp`, `testAcousticPhysics` in `@app/test/NativeTests.cpp`.

- **Kaimal, J. C., Wyngaard, J. C., Izumi, Y., & Coté, O. R. (1972).** "Spectral characteristics of surface-layer turbulence." *Quarterly Journal of the Royal Meteorological Society* 98(417), 563–589, doi:10.1002/qj.49709841707.
  - **Model:** Atmospheric boundary-layer wind turbulence spectrum $S_u(f) \propto n / (1 + 33n)^{5/3}$ with nondimensional frequency $n = f z / U$, approximated via a 3-octave spectral cascade driven by real wind speed $U$ and height AGL $z$ to produce natural asymmetric gusts and quiet lulls.
  - **Used in:** `@audio/src/dsp/type/NoiseOsc.hpp` (`ProceduralAtmosphere::configureBlock`).
  - **Checked by:** `testSceneAcousticsAndSynthesis` in `@audio/test/AudioTests.cpp`.

- **Selfridge, R., Reiss, J. D., Avital, E. J., & Tang, X. (2018).** "Creating Real-Time Aeroacoustic Sound Effects Using Physically Informed Models." *Journal of the Audio Engineering Society* 66(7/8), 594–607, doi:10.17743/jaes.2018.0033.
  - **Model:** Strouhal vortex-shedding Aeolian tones ($f_{\text{shed}} = \mathrm{St}\cdot U_{\text{inst}} / d$, $\mathrm{St} \approx 0.20$) synthesized by dual high-Q resonant SVFs whose singing pitch tracks live gust velocity over canyon rims and cliffs.
  - **Used in:** `@audio/src/dsp/type/NoiseOsc.hpp` (`ProceduralAtmosphere`).
  - **Checked by:** `testSceneAcousticsAndSynthesis` in `@audio/test/AudioTests.cpp`.

- **Minnaert, M. (1933).** "XVI. On musical air-bubbles and the sounds of running water." *Philosophical Magazine* (Series 7) 16(104), 235–248, doi:10.1080/14786443309462277; and **van den Doel, K. (2005).** "Physically based models for liquid sounds." *ACM Transactions on Applied Perception* 2(4), 534–546, doi:10.1145/1101530.1101554.
  - **Model:** Stochastic ensemble of resonant air bubbles at $f_M(r) = \frac{1}{2\pi r}\sqrt{3\gamma P_0 / \rho} \approx 3.26/r_{\text{mm}}$ kHz with SI radius-dependent damping $d = 0.13/r + 0.0072/r^{3/2}$ and rising pitch chirp $f(t) = f_M(1 + \xi d t)$ for inland streams, overhang drips, breaking foam, and splash bursts.
  - **Used in:** `@audio/src/dsp/type/LiquidPhysics.hpp`, `@audio/src/service/AudioEngine.cpp`.
  - **Checked by:** `testIso9613MaekawaAndBinaural` and `testSceneAcousticsAndSynthesis` in `@audio/test/AudioTests.cpp`.

- **Nystuen, J. A. (1986).** "Rainfall measurements using underwater ambient noise." *Journal of the Acoustical Society of America* 79(4), 972–982, doi:10.1121/1.393695.
  - **Model:** Broad 14–15 kHz underwater micro-bubble spectral peak generated by raindrops striking the water surface overhead, scaling logarithmically with precipitation rate, fading with submersion depth, and attenuated under sea-cave overhangs.
  - **Used in:** `@audio/src/dsp/type/LiquidPhysics.hpp` (`renderUnderwaterRainAdd`), `@audio/src/scene/fn/FrameToAcoustics.cpp`.
  - **Checked by:** `testSceneAcousticsAndSynthesis` in `@audio/test/AudioTests.cpp`, `testAudioEngineSynthesis` in `@app/test/NativeTests.cpp`.

- **Few, A. A. (1969).** "Power spectrum of thunder." *Journal of Geophysical Research* 74(28), 6926–6934, doi:10.1029/JC074i028p06926; and **Ribner, H. S., & Roy, D. (1982).** "Acoustics of thunder: A quasilinear model for tortuous lightning." *Journal of the Acoustical Society of America* 72(6), 1911–1925, doi:10.1121/1.388621.
  - **Model:** Thunder propagates acoustically from the full length of a tortuous 3D lightning channel; each segment radiates a delayed shock wave arriving at $t_k = d_k / c(T, h)$ from its true 3D azimuth with distance-dependent ISO 9613-1 low-pass filtering, producing spatially traveling claps and prolonged upper-cloud rolling rumbles.
  - **Used in:** `@engine/src/game/fn/Sky.cpp` (authoritative 3D `LightningBolt` emission), `@audio/src/scene/fn/FrameToAcoustics.cpp` (`enqueuePhysicalThunder` — multi-segment 3D channel propagation).
  - **Checked by:** `testWave2TravelingThunderFoleyAndDunes` in `@audio/test/AudioTests.cpp`, `testAudioEngineSynthesis` in `@app/test/NativeTests.cpp`.

- **Douady, S., Manning, A., Hersen, P., Elbelrhiti, H., Protière, S., Daerr, A., & Kabbachi, B. (2006).** "The Song of the Dunes as a Self-Synchronized Instrument." *Physical Review Letters* 97(1), 018002, doi:10.1103/PhysRevLett.97.018002.
  - **Model:** Self-synchronized booming/singing acoustic shear emission ($f_{\text{dune}} \approx 0.4\sqrt{g / d_{\text{grain}}} \approx 86.5\text{ Hz}$ plus soft harmonics) generated when dry desert sand avalanches down a slipface, suppressed by ambient humidity or rainfall moisture bridges.
  - **Used in:** `@audio/src/dsp/type/GranularAcoustics.hpp`, `@audio/src/scene/fn/FrameToAcoustics.cpp`, `@audio/src/service/AudioEngine.cpp`.
  - **Checked by:** `testWave2TravelingThunderFoleyAndDunes` in `@audio/test/AudioTests.cpp`.

- **Bedard, A. J., Jr. (2005).** "Low-Frequency Atmospheric Acoustic Energy Associated with Vortices Produced by Thunderstorms." *Monthly Weather Review* 133(1), 241–263, doi:10.1175/MWR-2851.1.
  - **Model:** Tornado vortex fundamental acoustic pitch scales inversely with funnel radius (`tornadoRadius`) and rises as the vortex thins during rope-out dissipation (`tornadoRopeOut`), driving pitch/spectral shaping of the binaural `StormRumble` vortex core and ISO 9613-1 distance filtering.
  - **Used in:** `@audio/src/scene/fn/FrameToAcoustics.cpp`, `@audio/src/service/AudioEngine.cpp`.
  - **Checked by:** `testWave3ExtremeStormsFlightAndPolar` in `@audio/test/AudioTests.cpp`.

- **Laine, U. K. (2016).** "Auroral Acoustics project — a progress report with a new hypothesis." *Proceedings of the Baltic-Nordic Acoustic Meeting (BNAM 2016)*, Stockholm, Sweden (Aalto University, https://www.aalto.fi/en/news/northern-lights-make-sounds-at-a-height-of-70-metres).
  - **Model:** Temperature Inversion Layer (TIL) hypothesis: during intense geomagnetic aurora under calm, cold, clear night skies, electrical discharges ~70 m overhead produce faint, sparse high-frequency electrostatic micro-crackles.
  - **Used in:** `@audio/src/scene/fn/FrameToAcoustics.cpp`, `@audio/src/dsp/type/NoiseOsc.hpp`.
  - **Checked by:** `testWave3ExtremeStormsFlightAndPolar` in `@audio/test/AudioTests.cpp`.

- **Reiss, J. D., Tez, H. E., & Selfridge, R. (2021).** "A Comparative Perceptual Evaluation of Thunder Synthesis Techniques." *150th Audio Engineering Society (AES) Convention*, May 2021, https://aes.org/publications/elibrary/elibrary-page/?id=21101; and **Blanco, F., La Rocca, P., Petta, C., & Riggi, F. (2009).** "Modelling digital thunder." *European Journal of Physics* 30(1), 139–145, doi:10.1088/0143-0807/30/1/014.
  - **Model:** Empirical finding that purely procedural thunder synthesis falls short of real thunder recordings perceptually, motivating DeRivean's hybrid architecture: real isolated CC0 thunder recordings modulated by physical propagation delay, distance low-pass filtering, pitch variation, and channel-length layering.
  - **Used in:** `@audio/src/scene/fn/FrameToAcoustics.cpp`, `@audio/src/service/AudioEngine.cpp`.

- **Simper, A. (2013).** "Linear Trapezoidal Integrated State Variable Filter (SVF)." Cytomic Technical Paper, https://cytomic.com/files/dsp/SvfLinearTrapOptimised2.pdf.
  - **Model:** Unconditionally stable 2-pole linear trapezoidal SVF providing simultaneous LP/BP/HP outputs without instability during rapid real-time cutoff sweeps (e.g., submerging underwater or shifting distance filters).
  - **Used in:** `@audio/src/dsp/type/SvfFilter.hpp`.

- **Kellet, P. (1999).** "Pink noise filter (economy/accurate IIR approximation)." *MusicDSP Source Code Archive*, https://www.musicdsp.org/en/latest/Filters/76-pink-noise-filter.html.
  - **Model:** 7-pole IIR approximation of −3 dB/octave pink noise spectrum (±0.05 dB above 9.2 Hz at 44.1–48 kHz) used for zero-asset procedural wind, hurricane, and tornado vortex synthesis.
  - **Used in:** `@audio/src/dsp/type/NoiseOsc.hpp`.

- **Stautner, J., & Puckette, M. (1982).** "Designing multi-channel reverberators." *Computer Music Journal* 6(1), 52–65, doi:10.2307/3680358; and **Jot, J.-M., & Chaigne, A. (1991).** "Digital delay networks for designing artificial reverberators." *90th Audio Engineering Society (AES) Convention*, Preprint 3030, https://aes.org/publications/elibrary/elibrary-page/?id=5664.
  - **Model:** 4-line orthogonal Hadamard Feedback Delay Network (FDN) with prime delay lengths and per-line low-pass stone-absorption damping for rocky canyon wall reflections and cave/overhang reverberation.
  - **Used in:** `@audio/src/dsp/type/CanyonReverb.hpp`, `@audio/src/service/AudioEngine.cpp`.

## Embedded natural field recordings (CC0 / Public Domain)

All 47 embedded 48 kHz Ogg Opus clips under `@audio/assets/sfx/` originate from verified **CC0 / Public Domain** sources ([BigSoundBank](https://bigsoundbank.com/), [Freesound](https://freesound.org/) CC0, and [Wikimedia Commons](https://commons.wikimedia.org/) Public Domain) for commercial and non-commercial use, editing, and redistribution. Exact download URLs, raw master SHA-256 hashes, processing steps, and verified peak/RMS measurements are recorded in [`@audio/assets/manifest.json`](../../@audio/assets/manifest.json) and reproduced by [`@audio/tools/fetch_assets.py`](../../@audio/tools/fetch_assets.py).

| Embedded key | Source | Title | Author | Licence | Role |
| --- | --- | --- | --- | --- | --- |
| `sfx/thunder_01.opus` | BigSoundBank `s3113` | [Thunder #2](https://bigsoundbank.com/thunder-2-s3113.html) | Joseph Sardin & Axeline T. | CC0 | Close crisp thunderclap |
| `sfx/thunder_02.opus` | BigSoundBank `s3114` | [Thunder #3](https://bigsoundbank.com/thunder-3-s3114.html) | Joseph Sardin & Axeline T. | CC0 | Close-mid thunderclap |
| `sfx/thunder_03.opus` | BigSoundBank `s3179` | [Thunder #6](https://bigsoundbank.com/thunder-6-s3179.html) | Joseph Sardin & Axeline T. | CC0 | Mid-range thunderclap |
| `sfx/thunder_04.opus` | BigSoundBank `s3115` | [Thunder #4](https://bigsoundbank.com/thunder-4-s3115.html) | Joseph Sardin & Axeline T. | CC0 | Full rolling thunder |
| `sfx/thunder_05.opus` | BigSoundBank `s3116` | [Thunder #5](https://bigsoundbank.com/thunder-5-s3116.html) | Joseph Sardin & Axeline T. | CC0 | Long rolling thunder |
| `sfx/thunder_06.opus` | BigSoundBank `s2718` | [Thunder #1](https://bigsoundbank.com/thunder-s2718.html) | Joseph Sardin | CC0 | Deep rolling thunder |
| `sfx/thunder_07.opus` | BigSoundBank `s3182` | [Thunder #9](https://bigsoundbank.com/thunder-9-s3182.html) | Joseph Sardin & Axeline T. | CC0 | Extended distant rumble |
| `sfx/thunder_08.opus` | BigSoundBank `s3184` | [Thunder #11](https://bigsoundbank.com/thunder-11-s3184.html) | Joseph Sardin & Axeline T. | CC0 | Massive storm rumble |
| `sfx/rain_light.opus` | Wikimedia Commons | [Rain (1) — drizzle extract (22.0–43.5 s)](https://commons.wikimedia.org/wiki/File:Rain_(1).ogg) | ezwa | Public Domain | Ultra-smooth drop-impact-free open-air light drizzle |
| `sfx/rain_steady.opus` | Wikimedia Commons | [Rain (1) — steady extract (0.0–21.5 s)](https://commons.wikimedia.org/wiki/File:Rain_(1).ogg) | ezwa | Public Domain | Diffuse steady open-air rainfall |
| `sfx/rain_heavy.opus` | Freesound `812615` | [Heavy Rain Downpour](https://freesound.org/people/Alex_hears_things/sounds/812615/) | Alex_hears_things | CC0-1.0 | Heavy pouring open-air rainstorm downpour |
| `sfx/water_drops.opus` | BigSoundBank `s1384` | [Drops of water #1](https://bigsoundbank.com/drops-of-water-1-s1384.html) | Joseph Sardin | CC0 | Isolated cave / overhang dripping |
| `sfx/ocean_waves.opus` | BigSoundBank `s0698` | [Sea Waves](https://bigsoundbank.com/sea-waves-s0698.html) | Joseph Sardin | CC0 | Atlantic ocean surf bed |
| `sfx/ocean_beach.opus` | BigSoundBank `s0266` | [Sea: Waves](https://bigsoundbank.com/sea-waves-s0266.html) | DenisChardonnet | CC0 | Moderate rolling sea waves & distant sea roar |
| `sfx/ocean_cliff.opus` | BigSoundBank `s2570` | [Cliff #1](https://bigsoundbank.com/cliff-1-s2570.html) | Joseph Sardin | CC0 | Heavy storm surf crashing on cliffs |
| `sfx/underwater.opus` | BigSoundBank `s3430` | [Underwater](https://bigsoundbank.com/underwater-s3430.html) | Joseph Sardin & Axeline T. | CC0 | Hydrophone submerged water bed |
| `sfx/splash_big.opus` | BigSoundBank `s1519` | [Splash, Big #1](https://bigsoundbank.com/splash-big-1-s1519.html) | Joseph Sardin | CC0 | Heavy splash / wave impulse |
| `sfx/splash_small.opus` | BigSoundBank `s1529` | [Splash, Small #1](https://bigsoundbank.com/splash-small-1-s1529.html) | Joseph Sardin | CC0 | Light water splash |
| `sfx/stream.opus` | BigSoundBank `s2754` | [Mountain stream #1](https://bigsoundbank.com/mountain-stream-1-s2754.html) | Pierre Sibanarco | CC0 | Bird-free inland flowing stream |
| `sfx/wind_base.opus` | BigSoundBank `s0595` | [Wind](https://bigsoundbank.com/wind-s0595.html) | Joseph Sardin | CC0 | Clean base wind layer |
| `sfx/wind_whistle.opus` | BigSoundBank `s0155` | [Whistling of the Wind #2](https://bigsoundbank.com/whistling-of-the-wind-2-s0155.html) | Joseph Sardin | CC0 | Gale / hurricane / high-altitude howl |
| `sfx/step_rock_01..04.opus` | Freesound `813622` | [Footsteps - Stone, Rock, Concrete, Cement](https://freesound.org/people/SecureSubset/sounds/813622/) | SecureSubset | CC0-1.0 | 4 real footsteps on hard stone / rock |
| `sfx/step_dirt_01..04.opus` | Freesound `264469` | [Footsteps Dirt 01](https://freesound.org/people/aglinder/sounds/264469/) | aglinder | CC0-1.0 | 4 real footsteps on dirt / sand / gravel |
| `sfx/step_snow_01..04.opus` | Freesound `559459` | [Footsteps or Walking in Hard Crunchy Snow](https://freesound.org/people/mshahen/sounds/559459/) | mshahen | CC0-1.0 | 4 real crunchy snow footsteps |
| `sfx/dig_rock_01..03.opus` | Freesound `512243` | [Rock Smash](https://freesound.org/people/NeoSpica/sounds/512243/) | NeoSpica | CC0-1.0 | 3 real rock fracture / digging impacts |
| `sfx/dig_dirt_01..03.opus` | BigSoundBank `s1305` | [Dig With a Shovel](https://bigsoundbank.com/dig-with-a-shovel-s1305.html) | Joseph Sardin | CC0 | 3 real soil / sand / gravel digging impacts |
| `sfx/place_rock.opus` | BigSoundBank `s1022` | [Fall of Stone](https://bigsoundbank.com/fall-of-stone-s1022.html) | Joseph Sardin | CC0 | Real solid stone placement impact |
| `sfx/collapse_rock_01.opus` | Freesound `512243` | [Rock Smash](https://freesound.org/people/NeoSpica/sounds/512243/) | NeoSpica | CC0-1.0 | Heavy rock fracture & structural collapse (variant 1) |
| `sfx/collapse_rock_02.opus` | BigSoundBank `s1022` | [Fall of Stone](https://bigsoundbank.com/fall-of-stone-s1022.html) | Joseph Sardin | CC0 | Heavy falling rocks & debris collapse (variant 2) |
| `sfx/storm_rumble.opus` | Freesound `17785` | [Earth-01.wav](https://freesound.org/people/Halion/sounds/17785/) | Halion | CC0-1.0 | Deep sub-bass tornado vortex & hurricane eyewall surround rumble |
| `sfx/blizzard.opus` | Freesound `117136` | [Wind__Artic__Cold.wav](https://freesound.org/people/cobratronik/sounds/117136/) | cobratronik | CC0-1.0 | Arctic snowstorm & blowing spindrift blizzard wind |
| `sfx/ice_crack_01..03.opus` | Freesound `737896` | [Ice - Lake fractures](https://freesound.org/people/Vrymaa/sounds/737896/) | Vrymaa | CC0-1.0 | 3 deep glacier / frozen-lake thermal ice fractures |
