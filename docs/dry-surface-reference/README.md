# Dry-surface planetary reference

Open [index.html](index.html) **from a local checkout** for the offline gallery and side-by-side local screenshot comparator. On GitHub, browse the 14 visually verified spacecraft plates below and the machine-readable [metrics.csv](metrics.csv).

**Scope.** This atlas documents **dry rocky planetary surfaces** shaped exclusively by tectonics, hypervelocity cratering, dry granular mass wasting, and silicate/basaltic volcanism—with **zero liquid water, oceans, fluvial networks, or vegetation**. It complements the [Earth reference atlas](../earth-reference/README.md) so terrain inspections on airless or dry worlds are grounded in genuine spacecraft observations rather than terrestrial fluvial intuition.

> [!NOTE]
> **Qualitative visual & physical sanity reference only.** Keep these plates and altimetry ranges strictly out of simulation inputs, calibration targets, and hard pass/fail curves. A visual or morphometric mismatch raises an investigative question; any physics change requires independent evidence under [Numerical findings](../architecture.md#numerical-findings).

## Why scale matters: regional macro slope vs. local scarp slope

A common mistake when evaluating planetary terrain is expecting local cliff angles to appear on a coarse global mesh (e.g., 50–100 km grid spacing). On real dry worlds, **regional macro slopes over 50–100 km baselines are almost always gentle (1°–8°)**, whereas **local fault scarps, crater walls, and dry talus aprons over 100 m – 2 km baselines are steep (15°–35°, with cohesive bedrock ledges >35°)**:

| Regime | Local plates | Bodies | Regional macro slope (50–100 km) | Local scarp / wall slope (0.1–2 km) | Key quantitative baselines |
| --- | --- | --- | --- | --- | --- |
| [1. Compressional thrust scarps](#1-compressional-thrust-scarps) | [Discovery Rupes](scarps/mercury-discovery-rupes.jpg) · [Carnegie Rupes](scarps/mercury-carnegie-rupes.jpg) | Mercury | **1°–4°** (broad hanging-wall backslope) | **10°–25°** scarp face (fault dip 25°–35°) | 250–1,000 km length, 1–3+ km relief; ~7 km planetary radial contraction ([Byrne et al. 2014](#primary-literature-and-spacecraft-plate-credits)) |
| [2. Extensional rifts & dry mass wasting](#2-extensional-rifts-and-dry-mass-wasting) | [Coprates Chasma](rifts/mars-coprates-chasma.jpg) · [Cerberus Fossae](rifts/mars-cerberus-fossae-talus.jpg) | Mars | **<1°–10°** (plateau to canyon half-width) | **15°–35°** walls; **>35°** upper cliffs; **30°–34°** dry talus | 0.5–100 km width, 0.3–11 km depth; dry repose 30°–34° independent of gravity ([Smith et al. 2001](#primary-literature-and-spacecraft-plate-credits); [Atwood-Stone & McEwen 2013](#primary-literature-and-spacecraft-plate-credits)) |
| [3. Dry compressional orogens & tesserae](#3-dry-compressional-orogens-and-tesserae) | [Maxwell Montes](orogens/venus-maxwell-montes.jpg) · [Ovda Regio](orogens/venus-ovda-regio-tessera.jpg) | Venus | **1°–8°** (broad massif & plateau flanks) | **8°–20°** fold ridges; locally **>30°** SW escarpment | 700–2,250 km plateaus, 4–11 km relief without fluvial incision ([Ford & Pettengill 1992](#primary-literature-and-spacecraft-plate-credits); [Hansen & Willis 1998](#primary-literature-and-spacecraft-plate-credits)) |
| [4. Simple vs. complex impact craters](#4-simple-vs-complex-impact-craters) | [Linné](craters/moon-linne-simple.jpg) · [Tycho](craters/moon-tycho-complex.jpg) · [Ada](craters/mars-ada-crater-hirise.jpg) | Moon, Mars | **2°–7°** (large complex rim-to-floor mean) | **25°–35°** inner walls & slump terrace scarps | Simple `d/D ≈ 0.20` (`d = 0.196 D^1.010` km); complex `d = 1.044 D^0.301` km; `D_t ≈ 15 km` (Moon) vs. `6.9 km` (Mars, `∝ 1/g`) ([Pike 1977](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6); [Robbins & Hynek 2012](#primary-literature-and-spacecraft-plate-credits)) |
| [5. Oblique & grazing impact craters](#5-oblique-and-grazing-impact-craters) | [Messier doublet](oblique-craters/moon-messier-doublet.jpg) · [Orcus Patera](oblique-craters/mars-orcus-patera.jpg) | Moon, Mars | **<1°–5°** (basin-scale cross-section) | **10°–32°** inner walls & rim scarps | Only ~5% elliptical (onset <~10°–12° impact angle); typical max **1.2–2.5:1**, extreme upper bound **~2.7:1** ([Bottke et al. 2000](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6); [Herrick & Forsberg-Taylor 2003](#primary-literature-and-spacecraft-plate-credits)) |
| [6. Dry basaltic & silicate volcanism](#6-dry-basaltic-and-silicate-volcanism) | [Olympus Mons](volcanism/mars-olympus-mons.jpg) · [Rima Hadley](volcanism/moon-hadley-rille.jpg) · [Tvashtar Paterae](volcanism/io-tvashtar-paterae.jpg) | Mars, Moon, Io | **<1°–5.2°** (shield flanks & lava plains) | **15°–30°** basal scarp & rille walls; **25°–45°+** patera scarps | Olympus Mons 21.2 km above MOLA datum / 21.9 km above plains, 6–8 km scarp ([Plescia 2004](#primary-literature-and-spacecraft-plate-credits)); Hadley Rille 135 km × 1.2–1.5 km × 300–400 m ([Hurwitz et al. 2013](#primary-literature-and-spacecraft-plate-credits)) |

---

## 1. Compressional thrust scarps

Global cooling and interior contraction on a stagnant-lid or single-plate planet shorten the brittle lithosphere along surface-breaking thrust faults called **lobate scarps**. On Mercury, a global MESSENGER survey of ~6,000 contractional landforms implies up to ~7 km of planetary radial contraction, with individual thrust systems reaching 820–1,000 km length and >3 km vertical relief at Enterprise Rupes ([Byrne et al. 2014](#primary-literature-and-spacecraft-plate-credits)).

| Discovery Rupes · [full plate](scarps/mercury-discovery-rupes.jpg) | Carnegie Rupes · [full plate](scarps/mercury-carnegie-rupes.jpg) |
| --- | --- |
| ![Discovery Rupes lobate thrust scarp cutting Rameau crater on Mercury](scarps/mercury-discovery-rupes.jpg) | ![Carnegie Rupes lobate thrust scarp cutting Duccio crater on Mercury](scarps/mercury-carnegie-rupes.jpg) |
| **Catalog ID:** [`PIA17739`](https://science.nasa.gov/photojournal/deformation-discovery/) · **Instrument:** MESSENGER MDIS NAC · **Acquired:** 2013-09-23 (MET 22261149, ID 4875898) · **Center:** 55.0°S, 322.2°E · **Scale:** 246 m/px, ~260 km top-to-bottom FOV · **Geometry:** incidence 66.87°, emission 39.74°, North top-left · **Credit:** NASA/JHU APL/CIW (Public Domain). | **Catalog ID:** [`PIA19279`](https://science.nasa.gov/photojournal/carnegie-cuts-a-crater/) · **Instrument:** MESSENGER MDIS mosaic · **Center:** 57.6°N, 306.2°E · **Scale:** 250 m/px; Duccio crater ~133 km diameter · **Relief:** SW-facing thrust wall nearly 2 km high · **Credit:** NASA/JHU APL/CIW (Public Domain). |

- **What to look for:**
  - **Asymmetric cross-section:** A relatively steep local foreland scarp face (~10°–25° over 1–2 km) paired with a broad, gently dipping hanging-wall backslope (~1°–3° over 50–100 km) that grades smoothly back into the regional plains.
  - **Lobate, segmented planform:** Arcuate curves and en-echelon relays following crustal heterogeneity and deflecting modestly across crater rims rather than forming ruler-straight cuts.
  - **Continuous cross-cutting offset:** Both Discovery Rupes (~650 km total; ~400 km prominent segment, 1.3–2.0 km relief, fault dip 30°–35° penetrating ~35–40 km into brittle crust; [Watters et al. 2002](#primary-literature-and-spacecraft-plate-credits)) and Carnegie Rupes (~267 km long, ~2 km high wall) deform and shorten older crater floors and rims (Rameau and 133 km Duccio) continuously without tearing open bottomless chasms.
- **Common misreadings & imaging caveats:**
  - Low solar elevation (`incidence 66.87°` in `PIA17739`) casts long dark shadows that make ~15°–25° scarp faces look near-vertical. Measure slope from elevation profiles rather than shadow darkness alone.
  - Lobate thrust scarps are *compressional* monoclines; their raised hanging wall does not require an opposing symmetrical trough of equal depth.

---

## 2. Extensional rifts and dry mass wasting

Lithospheric extension fractures competent crust into stepped normal-fault horsts, grabens, and deep canyon troughs. Without rivers to haul debris away, canyon walls retreat strictly by **cohesive bedrock fracturing**, **rockfall**, and **dry granular mass wasting** whose talus aprons settle at the cohesionless Coulomb angle of repose (30°–34° on Mars at 0.38 g, matching Earth's 30°–35°; [Atwood-Stone & McEwen 2013](#primary-literature-and-spacecraft-plate-credits)).

| Coprates Chasma & Catena · [full plate](rifts/mars-coprates-chasma.jpg) | Cerberus Fossae dry mass wasting · [full plate](rifts/mars-cerberus-fossae-talus.jpg) |
| --- | --- |
| ![Mars Express HRSC perspective view of Coprates Chasma and Coprates Catena](rifts/mars-coprates-chasma.jpg) | ![MRO HiRISE view of fractured bedrock boulders and dry slope streaks in Cerberus Fossae](rifts/mars-cerberus-fossae-talus.jpg) |
| **Catalog ID:** [`ESA218399`](https://www.esa.int/spaceinimages/Images/2005/06/Perspective_view_of_Coprates_Chasma_and_Catena_-_looking_north) · **Instrument:** Mars Express HRSC Orbit 449 · **Acquired:** 2004-05-28 · **Center:** ~13.5°S, 300°E, looking north · **Ground scale:** ~48 m/px · **Dimensions:** main trough 60–100 km wide, 8–9 km deep (up to ~11 km locally) · **Credit:** ESA/DLR/FU Berlin (G. Neukum) (CC BY-SA 3.0 IGO). | **Catalog ID:** [`PIA23182`](https://science.nasa.gov/photojournal/landslides-in-cerberus-fossae/) · **Instrument:** MRO HiRISE · **Scale:** map-projected 25 cm/px (orig. 28.1 cm/px, resolves ~84 cm boulders) · **Orientation:** North up · **Setting:** steep extensional normal-fault trough cutting volcanic plains east of Elysium Mons · **Credit:** NASA/JPL-Caltech/Univ. of Arizona (Public Domain). |

- **What to look for:**
  - **Two-zone wall profile:** Upper walls expose fractured competent bedrock cliffs (>35° locally, dissected into triangular faceted **spur-and-gully** chutes), transitioning downward into smoother, straight-to-slightly-concave basal **talus aprons** near 28°–35° ([Smith et al. 2001](#primary-literature-and-spacecraft-plate-credits); [Peulvast et al. 2001](#primary-literature-and-spacecraft-plate-credits)). Across a 50–100 km regional baseline, the canyon-rim-to-floor drop is still only ~4°–10°.
  - **Stepped parallel grabens:** Coprates Catena runs parallel to the main Coprates Chasma rift as narrower fault-bounded collapse troughs and pit chains.
  - **Meter-scale rockfall decoupling:** In `PIA23182`, angular meter-scale boulders spall directly from an intact upper bedrock ledge and bounce/roll downslope, while finer regolith forms narrow dark granular slides along the same ~30° wall.
- **Common misreadings & imaging caveats:**
  - **Vertical exaggeration in DTM perspectives:** `ESA218399` is an oblique HRSC digital-terrain perspective rendering (HRSC perspectives routinely apply ~2–3× vertical stretch). True MOLA cross-sections of Valles Marineris walls average ~15°–35° locally; never visually calibrate terrain vertical scale from perspective flyover stills.
  - **Spur-and-gully chutes are not rivers:** Triangular bedrock spurs and straight talus chutes form by dry rockfall and structural jointing along steep normal-fault walls; they lack meandering floodplains, deltas, or branching dendritic drainage networks on the plateau above.
  - **HiRISE enhanced color is not water or ice:** The light-blue rock ledge and boulders in `PIA23182` are dust-free basaltic bedrock rendered in HiRISE's infrared–red–blue false-color stretch; the dark lines are fine-grained dry mass-wasting streaks (RSL/avalanches), not flowing liquid streams.

---

## 3. Dry compressional orogens and tesserae

On a hot, completely dry rocky planet (~735 K on Venus) with zero hydrological or glacial erosion, crustal shortening builds broad mountain belts and elevated **tessera** plateaus that preserve multiple overlapping generations of folds, thrust ridges, and late-stage extensional grabens without ever being carved into alpine V-shaped river valleys ([Ford & Pettengill 1992](#primary-literature-and-spacecraft-plate-credits); [Bindschadler et al. 1992](#primary-literature-and-spacecraft-plate-credits); [Hansen & Willis 1998](#primary-literature-and-spacecraft-plate-credits)).

| Maxwell Montes & Cleopatra · [full plate](orogens/venus-maxwell-montes.jpg) | Ovda Regio tessera plateau · [full plate](orogens/venus-ovda-regio-tessera.jpg) |
| --- | --- |
| ![Magellan SAR mosaic of Maxwell Montes and Cleopatra crater on Venus](orogens/venus-maxwell-montes.jpg) | ![Magellan SAR mosaic of Ovda Regio highland tessera on Venus](orogens/venus-ovda-regio-tessera.jpg) |
| **Catalog ID:** [`PIA00149`](https://science.nasa.gov/photojournal/venus-maxwell-montes-and-cleopatra-crater/) · **Instrument:** Magellan full-resolution SAR · **Center:** 65°N, 6°E · **Relief:** ~11 km above 6,051.8 km mean planetary radius · **Feature:** undeformed 100 km × 2.5 km deep double-ring Cleopatra crater with lava outflow channel on eastern flank · **Credit:** NASA/JPL (Public Domain). | **Catalog ID:** [`PIA00146`](https://science.nasa.gov/photojournal/venus-ovda-regio/) · **Instrument:** Magellan SAR mosaic · **Extent:** ~2,250 km E–W × 1,300 km N–S (8°N–12°S, 62°E–90°E) · **Scale:** 675 m/px (9× reduced) · **Relief:** highland plateau rising >4 km above surrounding plains · **Credit:** NASA/JPL (Public Domain). |

- **What to look for:**
  - **Gentle regional flanks, steep local fold belts:** Over 100–250 km regional profiles, even the 11 km-high Maxwell Montes massif averages only **~3°–8°** overall, while kilometer-scale western flank ridges reach **8°–20°** and steep southwestern escarpment segments locally exceed **30°** ([Ford & Pettengill 1992](#primary-literature-and-spacecraft-plate-credits)).
  - **Intersecting tectonic fabric ("tessera" / ribbon terrain):** In Ovda Regio, broad compressional folds (~1°–4° regional margin, ~10°–25° northern fold ridges) are cross-cut nearly orthogonally by closely spaced narrow troughs ("ribbons") and later long extensional grabens, with dark smooth lava flooding low interior depressions and calderas.
  - **Absence of dendritic fluvial incision:** Ridge crests remain structurally continuous across hundreds of kilometers rather than being breached by transverse river gorges.
- **Common misreadings & imaging caveats:**
  - **SAR backscatter is not sunlight or snow:** Magellan Synthetic Aperture Radar brightness encodes surface roughness, slope facing the radar beam, and dielectric permittivity. The brilliant white flanks on Maxwell Montes and southeastern Ovda Regio come from an altitude-dependent radar-reflective mineral/frost phase (such as pyrite or metallic condensates) stable over a narrow elevation-temperature band—*not* snow, ice, or high optical albedo. Notice the very highest crest of Maxwell Montes turns dark again above that stability band.
  - **Black vertical strips are missing orbits:** Narrow straight black gaps in `PIA00149` and `PIA00146` are Magellan SAR orbit data dropouts, not tectonic rifts or canyons.

---

## 4. Simple vs. complex impact craters

Hypervelocity impact craters follow tight, gravity-dependent morphometric scaling laws across rocky worlds ([Pike 1977](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6); [Melosh 1989](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6); [Robbins & Hynek 2012](#primary-literature-and-spacecraft-plate-credits)). Below the **simple-to-complex transition diameter** $D_t$ (~15 km on the Moon at $1.62\text{ m/s}^2$; ~6.9 km global average on Mars at $3.72\text{ m/s}^2$, scaling approximately as $1/g$), craters stay deep, circular bowls with $d/D \approx 0.20$. Above $D_t$, gravity-driven wall collapse and floor rebound flatten the interior into a much shallower terraced basin ($d \propto D^{0.301}$ on the Moon) with a broad central peak massif.

| Linné (simple, 2.22 km) · [full plate](craters/moon-linne-simple.jpg) | Tycho (complex, 85 km) · [full plate](craters/moon-tycho-complex.jpg) | Ada (layered target, ~2 km) · [full plate](craters/mars-ada-crater-hirise.jpg) |
| --- | --- | --- |
| ![LRO LROC NAC image of Linne fresh simple crater on the Moon](craters/moon-linne-simple.jpg) | ![LRO LROC WAC mosaic of Tycho fresh complex crater on the Moon](craters/moon-tycho-complex.jpg) | ![MRO HiRISE image of youthful Ada crater in Meridiani Planum, Mars](craters/mars-ada-crater-hirise.jpg) |
| **Catalog ID:** [LROC NAC `M1144722673LC/RE`](https://commons.wikimedia.org/wiki/File:Linne_(LRO)_1.png) · **Acquired:** 2014-01-18, alt. 131 km, Sun elev. 39.3°, North ~up · **Size:** $D = 2.22\text{ km}$, $d \approx 0.52\text{ km}$ ($d/D \approx 0.23$), mean wall slope ~33° · **Credit:** NASA/GSFC/ASU (Public Domain). | **Catalog ID:** [LROC WAC Mosaic (`Tycho_LRO.png`)](https://commons.wikimedia.org/wiki/File:Tycho_LRO.png) · **FOV:** 120 km wide · **Size:** $D = 85\text{ km}$, $d \approx 4.7\text{–}4.8\text{ km}$ ($d/D \approx 0.056$), central peak ~2 km high · **Credit:** NASA/GSFC/ASU (Public Domain). | **Catalog ID:** [`PIA09372` (`PSP_001348_1770`)](https://science.nasa.gov/photojournal/ada-crater-youthful-and-enigmatic/) · **Instrument:** MRO HiRISE · **Acquired:** 2006-11-09, 3.1°S, 356.8°E · **Scale:** 25 cm/px (orig. 26.6 cm/px), incidence 56° (Sun 34° W), North up · **Size:** $D \approx 2\text{ km}$ · **Credit:** NASA/JPL-Caltech/Univ. of Arizona (Public Domain). |

- **What to look for:**
  - **Simple crater (`Linné`, $D < D_t$):** Crisp uplifted circular rim ($h_{\text{rim}} \approx 0.036 D$), smooth ~30°–33° inner walls (LROC NAC 2 m stereo DEMs show a flattened inverted truncated cone, exponent $n \approx 1.4\text{–}1.5$, with 33° mean slope on a 4 m baseline; [Garvin et al. 2011](#primary-literature-and-spacecraft-plate-credits)), continuous bright hummocky ejecta apron fading radially, and **zero** central peak or slump terraces.
  - **Complex crater (`Tycho`, $D > D_t$):** Much lower depth-to-diameter ratio ($d/D \approx 0.056$ vs. $0.20$ for simple craters; mean rim-to-floor chord only ~5°–7° across 42 km radius, while individual slump terrace scarps stand at 25°–35°), scalloped polygonal rim crest, concentric stair-stepped wall slump terraces, broad flat floor flooded by rough impact-melt ponds, and a **broad, irregular, blocky central peak massif** (~2 km tall, wide base relative to height)—never a pointed rubbery cone.
  - **Target-layering modulation (`Ada`, ~2 km):** Even below Mars's global $D_t \approx 6.9\text{ km}$, an impact cutting across a vertical strength contrast in stratified bedrock produces an interior bench/ledge, scalloped rim rockfall, and a crisp radial hummocky ejecta blanket sweeping surface dust away.
- **Common misreadings & imaging caveats:**
  - Contrast stretching in `moon-linne-simple.jpg` brightens the fresh ejecta halo; ejecta albedo contrast fades rapidly with space weathering and dust mantling even while topographic rim relief survives.
  - Do not extrapolate simple $d/D \approx 0.20$ to large craters: an 85 km crater with $d/D = 0.20$ would be 17 km deep instead of Tycho's real 4.7–4.8 km.

---

## 5. Oblique and grazing impact craters

Because a hypervelocity impact transfers energy as a near-point shock explosion, **craters stay nearly circular across almost all impact angles** ([Gault & Wedekind 1978](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6)). Planetary surveys of the Moon, Mars, and Venus show that only **~5%** of impact craters are measurably elliptical, with elongation beginning only at shallow grazing angles **below ~10°–12°** from horizontal (butterfly "forbidden-zone" ejecta starts below ~15°) and typical maximum natural ellipticity peaking around **~2.2–2.5:1** ([Bottke et al. 2000](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6); [Herrick & Forsberg-Taylor 2003](#primary-literature-and-spacecraft-plate-credits); [Collins et al. 2011](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6)).

| Messier & Messier A doublet (nadir) · [full plate](oblique-craters/moon-messier-doublet.jpg) | Orcus Patera (extreme elongation bound) · [full plate](oblique-craters/mars-orcus-patera.jpg) |
| --- | --- |
| ![LRO LROC WAC nadir mosaic of Messier and Messier A oblique impact doublet and ejecta](oblique-craters/moon-messier-doublet.jpg) | ![Mars Express HRSC nadir mosaic of Orcus Patera elongated depression on Mars](oblique-craters/mars-orcus-patera.jpg) |
| **Catalog ID:** [LROC WAC Global Mosaic (JMARS)](https://commons.wikimedia.org/wiki/File:Messier_%26_Messier_A_with_ejecta_(LROC-WAC_global_mosaic).png) · **Acquired:** 2009–2011 · **FOV:** ~230 × 230 km, nadir, North up · **Setting:** Mare Fecunditatis · **Dimensions:** Messier ~11 × 9 km (planimetric aspect ~1.2–1.5:1) with ricochet companion Messier A · **Credit:** NASA/GSFC/ASU (Public Domain). | **Catalog ID:** [ESA Mars Express HRSC (2010-07-30)](https://www.esa.int/Science_Exploration/Space_Science/Mars_Express/Mars_s_mysterious_elongated_crater) · **Scale:** 100 km scale bar embedded; North to right · **Dimensions:** ~380 × 140 km (~2.7:1), floor ~0.5–1.0 km deep, rim up to ~1.8 km high · **Credit:** ESA/DLR/FU Berlin (G. Neukum) (CC BY-SA 3.0 IGO). |

- **What to look for:**
  - **Mild crater ellipticity, dramatic ejecta asymmetry (`Messier`):** Even for a textbook ultra-grazing ricochet impact, Messier's true planimetric rim aspect ratio is only ~1.2–1.5:1, while its **ejecta** screams oblique geometry—symmetric north–south "butterfly" wings perpendicular to the flight path and two razor-straight westward downrange rays from Messier A.
  - **Practical natural upper bound (`Schiller` & `Orcus Patera`):** Confirmed extreme grazing craters like lunar **Schiller** (179 × 71 km, ~2.5:1; [Bottke et al. 2000](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6)) and Martian **Orcus Patera** (380 × 140 km, ~2.7:1—whose origin is still debated between grazing impact and tectonic/volcanic modification, later sliced by grabens) sit near ~2.5–2.7:1.
- **Common misreadings & imaging caveats:**
  - **Oblique camera foreshortening illusion:** Famous Apollo 11 photographs of Messier (`AS11-42-6305`) were shot at a steep off-nadir camera angle that foreshortens the minor axis and makes Messier look like a ~3:1 cigar. Always check true nadir mosaics like `moon-messier-doublet.jpg` when evaluating planimetric crater aspect ratios.
  - **Avoid "bathtub" artifacts:** A dry planet covered in frequent 4:1–5:1 trough-shaped craters contradicts both laboratory oblique-impact physics and Solar System crater populations.

---

## 6. Dry basaltic and silicate volcanism

Low-viscosity mafic/silicate magmas build **vast, low-angle shield volcanoes**, incise **sinuous lava channels (rilles)** by thermal/mechanical erosion without a drop of water, and erupt across **collapse paterae and flood-basalt plains**. High-viscosity domes occur locally, but planetary-scale volcanic edifices on dry rocky worlds are dominated by gentle regional slopes paired with crisp collapse or basal scarps.

| Olympus Mons (shield, ~624 km) · [full plate](volcanism/mars-olympus-mons.jpg) | Rima Hadley (lava rille, ~135 km) · [full plate](volcanism/moon-hadley-rille.jpg) | Tvashtar Paterae (active silicate) · [full plate](volcanism/io-tvashtar-paterae.jpg) |
| --- | --- | --- |
| ![Viking Orbiter 1 digital color mosaic of Olympus Mons shield volcano on Mars](volcanism/mars-olympus-mons.jpg) | ![Apollo 15 Mapping Camera nadir photograph of Hadley Rille and Montes Apenninus](volcanism/moon-hadley-rille.jpg) | ![Galileo SSI false-color mosaic of active silicate lava eruption at Tvashtar Paterae, Io](volcanism/io-tvashtar-paterae.jpg) |
| **Catalog ID:** [`PIA00300`](https://science.nasa.gov/photojournal/olympus-mons/) · **Instrument:** Viking Orbiter 1 mosaic · **MOLA size:** ~600–624 km wide, **21.2 km** above datum / **21.9 km** above plains, flanks **4°–5.2°**, perimeter basal scarp 6–8 km (local slopes up to ~30°), caldera pit ~3 km deep ([Plescia 2004](#primary-literature-and-spacecraft-plate-credits)) · **Credit:** NASA/JPL/USGS (Public Domain). | **Catalog ID:** [`AS15-M-0414`](https://commons.wikimedia.org/wiki/File:Apollo_15_Hadley_Rille.jpg) · **Instrument:** Apollo 15 CSM *Endeavour* Mapping Camera, July 1971 · **Setting:** Palus Putredinis & Montes Apenninus · **Dimensions:** ~135 km long, 1.2–1.5 km wide, 300–400 m deep ([Hurwitz et al. 2013](#primary-literature-and-spacecraft-plate-credits)) · **Credit:** NASA (Public Domain). | **Catalog ID:** [`PIA02550`](https://science.nasa.gov/photojournal/ongoing-volcanic-eruption-at-tvashtar-catena-io/) · **Instrument:** Galileo SSI near-IR/clear/violet mosaic · **Acquired:** 2000-02-22 · **Center:** 60°N, 120°W · **FOV:** ~250 km across, North up, Sun from W · **Scale:** active cooling flow >60 km long, patera scarps 1–2 km ([Keszthelyi et al. 2001](#primary-literature-and-spacecraft-plate-credits)) · **Credit:** NASA/JPL/Univ. of Arizona (Public Domain). |

- **What to look for:**
  - **Low-angle shield + sharp collapse margins (`Olympus Mons`):** Flank gradients average only **4°–5.2°** across ~300 km radius—broad, low-profile aprons draped with overlapping radial lava lobes—terminating abruptly at a 6–8 km perimeter basal scarp (reaching local slopes up to ~30°) surrounded by grooved gravity-slide aureole lobes, and topped by overlapping nested collapse calderas (~60–80 km complex, ~3 km deep pit).
  - **Volcanic sinuosity without rivers (`Rima Hadley`):** Meandering basaltic lava channels maintain nearly constant width (~1.2–1.5 km) over >100 km with no tributary river network feeding them, incised cleanly into flat (<1°) mare plains beside steep shadowed highland massifs (Mons Hadley).
  - **Crisp caldera scarps & localized thermal glow (`Tvashtar Paterae`):** Flooded dark silicate lava floors sit flat inside sharp 1–2 km collapse walls; incandescent high-temperature magma appears only at active erupting fissures and advancing flow toes, surrounded by dark cooled crusts and pyroclastic fallout aprons.
- **Common misreadings & imaging caveats:**
  - **Outdated Viking vs. MOLA elevation:** The 1998 `PIA00300` caption states "27 kilometers high" from pre-MOLA Viking stereophotogrammetry. MOLA laser altimetry ([Plescia 2004](#primary-literature-and-spacecraft-plate-credits)) revised Olympus Mons to **21.2 km** above the MOLA datum (**21.9 km** above surrounding plains). Always use MOLA values from `metrics.csv`.
  - **False-color thermal IR glow:** Bright white, yellow, and orange patches in `PIA02550` combine two infrared channels to visualize incandescent silicate heat (`>1,500 K` at vents/flow toes); in optical daylight, cooled lava sheets and dark pyroclastic blankets have very low albedo.

---

## DeRivean terrain and physics evaluation checklist

When inspecting a dry-world DeRivean run (in orbital view, regional map, or surface camera), pair a local screenshot against these plates in [index.html](index.html) and verify the six sanity bounds below:

1. **Respect the macro-vs-local slope separation.**
   - Over **50–100 km regional baselines**, dry shields (4°–5.2°), thrust backslopes (1°–4°), and even 11 km high dry orogens like Maxwell Montes (3°–8°) remain gentle.
   - Steep slopes (**15°–35°**, and locally >35° on intact bedrock) belong at **0.1–2 km local scarp/wall scales**—not as jagged 45° spikes spanning 50 km global grid cells.
2. **Dry hillslopes obey the two-layer bedrock-plus-repose rule.**
   - Loose granular talus aprons and crater lower walls should equilibrate near **30°–35°** regardless of surface gravity ([Atwood-Stone & McEwen 2013](#primary-literature-and-spacecraft-plate-credits)).
   - Steeper slopes (>35°–60°) should occur only where cohesive intact bedrock ledges outcrop (upper rift walls, caldera scarps, fresh crater wall rock) and should shed talus aprons underneath—avoid giant multi-hundred-meter overhanging cliff teeth.
3. **Crater depth, terracing, and central peaks obey gravity-scaled transitions.**
   - Small fresh craters ($D < D_t$) should stay crisp circular bowls with $d/D \approx 0.18\text{–}0.23$ and **zero** central peak (`Linné`).
   - Large craters ($D > D_t$, where $D_t \propto 1/g$) must shallow dramatically ($d/D \approx 0.04\text{–}0.08$ at tens of km), developing scalloped terraced slump walls, flat melt/breccia floors, and **broad blocky central massifs** (`Tycho`)—never sharp rubbery central cones or 15 km-deep bowls.
4. **Oblique craters stay rare and moderately elliptical.**
   - Expect ~95% of craters to be circular. Grazing elliptical craters (~5%) should typically fall in **1.2–2.5:1** (with ~2.7:1 as an extreme upper bound like Orcus Patera) and display lateral butterfly ejecta / downrange asymmetry (`Messier`), rather than widespread **4:1–5:1** bathtub trenches.
5. **No accidental fluvial morphology on dry worlds.**
   - Dry canyons show stepped normal faults, triangular bedrock spurs, and straight talus chutes (`Coprates Chasma`); volcanic channels (`Rima Hadley`) have roughly uniform width and no dendritic tributary tree. Flag any branching river valleys, floodplains, oxbows, or alluvial deltas on a zero-water body as a terrain defect.
6. **Match viewing geometry and sensor modality before diagnosing a defect.**
   - Never compare an unexaggerated nadir simulation heightfield against a vertically stretched DTM perspective (`ESA218399`) or an oblique camera shot (Apollo 11 Messier).
   - Separate actual albedo/rock composition from radar backscatter (`PIA00149`, `PIA00146`), enhanced-color IR dust stretch (`PIA23182`), and thermal IR emission (`PIA02550`).

---

## Primary literature and spacecraft plate credits

### Primary planetary geology and altimetry literature

- **Byrne, P. K., Klimczak, C., Şengör, A. M. C., Solomon, S. C., Watters, T. R., & Hauck, S. A., II (2014).** [Mercury's global contraction much greater than earlier estimates](https://doi.org/10.1038/ngeo2097), *Nature Geoscience* 7, 301–307.
- **Watters, T. R., Schultz, R. A., Robinson, M. S., & Cook, A. C. (2002).** [The mechanical and thermal structure of Mercury's early lithosphere](https://doi.org/10.1029/2001GL014308), *Geophysical Research Letters* 29(11); and **Watters, T. R., Robinson, M. S., & Cook, A. C. (1998).** [Topography of lobate scarps on Mercury: New constraints on the planet's contraction](https://doi.org/10.1130/0091-7613(1998)026%3C0991:TOLSOM%3E2.3.CO;2), *Geology* 26(11), 991–994.
- **Smith, D. E., Zuber, M. T., Frey, H. V., et al. (2001).** [Mars Orbiter Laser Altimeter: Experiment summary after the first year of global mapping of Mars](https://doi.org/10.1029/2000JE001364), *Journal of Geophysical Research: Planets* 106(E10), 23689–23722.
- **Peulvast, J.-P., Mège, D., Chiciak, J., Costard, F., & Masson, P. L. (2001).** [Morphology, evolution and tectonics of Valles Marineris wallslopes (Mars)](https://doi.org/10.1016/S0169-555X(00)00085-4), *Geomorphology* 37(3–4), 329–352; and **Lucchitta, B. K., McEwen, A. S., Clow, G. D., Geissler, P. E., Singer, R. B., Schultz, R. A., & Squyres, S. W. (1992).** The canyon system on Mars, in *Mars* (eds. H. H. Kieffer, B. M. Jakosky, C. W. Snyder, & M. S. Matthews), University of Arizona Press, Tucson, pp. 453–492.
- **Atwood-Stone, C., & McEwen, A. S. (2013).** [Avalanche slope angles in low-gravity environments from active Martian sand dunes](https://doi.org/10.1002/grl.50586), *Geophysical Research Letters* 40(12), 2929–2934.
- **Ford, P. G., & Pettengill, G. H. (1992).** [Venus topography and kilometer-scale slopes](https://doi.org/10.1029/92JE01085), *Journal of Geophysical Research: Planets* 97(E8), 13103–13114.
- **Bindschadler, D. L., deCharon, A., Beratan, K. K., Smrekar, S. E., & Head, J. W. (1992).** [Magellan observations of Alpha Regio: Implications for formation of complex ridged terrains on Venus](https://doi.org/10.1029/92JE01332), *Journal of Geophysical Research: Planets* 97(E8), 13563–13577; and **Hansen, V. L., & Willis, J. J. (1998).** [Ribbon Terrain Formation, Southwestern Fortuna Tessera, Venus: Implications for Lithosphere Evolution](https://doi.org/10.1006/icar.1998.5897), *Icarus* 132(2), 321–343.
- **Garvin, J. B., Robinson, M. S., Frawley, J., Tran, T., Mazarico, E., & Neumann, G. (2011).** [Linne: Simple Lunar Mare Crater Geometry from LRO Observations](https://www.lpi.usra.edu/meetings/lpsc2011/pdf/2063.pdf), *42nd Lunar and Planetary Science Conference*, Abstract #2063.
- **Robbins, S. J., & Hynek, B. M. (2012).** [A new global database of Mars impact craters ≥1 km: 2. Global crater properties and regional variations of the simple-to-complex transition diameter](https://doi.org/10.1029/2011JE003967), *Journal of Geophysical Research: Planets* 117(E6), E06001 (companion database paper: [10.1029/2011JE003966](https://doi.org/10.1029/2011JE003966)).
- **Herrick, R. R., & Forsberg-Taylor, N. K. (2003).** [The shape and appearance of craters formed by oblique impact on the Moon and Venus](https://doi.org/10.1111/j.1945-5100.2003.tb00001.x), *Meteoritics & Planetary Science* 38(11), 1551–1578.
- **Plescia, J. B. (2004).** [Morphometric properties of Martian volcanoes](https://doi.org/10.1029/2002JE002031), *Journal of Geophysical Research: Planets* 109(E3), E03003.
- **Hurwitz, D. M., Head, J. W., & Hiesinger, H. (2013).** [Lunar sinuous rilles: Distribution, characteristics, and implications for their origin](https://doi.org/10.1016/j.pss.2012.10.019), *Planetary and Space Science* 79–80, 1–38.
- **McEwen, A. S., et al. (2000).** [Galileo at Io: Results from High-Resolution Imaging](https://doi.org/10.1126/science.288.5469.1193), *Science* 288(5469), 1193–1198; and **Keszthelyi, L., et al. (2001).** [Imaging of volcanic activity on Jupiter's moon Io by Galileo during the Galileo Europa Mission and the Galileo Millennium Mission](https://doi.org/10.1029/2000JE001383), *Journal of Geophysical Research: Planets* 106(E12), 33025–33052.
- Crater scaling and oblique-impact baselines also cite **Melosh (1989)**, **Pike (1977)**, **Gault & Wedekind (1978)**, **Bottke et al. (2000)**, and **Collins et al. (2011)**, already listed in [docs/credits.md](../credits.md#planetary-impact-cratering-and-dry-nonlinear-hillslope-geomorphology-v6).

### Spacecraft imagery archives and licenses

- **NASA / JHU APL / CIW (MESSENGER MDIS, Public Domain):** [`PIA17739`](https://science.nasa.gov/photojournal/deformation-discovery/) (`scarps/mercury-discovery-rupes.jpg`), [`PIA19279`](https://science.nasa.gov/photojournal/carnegie-cuts-a-crater/) (`scarps/mercury-carnegie-rupes.jpg`).
- **NASA / JPL-Caltech / Univ. of Arizona (MRO HiRISE, Public Domain):** [`PIA23182`](https://science.nasa.gov/photojournal/landslides-in-cerberus-fossae/) (`rifts/mars-cerberus-fossae-talus.jpg`), [`PIA09372` (`PSP_001348_1770`)](https://science.nasa.gov/photojournal/ada-crater-youthful-and-enigmatic/) (`craters/mars-ada-crater-hirise.jpg`).
- **NASA / JPL (Magellan SAR, Public Domain):** [`PIA00149`](https://science.nasa.gov/photojournal/venus-maxwell-montes-and-cleopatra-crater/) (`orogens/venus-maxwell-montes.jpg`), [`PIA00146`](https://science.nasa.gov/photojournal/venus-ovda-regio/) (`orogens/venus-ovda-regio-tessera.jpg`).
- **NASA / GSFC / ASU (LRO LROC, Public Domain):** [Tycho WAC mosaic](https://commons.wikimedia.org/wiki/File:Tycho_LRO.png) (`craters/moon-tycho-complex.jpg`), [Linné NAC `M1144722673LC/RE`](https://commons.wikimedia.org/wiki/File:Linne_(LRO)_1.png) (`craters/moon-linne-simple.jpg`), [Messier & Messier A WAC mosaic via JMARS](https://commons.wikimedia.org/wiki/File:Messier_%26_Messier_A_with_ejecta_(LROC-WAC_global_mosaic).png) (`oblique-craters/moon-messier-doublet.jpg`).
- **NASA / JPL / USGS (Viking Orbiter 1, Public Domain):** [`PIA00300`](https://science.nasa.gov/photojournal/olympus-mons/) (`volcanism/mars-olympus-mons.jpg`).
- **NASA (Apollo 15 CSM *Endeavour* Mapping Camera, Public Domain):** [`AS15-M-0414`](https://commons.wikimedia.org/wiki/File:Apollo_15_Hadley_Rille.jpg) (`volcanism/moon-hadley-rille.jpg`).
- **NASA / JPL / Univ. of Arizona (Galileo SSI, Public Domain):** [`PIA02550`](https://science.nasa.gov/photojournal/ongoing-volcanic-eruption-at-tvashtar-catena-io/) (`volcanism/io-tvashtar-paterae.jpg`).
- **ESA / DLR / FU Berlin (G. Neukum) (Mars Express HRSC, [CC BY-SA 3.0 IGO](https://creativecommons.org/licenses/by-sa/3.0/igo/)):** [`ESA218399`](https://www.esa.int/spaceinimages/Images/2005/06/Perspective_view_of_Coprates_Chasma_and_Catena_-_looking_north) (`rifts/mars-coprates-chasma.jpg`), [*Mars's mysterious elongated crater* (Orcus Patera, 2010-07-30)](https://www.esa.int/Science_Exploration/Space_Science/Mars_Express/Mars_s_mysterious_elongated_crater) (`oblique-craters/mars-orcus-patera.jpg`). Resized to ≤1600 px for offline documentation.

No image, CSV, or HTML file in `docs/dry-surface-reference/` is loaded by the game binary.
