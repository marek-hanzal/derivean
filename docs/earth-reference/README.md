# Earth through time

Open [index.html](index.html) **from a local checkout** for the offline viewer. On GitHub, use the images and links below. The viewer compares any two samples, or one sample and a local game screenshot. Select **2:1 · DeRivean** for a flat map, or **Robinson** for a global overview. The grid is optional.

![Six reference maps from 1,800 Ma to today. Orange shapes show modelled continental blocks. Blue and green maps show water depth and land elevation.](overview.webp)

**Clock.** Ma is age before present. For the [DeRivean generation horizon](../../@simulation/src/planet-chronology/constant/PlanetGenerationTime.hpp), elapsed Myr = 4,568 − age in Ma. This aligns two timelines for inspection. It does not date the Moon-forming impact or imply the same initial conditions.

| Age before present | Elapsed Myr | What the reference supports |
| --- | ---: | --- |
| 4,568–1,800 Ma | 0–2,768 | [Early Earth](#early-earth) · scenarios, regional evidence and analogues. No continuous global shoreline reconstruction here. |
| 1,800–550 Ma | 2,768–4,018 | [Continental blocks](blocks/) · 26 frames every 50 Myr, plus 540, 250 and 0 Ma for comparison. Explore grouping and separation. |
| 540–0 Ma | 4,028–4,568 | [Relief](relief/) · 109 elevation and bathymetry grids at roughly 5 Myr intervals. Explore broad basins, shallow seas, lowlands and mountain belts. |

## Three useful comparisons

| Open these maps | Look for | Common misreading |
| --- | --- | --- |
| [1,800](blocks/1800Ma.webp) → [1,000](blocks/1000Ma.webp) → [600 Ma](blocks/0600Ma.webp) | Clustering, gaps and changes in relative positions. The left and right edges connect. | Polygon coverage changes with feature lifetimes and surviving evidence. Empty space gives no water depth. Internal seams need not be active faults. |
| [250](relief/0250.0Ma.webp) → [160](relief/0160.0Ma.webp) → [80 Ma](relief/0080.0Ma.webp) → [today](relief/0000.0Ma.webp) | Follow the breakup of Pangaea and the opening Atlantic. Look at connected basins, narrow gateways and broad shallow margins at the same scale. | Smoother ancient seafloors also reflect missing information. Do not infer the age of a process from the first frame that displays it. |
| Same time, different observable · [blocks](blocks/0000Ma.webp) and [relief](relief/0000.0Ma.webp) today, also [blocks](blocks/0540Ma.webp) and [relief](relief/0540.0Ma.webp) at 540 Ma | Continental material can be submerged. Compare gross patterns across the independent models. | A continental polygon supplies neither the coastline nor a complete tectonic plate. The two models can also place the same block differently. |

## Early Earth

[Gallery and credit lines](../credits.md#earth-reference-atlas) · Each picture below opens locally. The research figures linked by title open at the publisher.

| Context | Reference | What to compare |
| --- | --- | --- |
| Assembly and cooling | [Impact simulation](early/impact.png) · [Kīlauea lava lake](early/kilauea.jpg) | The first is one giant-impact scenario. The second is a modern photograph of cracks and spreading in a cooling surface. Its length and time scales are local. |
| Early impacts | [Artist's view](early/hadean.jpg) · Marchi et al. [Fig. 2](https://www.nature.com/articles/nature13539/figures/2) and [Extended Data Fig. 5](https://www.nature.com/articles/nature13539/figures/9) | Separate crater footprints, cumulative resurfacing by melt and the area still hot at exposure time. The four melt maps use the authors’ 4,500 Ma origin and cutoffs of 4,475, 4,450, 4,425 and 4,400 Ma. These correspond to **93, 118, 143 and 168 Myr** on the project clock. |
| Around 4,400 Ma | [Jack Hills zircon evidence](https://doi.org/10.1038/35051550) | An indirect constraint consistent with early liquid water and crustal processing. Neither global ocean coverage nor the shape of land follows from this grain. |
| Around 3,800 Ma | [Imagined shoreline](early/ancient.jpg) | Local coexistence of exposed volcanic rock and water. Colour, slope and extent are artistic choices. |
| Archean | [Pilbara today](early/pilbara.jpg) · [Singhbhum evidence](https://doi.org/10.1073/pnas.2105746118) · [Possible haze](early/haze.jpg) | The false-colour satellite view records present exposures. The Singhbhum study argues for regional emergence around 3,300–3,200 Ma. Atmospheric haze would change visibility from orbit. |
| Around 2,700–2,500 Ma | [Nance, Fig. 2D](early/supercontinents.jpg) | Kenorland is one proposed grouping. Its existence and geometry are uncertain. Compare panels A–C for later hypotheses at different scales. |

## How to compare a run

1. Save the commit, seed, elapsed Julian years, grid level, field, units and view. Capture a full north-up 2:1 rectangle without UI or a second hemisphere. Use the same camera centre, exposure and display range for successive shots. **Compare a screenshot** opens a local image in memory. It does not upload or register it.
2. Choose the observable first. With no simulated free water surface, use relative relief, basin connectivity and the ordering of highs and lows. Report sea coverage as unavailable. Where water exists, distinguish bed height relative to water level, actual wet area, exposed surface and composition. Use the physical fields for measurements.
3. Match spatial support before interpreting fine detail. A 1° grid spans about 111 km north–south on Earth and less east–west near the poles. Use area-weighted aggregates. A fine display grid, specular reflection or exposure change can all mislead.
4. Across seeds, compare broad distributions and connectivity. For example, count connected high regions at a stated level, wrap longitude, and report the fraction in the largest region. Recheck at another spatial resolution. Compare two snapshots of the same state to isolate rendering and LOD changes.
5. Keep these references out of simulation inputs, thresholds and pass/fail tests. A mismatch suggests a question. Any physics change needs independent evidence under [Numerical findings](../architecture.md#numerical-findings).

## Reading the numbers

[coverage.csv](coverage.csv) gives percentages of the whole sphere for each PALEOMAP source grid. We keep the original filenames and ages, including **390.5 and 385.2 Ma**. We classify the original elevation nodes in metres into four bins. The −200 m split is a display convention. Shallow water may occur away from continental shelves.

| Grid | Above 0 m | Exactly 0 m | −200 m to below 0 m | Below −200 m |
| --- | ---: | ---: | ---: | ---: |
| 540 Ma | 18.31% | 0.42% | 11.37% | 69.91% |
| 250 Ma | 28.70% | 1.13% | 6.85% | 63.32% |
| 0 Ma | 27.60% | 2.24% | 3.88% | 66.28% |

For the 0 Ma grid, changing the elevation test from `z > 0` to `z >= 0` moves the result from **27.60% to 29.84%**. Zero is ambiguous at this spacing. Both numbers describe classifications of one coarse grid. Neither measures today's actual dry area. The decimals allow a calculation check and imply no comparable geological precision.

Use the 181 × 361 source nodes, drop the duplicate +180° column, and give each remaining node at latitude φ the following fraction of the sphere. Clamp both bounds at the poles and evaluate trigonometric functions in degrees.

```text
weight = (sin(min(90°, φ + 0.5°)) − sin(max(−90°, φ − 0.5°))) / (2 × 360)
class percentage = 100 × sum(weight for nodes in class)
```

**Polar artefact.** In 98 of 109 source grids, values at exactly 90° S vary by longitude even though the row represents a single geographic point. At [320 Ma](relief/0320.0Ma.webp) the row spans −4,880 to +9,000 m. We preserve these inputs. Disregard local polar streaks and extrema when checking the renderer. The south polar half-cell band contributes only about 0.0019% of the sphere to the table.

The half-width polar caps count. The four percentages sum to 100% before rounding. Measuring pixels in either displayed projection would bias the answer.

## Data and rendering

All 138 WebP maps are 1440 × 720, north up, longitude −180° to +180° from left to right with pixel centres inset by 0.125°. The preview projects rows using linear interpolation between standard 5° Robinson parallels. Use the [credited originals](../credits.md#earth-reference-atlas) for numerical work.

- **Relief.** [EarthByte 1° netCDF archive](https://www.earthbyte.org/webdav/ftp/Data_Collections/Scotese_Wright_2018_PaleoDEM/Scotese_Wright_2018_Maps_1-88_1degX1deg_PaleoDEMS_nc.zip) · MD5 `77147998623ab039d86ff3e0b5e40344`, matching the [v2 deposit](https://doi.org/10.5281/zenodo.5460860). Read `z(lat,lon)`, interpolate bilinearly for display and apply directional shading. Dark blue is deep, turquoise is shallow, green indicates low elevation and ochre through cream marks higher terrain. Colours carry no information about vegetation or ice. Shading, interpolation and compression introduce no additional measurements.
- **Blocks.** GPlates model manager [Cao2024 configuration](https://portal.gplates.org/static/pmm/config/models_v2_gp.json) · [rotations](https://portal.gplates.org/static/pmm/cao2024/Rotations.zip) and [continental polygons](https://portal.gplates.org/static/pmm/cao2024/ContinentalPolygons.zip). Use both rotation files, reconstruct `shapes_continents.gpmlz` with pyGPlates 1.1.0 at each sample using anchor plate 0, split at the antimeridian and tessellate at 0.35°. Fill the resulting pieces in orange. Their validity intervals limit what can appear at any one time. The dark background is unclassified.
- **Attribution.** Both map series are adaptations under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) of Scotese & Wright (2018) and Cao et al. (2024). Keep the [source credits](../credits.md#earth-reference-atlas) with exported maps. The early gallery has its own credits. The game loads none of these files.
