# Verifying the playable planet

For the corrected four-shell S07 planet use the [motion measurements](motion-live.md),
[adaptive socket verification](planet-adaptive-checks.md) and
[archive restart checks](planet-restart.md). The release observations at the
end belong to the original static planet.

## Reproduce the socket measurements on macOS

Use a release build from one checkout. Run this study explicitly, outside the
fast suites. The [driver](../@app/test/planet/verify.py) uses Python 3 and
the macOS image tools. From the repository root run

```sh
mise run build
mise run test-engine
python3 -B @app/test/planet/verify.py --review --refined
```

The driver prints its new directory under `.out/planet/`. At each review
prompt open the named PNG before continuing. These stops cover the initial
screen and the first visible globe. Omit `--review` for unattended repeats,
which still open and decode each local image before checking its state.
Omit `--refined` to skip the longest initialization at 3200 volumes.

Once a window is wanted, pass that completed directory to the second run.
It opens a fresh game with `--mcp`, repeats only the seed 42 player path and
checks the selection against the headless measurements from the same binary.

```sh
python3 -B @app/test/planet/verify.py --review --window-from .out/planet/headless-REPLACE
```

The [session](../@app/test/planet/session.py) reuses the local socket test
client. It lists instances, verifies its child PID and private socket name,
discovers the [native tools](planet-control.md) and uses that connection
throughout. It counts only that child's windows. No input is injected.
The unavailable-world query runs before the first start. The worker may
publish step zero before any subsequent call or even before the start
acknowledgment is read.
The first visual call is `game_screenshot`. Original PNGs are copied before
the game's archive rotates or closes. The system `sips` utility decodes a
temporary bitmap for sampling. A separate process receives deliberately
unavailable SDL video and graphics drivers and never requests an image.

`build.json` identifies the machine platform, source revision and binary
SHA-256 digests. The default revision is the current checkout's HEAD.
When checking binaries copied from a known build, use `--revision <commit>`
and optionally `--binary <game>` and `--engine <engine-test>`. The revision
comes from the build operator. The driver hashes the actual files.

`visual/observations.jsonl` and `control/observations.jsonl` retain the
requests, changed state replies, rejections and wall times. Each
`engine-<seed>-<volumes>-<point>.json` contains a separate CPU reading.
Only a successful run writes
`results.json`. Startup ends when the first startup PNG is available.
The start-to-globe measurement runs from the seed command through the
first ordinary globe PNG, including state polling, view setup and capture.
Each `completionSeconds` value runs from a command to observation of the
paused boundary, including the socket round trip and up to one polling
interval of 20 ms plus scheduling delays. The client also records the
gap before sending a request, the round trip including JSON processing,
and the separate image copy and decode times. These timings include
work outside the physical calculation.
`wait4` reports each game's maximum resident set size in bytes on macOS.
The driver, decoder and CPU reference are separate processes.

## What the observations check

All runs use four radial shells and [mixing version 1](seeded-checks.md).
Compare [exact sample times](intervals.md#deep-time-and-day-time) within a
run by its identity and committed revision. The current driver uses
N = 14415511680000000. Steps 0, 2, 3, 5 and 6 occur at 0, 20, 30, 50 and
60 seconds. Earlier builds were tested at N = 8 before S10 motion.

- On 800 volumes, [the visual path](../@app/test/planet/views.py) starts at
  zero, advances by two, turns the camera to the far side and picks the
  viewport center. It selects a depth of 1,000,000 m. It measures the
  horizontal span between (0.39, 0.5) and (0.61, 0.5) in a pressure cut
  at 1.125× zoom, returns to unit zoom, then turns the cut by 0.36 rad.
  The change in length and angle checks the actual projection independently
  of camera metadata. Subtracting the two points cancels any translation
  during zoom. Query the enlarged frame's marker at the same normalized
  coordinates in all three views. It must keep its volume and pressure.
  Allow 64 binary64 units in the last place of the reference radius for
  [round-trip projection](planet-view.md). Follow this pressure reading
  on steps 2, 3 and 5. Replaying a consumed relative command must fail.
  An absolute request reaches 6. The XYZ site stays fixed while its
  containing geometry changes.
- For seeds 42 and 43 at steps 0 and 5, use the unlit S08 globe camera
  and an iron section through A at unit zoom. [A and B](seeded-display.md#geometry-and-point-queries)
  are opposite sites at (−2496000, 1872000, 2340000) m and its negative.
  Check both sites before and after the first cut. Compare point, depth,
  density, Fe, temperature and pressure against the same revision of the
  direct CPU run at step zero. Check the midpoint
  between the surface above A and the equal-volume sphere. It is empty
  with negative [height](surface-height.md) and no depth. A screen pick
  on the actual surface has zero depth and retains both crossings.
- Sample two pixel centers in the submitted viewport and query those
  exact rays. The [S08 scales](seeded-display.md#what-the-colors-measure)
  span 29.75–30.25 mass % Fe and 0–160 GPa. Predict colors from each
  containing volume. For emission use the [independent radiance integral](motion-live.md#independent-measurements)
  at its measured temperature. Allow one 8-bit step per channel.
  The seeds must differ by
  more than two steps somewhere in the sampled iron colors. Opaque face
  order and hidden emission also have [dedicated GPU checks](../@app/test/globe/GlobeTests.cpp).
- Compare [direct CPU queries](planet-checks.md) at A and B on each seed
  against the first committed world. All shared values match exactly except mass
  percentages, where the independent order of multiplication and division
  allows four binary64 units in the last place. The process without a
  display starts directly to 5 and continues to 6. Both sites must match
  the visual run. The separate engine controls retain whole histories and
  exercise the nonzero transfer and rejection graph.
- [Run controls](../@app/test/planet/controls.py) exercise seed zero at the
  [historical site of point 307](seeded-checks.md#equal-depth-observations). With seed
  and step count at the unsigned 64-bit maximum, use zero mixing amplitude
  in the current pause control and aim one step short of
  that horizon. Read a committed frame during computation, pause, change
  site, resume, then replace the moving run. A stale request must fail.
  On 200 volumes compare steps 5 and 6 after a jump and a direct start.
  Doubling N puts step 5 at 25 s. [Separate Day Time controls](motion-live.md#other-production-checks-and-limits)
  use a separate native v2 boundary at k = N. Its N can differ from the
  short run. Only the supplied matter and its continuation are tested.
- The [S07 mass](initial-planet.md) uses the [S08 inventory tolerance](seeded-checks.md#checks-on-committed-matter).
  Require fixed totals within a revision. Compare initial internal energy
  across seeds on the same grid, allowing 16 binary64 epsilons per exchange.
  Motion exchanges internal, kinetic and potential energy. Compare seed zero
  and the optional 3200-volume site with their own direct CPU runs.

## Motion after three-dimensional relaxation

Use the [motion driver](motion-live.md) on macOS arm64 with seed 42, 200
volumes and mixing amplitude 0.01. The game from `b524d013` had SHA-256
`f4393fab7f33342a82ca63d3aa94f5038a9f3db711959430a13ba4101e71ddae`.
Use `--step-seconds 10 --first-interval` for one step and `--step-seconds 100`
for restart and replay. Both clocks started with identical material bytes.
The short run took 5.497 s to create the world and 1.084 s to advance.
Peak resident size was 111525888 bytes. The slowest screenshot took 16.798 s.

| Step length (s) | Elapsed (s) | A pressure (GPa) | A temperature (K) | Ray radius (m) | Kinetic energy (J) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Both | 0 | 76.654247 | 4073.379 | 6316325.306 | 0 |
| 10 | 10 | 76.654074 | 4073.376 | 6316325.364 | 3.321987 × 10²² |
| 100 | 500 | 76.504366 | 4071.371 | 6315929.187 | 1.307270 × 10²⁴ |

The 10 s step had one substep. The energy residual was −1.66585 × 10¹⁸ J
within 4.67108 × 10²² J. At A, owner 100 moved by (0.0383, 0.0381, 0.2173) m.
The surface voxel changed from (38883890, 28350817, 15414796) to
(38883891, 28350817, 15414796). At 500 s in the second run it was
(38881452, 28349039, 15413829). The central globe and local pixels stayed
(128, 88, 46) with the same exposure and daylight off. Surface temperatures
were 2866.16950, 2866.16964 and 2866.67011 K. The texture changed at both
visits. Verified support was absent in all three measurements.

With 100 s steps, startup took 4.379 s and the five-step jump 46.221 s.
The corresponding observations at `45c33794` were 0.961 s and 50.592 s.
Writer peak grew from 111771648 to 117063680 bytes. These are individual
observations under variable load. Initial acceleration at A fell from
0.140334 to 0.004479 m/s². Ray radius changed by −396.120 m in 500 s,
compared with +15878.729 m before relaxation. The maximum pressure among
seven boundaries was 160.931 GPa at 400 s, above the 160 GPa color ceiling.

The second process peaked at 117374976 bytes and restored step 5 in 0.462 s.
Archives agreed exactly after five requests, the jump and restoration,
including their continuation to 600 s. Accepted substep counts in order
were 8, 7, 8, 7, 7 and 7. The last energy residual was 4.68376 × 10¹⁹ J
within 3.97561 × 10²⁴ J. Each run checked work at six distinct owners.
Neither run exercised a split or Day Time.

## Release observations on macOS arm64

The original offscreen and two window runs used commit `a89e95a4`. A
second offscreen study on `c518050d` includes the enlarged pressure cut.
The SHA-256 digests identify the actual executables.

| Revision | Binary | SHA-256 |
| --- | --- | --- |
| `a89e95a4` | Game | `83a706a5ff23b8aee9820162132bd7042309811a821a405104339d879c3b1332` |
| `a89e95a4` | Engine test | `7cc46f717faf25c21235c257221a985723407888f632635d46cab880d0d49c41` |
| `c518050d` | Game | `2629b493f1c6c8269b249765aacafc805852c19497769a3051898fb00d02d7ea` |
| `c518050d` | Engine test | `82493150556112d08de8d7fa8f9cfe57af3ce9c726f47fd63c1d1991e1c9f4fc` |

With the original S07 and seed 42, A gave the following readings on
step 5 of 8. The 800-volume
reading also matched the direct CPU measurement at step 0. For all three
grids the center remained at the origin and the equal-volume radius remained
6,295,578.911 m. The different depths reflect the independently resolved
faceted surfaces. At 200 volumes the initial equal-volume radius was
6,307,097.577 m on [`45c33794`](motion-live.md#corrected-s07-on-200-volumes)
and 6,309,824.749 m on [`455d2b41`](motion-live.md#relaxed-initial-geometry).

| Volumes | Point | Depth m | Temperature K | Iron mass % |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 100 | 2,055,031.112 | 4169.9782 | 29.965670 |
| 800 | 403 | 2,295,575.473 | 4170.4060 | 29.983510 |
| 3200 | 1615 | 2,399,006.789 | 4170.4107 | 29.983704 |

At 800 volumes, the gap probe above A read −50,001.719 m in vacuum. The far
surface pick read −35,132.741 m at zero depth. The pressure section then
kept point 759 at (3093352.486, 4124469.981, 1045089.320) m on revisions
3, 4 and 6. On `a89e95a4` the 1440 × 900 offscreen and 2880 × 1800 window
selections agreed. Across its 18 offscreen PNGs and two sets of ten window
PNGs, all 50 sampled pixels matched their predicted channels exactly.
On `c518050d` all 24 checks across 19 offscreen PNGs also matched exactly.
Offscreen pixel (415, 338) selected volume 338 in both iron sections. Seeds
42 and 43 gave (228, 174, 156) and (117, 153, 203) there. Both sampled
surface rays stayed at (168, 124, 78) with daylight off.

At step 2 a separate check on `a89e95a4` missed the selected site by
657,555.771 m after switching from a 1.125× pressure cut to a full cut
turned by 0.36 rad. On `c518050d` the marker at (0.5, 0.1369408040)
retained point 759 and 27.232952 GPa through enlargement, restoration
and rotation. The largest numerical position difference was 9.39 × 10⁻¹⁰ m.
This measures camera arithmetic. The site still represents one volume.

During the long run on `c518050d` the saved frame retained step 42, revision
43. The subsequent state had reached step 122 and still described that
same frame. The independent query read step 136. The pause request at step
150 settled on 151. The run resumed and reached at least 164 before
replacement. All observed whole inventories retained 5.0763445 × 10²⁴ kg
and 1.8086372763179061 × 10³¹ J internal energy.

| Revision | Path | Startup PNG s | Seed 42 to step 0 s | Seed 42 to globe PNG s | Peak resident MB |
| --- | --- | ---: | ---: | ---: | ---: |
| `a89e95a4` | Offscreen | 5.437 | 6.629 | 10.132 | 118.13 |
| `a89e95a4` | Window | 0.300 | 3.315 | 3.438 | 178.08 |
| `a89e95a4` | Window repeat | 0.301 | 3.235 | 3.398 | 186.45 |
| `c518050d` | Offscreen | 0.252 | 3.173 | 3.240 | 118.42 |

These single runs shared the machine with other work. On `c518050d` the
offscreen jumps from 0 to 2, 2 to 3 and 3 to 5 took 24.9, 24.5 and 25.2 ms
respectively. The separate seed 42 control without graphics reached 5
directly in 3.323 s and peaked at 16.14 MB. A direct start to 5 on 3200
volumes took 21.79 s.

In the first window run the gaps from the previous tool response
to the far-side and step 3 screenshots reached 13.016 s and 2.929 s.
A second run timed each call separately. The ten screenshot round trips
took 103–230 ms, with 125 ms and 230 ms at those two views. The pre-request
gap and file copy each took under 1 ms, and decoding took 31–35 ms. The
long delay did not recur. Its cause is unresolved. Windows was not measured.

## Scope of the window comparison

The original eight-step interaction checks used the inspector, zoom,
the far-side cut and the pause controls in a desktop window. The
headless measurements do not cover keyboard input, focus or legibility
on a physical display. Compare a window with a headless run only at the
same revision, grid, seed, clock and physical inputs.
