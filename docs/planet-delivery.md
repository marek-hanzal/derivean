# Verifying the playable planet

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
requests, changed state replies, rejections and wall times. `engine.json`
contains the independent CPU reading. Only a successful run writes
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

All runs have four radial shells. Compare [exact sample times](intervals.md#deep-time-and-day-time)
within a run by its identity and committed revision. For eight steps the
selected boundaries carry these exact Julian ages.

| Step | 0 | 2 | 3 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Years | 0 | 1,142,000,000 | 1,713,000,000 | 2,855,000,000 | 3,426,000,000 | 3,997,000,000 | 4,568,000,000 |

- On 800 volumes, [the visual path](../@app/test/planet/views.py) starts at
  zero, advances by two, turns the camera to the far side and picks the
  viewport center. It selects a depth of 1,000,000 m. It measures the
  horizontal span between (0.39, 0.5) and (0.61, 0.5) in a pressure cut
  at 1.125× zoom, then turns the cut by 0.36 rad and returns to unit zoom.
  The change in length and angle checks the actual projection independently
  of camera metadata. Subtracting the two points cancels any translation
  during zoom. Follow the same pressure reading on steps 2, 3 and 5. Replaying a
  consumed relative command must fail. An absolute request reaches 6.
  After one more step, +5 ends at 8 in Deep Time.
- For seeds 42 and 43 at steps 0 and 5, use the unlit S08 globe camera
  and an iron section through A at unit zoom. [A and B](seeded-display.md#geometry-and-point-queries)
  are opposite sites at (−2496000, 1872000, 2340000) m and its negative.
  Check both sites before and after the first cut. Compare point, depth,
  density, Fe, temperature and pressure within half the last digit of the
  published S08 table plus binary conversion roundoff. Check the midpoint
  between the surface above A and the equal-volume sphere. It is empty
  with negative [height](surface-height.md) and no depth. A screen pick
  on the actual surface has zero depth and retains both crossings.
- Sample two pixel centers in the submitted viewport and query those
  exact rays. The [S08 scales](seeded-display.md#what-the-colors-measure)
  span 29.75–30.25 mass % Fe and 0–160 GPa. Predict colors from each
  containing volume. Allow one 8-bit step per channel including the
  emission-only S08 reference (168, 124, 78). The seeds must differ by
  more than two steps somewhere in the sampled iron colors. Opaque face
  order and hidden emission also have [dedicated GPU checks](../@app/test/globe/GlobeTests.cpp).
- Compare the seed 42 [direct CPU query](planet-checks.md) at A against
  the first committed world. All shared values match exactly except mass
  percentages, where the independent order of multiplication and division
  allows four binary64 units in the last place. The process without a
  display starts directly to 5 and continues to 6. Both sites must match
  the visual run. The separate engine controls retain whole histories and
  exercise the nonzero transfer and rejection graph.
- [Run controls](../@app/test/planet/controls.py) exercise zero seed against
  [S08 point 307](seeded-checks.md#equal-depth-observations). With seed
  and step count at the unsigned 64-bit maximum, aim one step short of
  that horizon. Read a committed frame during computation, pause, change
  site, resume, then replace the moving run. A stale request must fail.
  On the new 200-volume planet advance to 8, enter Day Time separately
  and take 128 exact intervals of 1/128 s. At 16 main steps the fifth
  boundary must instead be 1,427,500,000 years old.
- The [S07 mass](initial-planet.md) uses the [S08 inventory tolerance](seeded-checks.md#checks-on-committed-matter).
  Compare internal energy with the rounded 800-volume S08 result and
  require unchanged totals within each run. Each resolution has its own
  geometry and sample count. Compare the optional 3200-volume reading
  with its own S08 row. Its reference is independent of the smaller grid.

## Release observations on macOS arm64

The game and engine test came from commit `a89e95a4`. The two window runs
used the same game executable as the headless study. The SHA-256 digests were

| Binary | SHA-256 |
| --- | --- |
| Game | `83a706a5ff23b8aee9820162132bd7042309811a821a405104339d879c3b1332` |
| Engine test | `7cc46f717faf25c21235c257221a985723407888f632635d46cab880d0d49c41` |

With seed 42, A gave the following readings on step 5 of 8. The 800-volume
reading also matched the direct CPU measurement at step 0. For all three
grids the center remained at the origin and the equal-volume radius remained
6,295,578.911 m. The different depths reflect the independently resolved
faceted surfaces.

| Volumes | Point | Depth m | Temperature K | Iron mass % |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 100 | 2,055,031.112 | 4169.9782 | 29.965670 |
| 800 | 403 | 2,295,575.473 | 4170.4060 | 29.983510 |
| 3200 | 1615 | 2,399,006.789 | 4170.4107 | 29.983704 |

At 800 volumes, the gap probe above A read −50,001.719 m in vacuum. The far
surface pick read −35,132.741 m at zero depth. The pressure section then
kept point 759 at (3093352.486, 4124469.981, 1045089.320) m on revisions
3, 4 and 6. The 1440 × 900 offscreen and 2880 × 1800 window selections
agreed. Across the 18 offscreen PNGs and two sets of ten window PNGs, all
50 sampled pixels matched their predicted channels exactly. Offscreen pixel
(415, 338) selected volume 338 in both iron sections. Seeds 42 and 43 gave
(228, 174, 156) and (117, 153, 203) there. Both sampled surface rays stayed
at (168, 124, 78) with daylight off.

During the long run the saved frame retained step 42, revision 43. The
subsequent state had reached step 129 and still described that same frame.
The independent query read step 143. The pause request at step 156 settled
on 157. The run resumed and reached at least 169 before replacement.
All observed whole inventories retained 5.0763445 × 10²⁴ kg and
1.8086372763179061 × 10³¹ J internal energy.

| Path | Startup PNG s | Seed 42 to step 0 s | Seed 42 to globe PNG s | Peak resident MB |
| --- | ---: | ---: | ---: | ---: |
| Offscreen | 5.437 | 6.629 | 10.132 | 118.13 |
| Window | 0.300 | 3.315 | 3.438 | 178.08 |
| Window repeat | 0.301 | 3.235 | 3.398 | 186.45 |

These single runs shared the machine with other work. The offscreen jumps
from 0 to 2, 2 to 3 and 3 to 5 took 25.3, 25.3 and 22.8 ms respectively.
The separate seed 42 control without graphics reached 5 directly in
3.282 s and peaked at 15.89 MB. A direct start to 5 on 3200 volumes took
22.24 s. In the first window run the gaps from the previous tool response
to the far-side and step 3 screenshots reached 13.016 s and 2.929 s.
A second run timed each call separately. The ten screenshot round trips
took 103–230 ms, with 125 ms and 230 ms at those two views. The pre-request
gap and file copy each took under 1 ms, and decoding took 31–35 ms. The
long delay did not recur. Its cause is unresolved. Windows was not measured.

## Separate player observations

Launch the built application without arguments. Choose seed 42, 800 volumes,
eight main steps and target 2. Open the inspector with **I**, turn the globe,
pick the far side and cut through that selection. Follow the same coordinates,
layer and scale using **1** and **2**. Close and reopen the inspector. Return to
the surface and reach 8 with **5**. Check that viewing the result leaves the
mode in Deep Time. In another run open the inspector during work, pause,
change the site and resume. Try an invalid target and check that the last
complete world remains usable. Repeat startup with `mise run play` and
`mise run inspect`. These checks cover real input, legibility and window
behavior separately from the socket measurements.
