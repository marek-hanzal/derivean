# Verify planet restart

Run the [socket driver](../@app/test/planet/verify_restart.py) from a checkout
on macOS with a release game binary. Supply the commit used to build the
binary. The driver records the platform, exact commit and binary SHA-256.

```sh
python3 -B @app/test/planet/verify_restart.py \
  --binary .out/app/derivean --revision HEAD --measure
```

The driver starts only private `--mcp --headless` children and calls the
[native socket tools](planet-control.md#saving-and-loading). Each test uses
unique named slots in its own application support directory under `.out/planet/`.
The test verifies Foundation resolves the isolated directory before starting
a child. The temporary profiles are removed at the end. Screenshots, JSONL
observations and completed result files remain in the printed directory.
Use `--seed 42 --volumes 800` to repeat one pair. Use the same binary for
both paths. Run on an otherwise idle machine when collecting performance data.

## Observations

- Within each 200-, 800- or 3200-volume grid, independently for seeds 42 and 43,
  compare an uninterrupted `+10`, `+1` with `+5`, save, normal process exit,
  load in a fresh process, `+5`, `+1`. The writer must exit before the second
  process starts. The restored boundary at step 5 must match the writer. Compare
  steps 10 and 11 against the uninterrupted process. The exact ages are
  1,427,500,000, 2,855,000,000 and 3,140,500,000 Julian years. Each run has 16
  main steps.
- Query (-2,496,000, 1,872,000, 2,340,000) m and its antipode. Compare the
  complete readings, whole-planet mass and energy, seed, initialization version,
  mode, step, revision and exact clock. Capture the same camera at 1440 × 900
  with the inspector and an iron section through the first position. Compare
  each displayed sample against its socket state, verify two pixels in each
  view against the corresponding screen queries, and compare the hash of the
  central RGB square at the same view settings. The hash includes the planet
  projection and any site marker within that square. The original PNGs remain
  available for inspection.
- Reopen archives at year zero, at the end of Deep Time and after 37 Day Time
  intervals of 1/128 s. From the restored year zero advance `+1`, then `+4`,
  retaining the archived origin. Compare the resulting state and both sites
  with step 5 of the writer. Enter Day Time from the restored step 16 and
  compare the clock and both sites with the uninterrupted run at entry. The
  age remains 4,568,000,000 years and the loaded origin is still step 16 of
  Deep Time. Confirm 91 more intervals after restoring the Day Time archive
  and require every interval to add exactly 1/128 s and one revision. Compare
  the final second with the uninterrupted run. Each load opens paused and
  accepts new commands against the active run identity.
- On the first selected pair, request a missing slot and try to load truncated
  and byte-damaged copies of the test archive. Check the asynchronous failures
  in a usable world, then continue successfully. Load the final Deep Time
  archive while a planet with another seed and resolution is still running.
  The first seed tests both 800 → 200 and 200 → 800 when both grids are selected.
  Compare both sites and the pixels of the globe and iron section against the
  uninterrupted step 16 on the target grid. The old run's command must be rejected.

The [independent engine path](../@engine/test/planet-restart/) checks complete
fields and the future effects of an active physical transfer. The production
socket exposes sample observations, local queries and screenshots.

## Measurements

`--measure` adds two matched seed 42, 800-volume, 16-step processes. Each
reaches step 5, queries and captures the same views, probes `game_get_state`
and then advances to 10. Only the first saves at step 5. The second issues
as many state probes with the same polling interval.

- Save and load timing starts when the client sends the request and ends when
  it first reads the terminal status. It includes local socket round trips
  and polling. Report command acknowledgement separately. The ready check on
  load subsequently verifies the clock stays paused.
- Compare the reported save byte count with the actual file size. Record peak
  resident bytes separately for each normally exited game using the OS child
  resource report.
- State round trips are a measure of production socket responsiveness. Keep
  individual timings and phases so a save that finished before the first probe
  does not appear to have been sampled while pending. Screenshot round trips
  are in the same JSONL trace and include offscreen drawing and PNG creation.
  Window and input responsiveness require a separate visible-game observation.

## macOS arm64 results

On macOS 27.0.1, the native test passed all six configurations with the
binary built from `af98f17823527f8109d699446340a75e53b70035`, SHA-256
`3b267cd39de7ecc1d6c56efcdfa1bb178c1826a6219ac7fd646a4b46dd1d2277`.
The run also rejected a missing slot, a shortened archive and an incorrect
checksum, then continued the previous world. It checked the restored
step-zero state and the live replacement of a 200-volume world by another
200-volume world. The year-zero advance and switch between grids were added
to the driver afterward.

| Seed | Volumes | Step 5 archive B | Save observed ms | Load observed s | Continuous peak MB | Writer peak MB | Restart peak MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 42 | 200 | 32,109 | 23.8 | 0.772 | 92.21 | 101.27 | 98.25 |
| 42 | 800 | 128,109 | 24.9 | 3.080 | 96.70 | 98.35 | 102.73 |
| 42 | 3200 | 512,109 | 23.2 | 21.552 | 118.49 | 115.18 | 117.16 |
| 43 | 200 | 32,109 | 23.5 | 0.753 | 98.63 | 98.39 | 96.11 |
| 43 | 800 | 128,109 | 24.7 | 3.080 | 98.62 | 94.96 | 95.45 |
| 43 | 3200 | 512,109 | 24.5 | 22.067 | 95.27 | 107.68 | 109.02 |

The 3200-volume step 5 loads returned 644 and 648 pending state replies.
Their median round trips were 10.45 and 10.50 ms, with 95th percentiles of
12.60 and 12.65 ms and maxima of 12.73 and 149.17 ms. The load times include
archive validation, reconstruction, publication and observation by the client.

| Matched seed 42, 800-volume run | With save | Without save |
| --- | ---: | ---: |
| Peak resident MB | 98.98 | 102.83 |
| State round trip ms | 11.16 | 11.67 |
| Median of four offscreen screenshot round trips ms | 73.02 | 68.16 |
| Next `+5` command through observed boundary ms | 60.69 | 54.86 |

The save acknowledgement took 12.39 ms and the first probe reported success
23.56 ms after submission. That probe measured a completed save. These are
single-run observations from a shared host. Windows, visible-window response
and a state probe during the write remain unmeasured by this run.
