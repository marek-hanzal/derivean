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
  intervals of 1/128 s. Entry into Day Time at step 16 preserves the
  4,568,000,000-year age. Confirm 91 more intervals after restart and require
  every interval to add exactly 1/128 s and one revision. Compare the final
  second with the continuous run. Each load must be paused, keep the archived
  boundary as its origin and accept new commands against the active run identity.
- On the first selected pair, load a missing, truncated and byte-damaged own
  archive into a usable world. Check the asynchronous failures, then continue
  successfully. Load the final Deep Time archive while another seed is still
  running and verify the query, state and next frame all belong to the replacement.
  The old run's command must be rejected.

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
