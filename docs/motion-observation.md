# External motion observer

On macOS, use the source commit of the built game. The [driver](../@app/test/planet/observe_motion.py)
starts private headless processes with isolated storage. The reader only requests
[committed diagnostics](planet-control.md#reading-confirmed-diagnostics) and a fixed XYZ query.

```sh
python3 -B @app/test/planet/test_motion_series.py
python3 -B @app/test/planet/observe_motion.py --revision HEAD --step-count 14415511680000000
```

[Deep Time](intervals.md#deep-time-and-day-time) fixes N at creation. Boundary k/N has
elapsed time kT/N. Within one main interval, a dimensionless width w gives the laws
wT/N seconds. This short control covers the first six intervals, with T/N = 10 s here.
For a separate control use N = 1441551168000000. Neither measures geological throughput.

The printed directory under `.out/planet/` holds build identity, socket logs, archives,
`results.json` and `motion.html`. Seed 42 starts with 200 volumes and no later physical
inputs. Compare `single` with `unmixed` at the same times. Only the initial mixing
amplitude changes from 0.01 to zero. The driver checks physical archive bytes against
`baseline` without these reads, against +5 then +1 across a disconnect, and through
restoration in a new process. Timings separate diagnostic round trips from the complete
read pair including logging. Process peaks include game startup.

Set `--restore-step` from 0 through 5 to replay from that saved boundary in the same experiment.
Use `--position-meters X Y Z` to investigate a site. For Day Time, supply an independent
[terminal archive](../@app/test/planet/terminal_boundary.py) with `--terminal-archive PATH`.
The supplied initial condition makes no claim about the preceding history.

## Narrow a question

Run `python3 -B @app/test/planet/plot_motion.py DIRECTORY --seconds 30 60` on the printed
directory. This offline filter accepts exact fractions. It writes `window.html` without
contacting the game. Each run and mode has separate axes. Subtract the exact time origin
before projecting to pixels. The table points to the original JSON lines, including the
[peak corner location and work](motion-monitor.md#what-moved). Check occupancy and
owner at the fixed site on the same revision. An owner index alone cannot track a parcel.

- When activity falls, check that time and coverage advance. Compare signed work with
  the sum of absolute owner contributions. Cancellation within an owner remains unresolved.
- At a gap, retain only the reported interval and resume from its cursor. Recover skipped
  samples by replay. Repeated reads at one boundary add no work.
- If time stops, inspect the target, run phase and error. A pause or an in-flight trial
  cannot establish equilibrium. Failed work contributes no point beyond the last commit.

For another law add only available quantities with their support, units and missing-data
reasons. Compare a single changed input with a control. Check balances, persistence and
[physical impact over time](architecture.md#numerical-findings) independently of the plot.
