# Verify planet restart

## Moving planet and independent continuation

Use the [native process driver](../@engine/test/planet-restart/verify.py)
from the repository root. It creates private temporary files beside its
binary, with separate processes for the uninterrupted reference, writer
and each reload. They use one, two and four workers respectively. The
test calls the production [archive](planet-archive.md), [file operations](planet-storage.md)
and [recovery path](planet-restoration.md). The reference reads scalar
bits from the published state independently of the archive codec.

```sh
xmake build -P @app -j2 derivean-planet-restart-tests
python3 -B @engine/test/planet-restart/verify.py \
  .out/engine/derivean-planet-restart-tests --refinement 0 --seed 42
```

The example starts with 200 volumes. The driver also accepts refinements
1 and 2 for 800 and 3,200 volumes, seed 43 and `--mixing quiet`.
Each selected grid and seed has its own reference. The configured
N = 14,415,511,680,000,000 partitions the S03 duration into 10 s intervals.
The uninterrupted calculation covers k = 0 through 6, or 0 through 60 s.
The writer checks every visited boundary before saving k = 0 and k = 5.
The reader compares the loaded state and the next committed interval
against the uninterrupted result at k = 1 or 6. The test requires changed
geometry, internal energy, nonzero momentum and affine terms.

[Field evidence](../@engine/test/planet-restart/FieldEvidence.cpp) covers
every S01 scalar, sparse gradient range, spatial entry, index layout, exact
time and revision. [Planet evidence](../@engine/test/planet-restart/PlanetEvidence.cpp)
adds layer links, material and phase states, gravity sources and mechanics,
pressure and gravity acceleration, and the surface reference. The tests
probe centroids of the first and last actual owner in opposite orders
across restoration. At k = 5 the inspector also compares velocity,
acceleration, depth, potential and 100 km and 500 km half-width integrals.
A seed-only change in the 200-volume seed 42 archive checks that the reader
uses stored matter and that continuation is independent of seed provenance.

## Separate mode transition control

For 200 initial volumes and seed 42, [a new test run](../@engine/test/planet-restart/FinalIntervalControl.hpp)
starts with a copy of the moving k = 4 fields. The new clock starts at
k = N − 1 and the new revision is N. The source remains untouched. This
is a prescribed initial condition for the final 10 s. It provides no
evidence for the intervening ages or stability over geological durations.

| Independent checkpoint | Verified continuation |
| --- | --- |
| Deep Time k = N | Enter Day Time with the same exact instant and inventory, then advance twice. |
| Day Time at entry | Advance by two separate intervals of 1/128 s. |
| Day Time at +1/128 s | Advance by 1/128 s and compare at +2/128 s. |

The reader requires a fresh identity, the saved origin and a paused status.
It restores instantaneous fields without any preceding interval work or
receipt. The [deformation and rejection controls](motion-archive.md)
and the [separate affine transfer control](adaptive-replay.md#affine-control)
exercise additional subdivision, damaged inputs and a future transfer
sensitive to the restored gradient.

## Native measurements on macOS arm64

### Relaxed three-dimensional S07 start

On 1e391ebd a same-process check called `PlanetModel::initialize` on
200 volumes with one worker, encoded and restored the publication and
compared `observePlanet` and `observePlanetOwnership` in a single evidence
stream with reversed site visits. This isolates year zero without advancing
the clock. For seed 42 with mixing amplitude 0.01 and seed 43 with zero
amplitude, all 110,185 bytes of evidence matched separately. Both archives
were 32,915 bytes. The two runs together took 19.07 s on a shared machine.
The independent event and affine controls passed in fresh processes.

The initial equality alone says nothing about a positive step. On the
same build the restored zero-amplitude control exhausted the subdivision
budget at the beginning of a 10 s root interval. The final trial duration
was 5.960464477539062 × 10⁻⁷ s. The diagnostic at owner 0 reported an
impulse or swept-volume error. With the [pressure work correction](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
in bc537d63 this same control completed 10 s from the restored state.
The [mixed control](motion-archive.md) also completed 10 s. Refinement
then split six owners and all 206 resulting tetrahedra survived an exact
archive round trip.

### Fresh-process comparisons

The release driver used 200 initial volumes over 0–60 s in 10 s intervals.
Each result includes reference, writing and reloads for that planetary
case. The relaxed S07 start at bc537d63 used the graph queue for gravity
trials. The two historical builds predate three-dimensional relaxation.
The projection in bd208fd8 used individual tetrahedron pressures. The
earliest build used one pressure per shell. Runs shared a machine, so
these times capture the workload without isolating the cost of a change.
S09a event and S09g affine controls passed separately.

| Seed | Mixing | Fresh reloads | Relaxed S07 (bc537d63) | Point projection (bd208fd8) | Earlier motion (48b8c911) |
| --- | --- | ---: | ---: | ---: | ---: |
| 42 | Seeded | 6 | 63.96 s | 49.19 s | 42.13 s |
| 43 | Zero | 2 | 51.87 s | 40.57 s | 28.21 s |

For seed 42 the archive grew from 32,915 bytes at k = 0 to 50,315 bytes
at k = 5. The 17,400 extra bytes are the 600 momentum gradients at 29
bytes each. Both states had 200 owners. The separate transition control
used 50,322 bytes at the final Deep Time boundary and 50,323 bytes at
+1/128 s. The exact clock accounts for the change. These measurements
cover the native driver on this platform only.

## Game and limits

The [motion socket driver](../@app/test/planet/verify_motion.py) provides a
separate check of a paused production game, archived state, visible queries
and a later process loading k = 5 and advancing to k = 6. It requires the
actual binary and its matching revision. The native driver above covers
neither the desktop nor the socket.

The interval length controls which part of the trajectory this check
covers. A longer control with seed 42, 200 initial volumes and 100 s
intervals on 588e5bbf, before the S07 projection change, completed the
first interval.
The second failed in the uninterrupted reference at 930223125/8388608 s
(about 110.891 s). The final retry reported an absolute pressure work
discrepancy of 7.8094 × 10⁻⁹ J against 7.8094 × 10⁻¹² J and no representable
midpoint. The 60 s restart check alone cannot establish long-term
stability or extend the pressure domain of S04.

## Historical macOS arm64 measurements before motion

The following measurements cover the former static graph, N = 16, and
its [socket driver](../@app/test/planet/verify_restart.py). They include
Deep Time boundaries 0, 5 and 16 and the Day Time boundary at +37/128 s.
The then-current measurements include the old refinement limit and
homogeneous volumes. These timings and point counts describe only that
build. Its physics version is incompatible with motion.

All six seeded cases passed with the production game built from
`6940ca0fda021de5ee9053fc0cdf1921832d4dff` on macOS 27.0.1. The game SHA-256
was `1c90b9de9428fc5f135efe99958d1b47ce6e96e944cd9ab5fff6958ef2a95e61`.
The two seed jobs used separate profiles and shared the machine with other
verification. Reopening compared the v2 payload, the two site and integral
readings and the screenshots at all four boundaries. Rejected loads also
left the previous state byte-identical. The reader resumed from year zero,
the subdivided step 5 and Day Time.

| Seed | Initial → step 5 points | Step 0 / 5 bytes | Step 5 save ms | Step 5 load s | Pending state probes / median ms | Peak continuous / writer / reader MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 42 | 200 → 202 | 32,915 / 33,249 | 34.14 | 0.755 | 22 / 10.45 | 14.1 / 102.9 / 102.5 |
| 42 | 800 → 802 | 131,315 / 131,649 | 35.44 | 3.127 | 94 / 9.95 | 18.9 / 99.7 / 101.3 |
| 42 | 3,200 → 3,202 | 524,915 / 525,249 | 53.58 | 28.775 | 827 / 10.76 | 35.3 / 124.7 / 117.0 |
| 43 | 200 → 202 | 32,915 / 33,249 | 35.64 | 0.746 | 22 / 10.31 | 14.2 / 100.1 / 101.2 |
| 43 | 800 → 802 | 131,315 / 131,649 | 46.38 | 3.136 | 94 / 10.01 | 19.3 / 104.8 / 101.6 |
| 43 | 3,200 → 3,202 | 524,915 / 525,249 | 49.47 | 21.739 | 628 / 11.33 | 36.1 / 124.6 / 116.1 |

The largest file was the 3,202-point Day Time archive at 525,251 bytes,
0.783% of the 64 MiB limit. For each grid and seed, the two added points
account for 328 bytes and the longer exact-time representation adds six
bytes between step 0 and step 5. The most expensive observed load was the
3,200-point year-zero boundary at 29.284 s, including reconstruction
and observation by the client. A 64 MiB plus one byte input was rejected
before decoding. The live test covered that graph’s refinement cap.
The separate affine fixture covers persistence of spatial coefficients.

In each matched pair the first state poll found the save complete. Thus the
state round trips below cover post-save response. Load polling in the first
table measures state response while a load was pending.

| Seed | Initial points | State round trip with / without save ms | Step 5 → 10 with / without save ms |
| --- | ---: | ---: | ---: |
| 42 | 200 | 18.86 / 18.12 | 37.26 / 36.14 |
| 42 | 800 | 17.98 / 18.48 | 35.79 / 35.91 |
| 42 | 3,200 | 17.57 / 18.08 | 36.04 / 36.78 |
| 43 | 200 | 15.95 / 17.68 | 36.56 / 37.44 |
| 43 | 800 | 16.31 / 16.42 | 37.21 / 33.69 |
| 43 | 3,200 | 18.92 / 18.45 | 37.47 / 37.56 |
