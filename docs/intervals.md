# Dimensionless intervals

[The interval interface](../@simulation/src/interval/fn/Intervals.hpp) in `derivean::simulation::interval` maps positions between runtime subdivisions of a common root. The [graph contract](https://github.com/marek-hanzal/derivean/issues/466) uses the same types in Deep Time and Day Time. All coordinates are dimensionless. The [execution layer](https://github.com/marek-hanzal/derivean/issues/467) chooses the target interval, carries the affected area, assigns durations through the physical context and accounts for effects at boundaries.

## Constructing a branch

- `rootInterval(identity)` establishes the closed domain [0, 1]. The caller supplies a stable unsigned 64-bit identifier. All branches of one sample share its identity. Reconstructing that root with the same identifier preserves positions. Use distinct identifiers for unrelated samples whose positions may coexist.
- `intervalPart(parent, index, count)` selects exactly one part. For unsigned 64-bit integers with `0 <= index < count`, the local boundaries are `index/count` and `(index + 1)/count`. Check the index before incrementing it. Even the final part of the largest count is representable. Each call creates a single immutable frame and shares the parent chain.
- `subinterval(parent, begin, end)` accepts arbitrary rational endpoints in the parent satisfying `0 <= begin < end <= 1`. Every child has its own local [0, 1]. `intervalBounds` returns the parent handle, root identifier and original fractions, including unreduced numerators and denominators. The root has an empty parent.
- Retain the same `Interval` handle for another iteration. Other areas can independently request different subdivisions of the same handle. Storage grows with the number of selected frames kept alive. Only the handles and positions belong to the run. The compiled plan needs no subdivision data.

## Transferring a change

`LocalCoordinate` holds a numerator and denominator. `bindPosition(source, {3, 5})` validates the fraction and its root location and returns an `IntervalPosition` carrying the source handle and local coordinate. Pass that bound position along with the area. `transferPosition(position, target)` returns a position bound to the target, preserving the original position for feedback and retries.

For parent location `A` and positive width `W` in root coordinates, the child covering [a, b] starts at `A + W a` and has width `W (b - a)`. Applying this relation from the root, whose start is 0 and width is 1, gives the exact affine map of each frame. The implementation stores that map once per selected frame. A conversion uses the source and target maps directly, independent of path depth.

1. For source start `S`, width `V` and local coordinate `u`, form the root location `p = S + V u`.
2. For target start `T` and width `H`, check `0 <= p - T <= H`. A position on either endpoint is admissible.
3. Return `(p - T) / H` in lowest terms. The two endpoint values are exactly `{0, 1}` and `{1, 1}`. All other accepted coordinates lie strictly inside.

The positive widths preserve order. For two positions the target distance is the source distance multiplied by `V / H`. Conversion back cancels this factor. For example, 3/5 of the first half gives 3/10 in the root. Subtracting 1/5 and multiplying by 5 gives 1/2 of the second fifth.

Use `positionIdentity(position)` for equality and ordering across branches. Its key is the root identifier and the reduced root coordinate. Both 1 in the first half and 0 in the second half give the same identity at 1/2, also the middle of the third fifth. Adjacent receivers can therefore identify the same boundary. The owner of a particular effect also needs its origin and area, since multiple changes can coincide. Identities in different roots compare unordered. Group by root before sorting. Compare bare local coordinates only in the same frame.

## Precision and rejection

Each unsigned numerator and denominator uses two 64-bit words, lower word first. The largest stored integer is `2^128 - 1`. The two-word choice covers the [deep nesting control](../@simulation/test/interval/IntervalTests.cpp). The last millionth selected three times and the last billionth selected twice both occupy the last `1/10^18` of the root. A local `1/D` there maps to `(D × 10^18 - D + 1) / (D × 10^18)`. For `D = 400` the reduced denominator needs 69 bits. In the first quarter of the target the two inputs `1/400` and `1/200` become `1/100` and `1/50`.

[Boost.Multiprecision](credits.md#geometry-and-numerical-methods) supplies the integer cross products and rational arithmetic in the implementation. Intermediate values, including the frame width, can exceed the storage limit. Check the reduced root endpoints, the bound root position and the converted local position. Each lies in [0, 1], so checking the positive denominator also bounds the numerator. The [limit checks](../@simulation/test/interval/IntervalLimits.cpp) include two representable endpoints whose separation has a 256-bit denominator. No tolerance or rounding is used.

Operations on existing intervals return `std::expected` with an `IntervalError`. A failed operation leaves all existing handles and locations unchanged.

| Error | Meaning |
| --- | --- |
| `MissingInterval` | A required handle is empty. |
| `ZeroPartCount` or `InvalidPartIndex` | A uniform division has no parts or the zero-based index is outside the division. |
| `ZeroDenominator` or `CoordinateOutsideInterval` | The input fraction is undefined or exceeds one. |
| `EmptyOrReversedInterval` | The requested child has zero or negative width. |
| `UnrelatedRoots` | The source and target have different root identifiers. |
| `OutsideTarget` | The selected target does not contain this position. Choose the containing interval. |
| `RangeExhausted` | A required reduced coordinate exceeds 128 bits. Reject this subdivision or conversion. Moving the change to a nearby boundary would alter its identity. |

## Physical time of a sample

The [sample clock](../@simulation/src/sample-time/fn/SampleTimeOperations.hpp) in `derivean::simulation::time` assigns seconds to a complete sample root. The graph and scheduler still use dimensionless intervals. A calculation receives its own physical interval through its context.

### Deep Time and Day Time

The [scenario](../@simulation/src/planet-chronology/constant/PlanetGenerationTime.hpp) spans 4,568,000,000 Julian years. Each Julian year is exactly 31,557,600 s according to [IAU Table 6 and section 5.15](https://iauarchive.eso.org/static/publications/stylemanual1989.pdf#page=18) ([credits](credits.md#planetary-astronomy-tidal-spin-evolution--insolation)). Multiplying the integer factors gives `T = 144155116800000000 s`. This is a game duration, with no uncertainty from age measurements.

- `deepTimeBoundary(k, N)` computes the exact age `k T / N` for `0 ≤ k ≤ N` and `1 ≤ N ≤ 2^64 − 1`. It can reconstruct a time for validation or a clock query. Only an accepted sample advances the world.
- `deepTimeTarget(time, m)` rejects negative requests. A zero request leaves the target at `k`. It compares `m` with `N − k` before narrowing or adding, so even a request larger than the index range stops at `N`. Keep that target outside the committed state. Until the target is reached, call `prepareDeepTimeSample` on each successive commit. Each sample finishes cleanly at `deepTimeBoundary(k + 1, N)`, using `T / N` from an exact grid boundary or `nextBoundary − elapsedSeconds` after a Day Time visit within the step.
- At any step `0 ≤ k ≤ N`, `enterDayTime` changes the mode to Day Time and preserves both indices and the exact instant. No part of a jump survives this change. Preserve matter and all law-owned continuation data across mode transitions. Only `prepareDayTimeSample` with a positive duration advances the Day Time clock. For example, 128 samples of `ExactSeconds{1, 128}` end exactly one second later. `returnToDeepTime` switches back to Deep Time while preserving `elapsedSeconds` and `stepCount`, advancing `step` to match any Deep Time grid boundaries crossed during Day Time (clamped to `N` at or beyond the horizon).

### Mapping and publication

Use `physicalInterval(sample.physical, occurrence.interval)` with the **whole root** of the sample that owns the occurrence. The caller binds the root identity to the attempt. For epoch `E`, duration `D`, dimensionless root location `A` and width `W`, the result begins at `E + D A` and lasts `D W`. Applying the map twice to a child would scale it twice. The internal [readRootMapping](../@simulation/src/interval/fn/ReadRootMapping.hpp) handle shares the stored map and the lifetime of the immutable frame. It exposes only the two rational coefficients. Lookup is independent of nesting depth. S02 still checks representability when constructing or transferring positions.

`ExactSeconds` owns its [Boost.Multiprecision](credits.md#geometry-and-numerical-methods) rational value, including intermediate results. Supply durations as integers or fractions with positive denominators. The Day Time request rejects implicit floating-point inputs at compile time. For a third of a second, use `ExactSeconds{1, 3}`. Global binary64 ages lose the final four seconds of the scenario and cannot identify boundaries. A law can convert its local duration to its required precision after mapping. Keep instants, offsets and change positions exact. The arithmetic cost and storage increase with the number of bits, particularly when adding fractions with unrelated denominators.

Validate a restored clock with `validateSampleTime`. Before execution, check `validatePreparedSample(base.time, {physical, after})` against the immutable revision actually acquired. It recomputes one legal sample and compares the physical extent and complete successor clock. An invalid input or mismatch returns a [SampleTimeError](../@simulation/src/sample-time/schema/SampleTimeError.hpp) without mutating the inputs. Publish `after` only with the accepted matter and continuation. A pause keeps the same base. A failed attempt can prepare the same step again. The clock alone cannot detect another revision at the same instant, so execution must check the attempt and revision identities separately.

The [clock checks](../@simulation/test/sample-time/SampleTimeTests.cpp) and [mapping checks](../@simulation/test/sample-time/PhysicalIntervalTests.cpp) compare integer tick counts by exact cross multiplication. They cover adjacent large indices, millisecond arrivals near the horizon, deep wake transfers and legal endpoints whose separation needs a 256-bit denominator.
