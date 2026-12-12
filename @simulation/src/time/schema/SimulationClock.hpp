#pragma once

namespace derivean::simulation::time {

// Split high-precision simulation clock separating a large geological epoch anchor [s] from a
// fine local elapsed offset [s]. Advance the offset directly while sums
// are exact. Fold on rollover or rounding with Knuth TwoSum (credits.md).
// Both terms define the instant. A change to the epoch alone does not
// identify a physical event or a day boundary.
struct SimulationClock {
    double epochSeconds = 0.0;
    double localSeconds = 0.0;
};

} // namespace derivean::simulation::time
