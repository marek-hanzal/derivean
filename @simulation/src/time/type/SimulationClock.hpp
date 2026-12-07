#pragma once

namespace derivean::simulation::time {

// Split high-precision simulation clock separating a large geological epoch anchor [s] from a
// fine local elapsed offset [s]. Live micro-steps (e.g. 1/60 s) advance localSeconds directly
// while macro/geological advances (>= 1 day or local rollover) fold into epochSeconds via exact
// Knuth (1997) TwoSum so zero time is lost and live 1x ticking never stalls from t = 0 through
// 1 My, 9 My (>= 2^48 s), and 4.5 Gyr+ deep geological epochs (#132).
struct SimulationClock {
    double epochSeconds = 0.0;
    double localSeconds = 0.0;
};

} // namespace derivean::simulation::time
