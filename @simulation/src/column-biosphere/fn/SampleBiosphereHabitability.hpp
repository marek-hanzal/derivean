#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnBiosphere {

struct BiosphereHabitabilitySummary {
    double habitableSunlitOceanFraction = 0.0;
    double oceanAreaFraction = 0.0;
    double subaerialLandFraction = 0.0;
};

// Deterministically integrates sunlit ice-free phototrophic liquid ocean fraction (271.35..345.15 K; Rothschild &
// Mancinelli 2001) and solid subaerial unfrozen land fraction across Voronoi columns with exact 1T == NT parity.
[[nodiscard]] BiosphereHabitabilitySummary sampleBiosphereHabitability(const planetColumns::PlanetColumns& columns,
                                                                       core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnBiosphere
