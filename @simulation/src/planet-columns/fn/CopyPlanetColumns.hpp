#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::simulation::planetColumns {

// Bit-exact capacity-preserving parallel deep copy of PlanetColumns, reusing warm destination vector allocations and
// COW-shared PagedHistoryChannel pages across WorkQueue worker threads.
void copyPlanetColumnsInto(const PlanetColumns& source, PlanetColumns& destination,
                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::planetColumns
