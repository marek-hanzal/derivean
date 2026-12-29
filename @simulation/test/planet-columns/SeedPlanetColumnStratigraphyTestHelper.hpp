#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Test-only helpers seeding ColumnStratigraphy from legacy bulk scalar arrays and refreshing derived 2D aggregates.
// Kept strictly under @simulation/test/ rather than production @simulation/src/.
void seedColumnStratigraphyFromBulkScalars(PlanetColumns& columns, std::size_t columnIndex);
void seedPlanetStratigraphyFromBulkScalars(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::planetColumns
