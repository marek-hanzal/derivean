#pragma once

#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/ColumnTectonicsStepScratch.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

void synchronizeAdvectedEdgeDamage(const planetColumns::PlanetColumns& columns,
                                   const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                   std::size_t edgeChunkSize, std::size_t edgeChunkCount,
                                   ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                   core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnTectonics::detail
