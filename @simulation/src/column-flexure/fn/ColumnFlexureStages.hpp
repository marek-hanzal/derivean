#pragma once

#include "column-flexure/schema/ColumnFlexureEvolutionWorkspace.hpp"
#include "column-flexure/schema/ColumnFlexureStepSummary.hpp"
#include "column-flexure/schema/FlexureSolveReport.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFlexure::detail {

void applyElastoplasticFlexuralYielding(const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t cellCount,
                                        std::size_t chunkSize, double foundationStiffnessDensity,
                                        std::uint32_t effectiveMaximumIterations,
                                        ColumnFlexureEvolutionWorkspace& workspace, FlexureSolveReport& report,
                                        core::WorkQueue* workQueue);

[[nodiscard]] ColumnFlexureStepSummary commitZeroMeanFlexuralDeflection(
    planetColumns::PlanetColumns& columns, std::uint32_t cellCount, std::size_t chunkSize, std::size_t chunkCount,
    double foundationStiffnessDensity, double maximumElasticThickness, const FlexureSolveReport& report,
    ColumnFlexureEvolutionWorkspace& workspace, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnFlexure::detail
