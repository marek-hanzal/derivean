#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::test::planetaryAutopsy {

[[nodiscard]] RadialStampAndSpikeMetrics computeRadialStampAndSpikeMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

[[nodiscard]] ThreeBandTerrainAuditMetrics computeThreeBandTerrainAuditMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::SurfaceRelief& surfaceRelief,
    core::WorkQueue* workQueue);

namespace detail {

void populateIsolatedSpikeAuditWithBorehole(const simulation::planetColumns::PlanetColumns& columns,
                                            RadialStampAndSpikeMetrics& metricsInOut);

void populateBandABAndBandBCSeamMetrics(const simulation::planetColumns::PlanetColumns& columns,
                                        const surfaceExplorer::SurfaceRelief& surfaceRelief,
                                        double referenceSeaLevelMeters, core::WorkQueue* workQueue,
                                        ThreeBandTerrainAuditMetrics& metricsInOut);

} // namespace detail

} // namespace derivean::engine::test::planetaryAutopsy
