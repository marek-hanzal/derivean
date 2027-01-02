#pragma once

#include "column-aeolian/schema/AeolianSurfacePropertiesSummary.hpp"
#include "column-aeolian/schema/ColumnAeolianWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAeolian::detail {

void resizeColumnAeolianWorkspace(ColumnAeolianWorkspace& workspace, std::uint32_t cellCount, std::size_t edgeCount,
                                  std::size_t cellChunkCount, std::size_t edgeChunkCount);

[[nodiscard]] bool buildAeolianActiveSubaerialIndexSets(const planetColumns::PlanetColumns& columns,
                                                        const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                        std::size_t cellChunkSize, std::size_t edgeChunkSize,
                                                        ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] AeolianSurfacePropertiesSummary refreshAeolianSurfacePropertiesAndAbrasionMetrics(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double seaLevelElevationMeters, bool useAuthoritativeSpatialWater,
    double localSubaerialMacroDiffusivitySquareMetersPerSecond, bool computeStabilityAndSolidAngleMetrics,
    std::size_t cellChunkSize, ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue,
    bool activeSubsetOnly = false);

void computeAeolianTopographicFluxesAndLimiters(const planetColumns::PlanetColumns& columns,
                                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                double localSubaerialMacroDiffusivitySquareMetersPerSecond,
                                                double substepDurationSeconds, std::size_t cellChunkSize,
                                                std::size_t edgeChunkSize, ColumnAeolianWorkspace& workspace,
                                                core::WorkQueue* workQueue, bool activeSubsetOnly = false);

[[nodiscard]] double finalizeAeolianEdgeTransfers(const planetColumns::PlanetColumns& columns,
                                                  const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                  std::size_t edgeChunkSize, ColumnAeolianWorkspace& workspace,
                                                  core::WorkQueue* workQueue, bool activeSubsetOnly = false);

void gatherAeolianCellTransfers(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                const ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue,
                                bool activeSubsetOnly = false);

} // namespace derivean::simulation::columnAeolian::detail
