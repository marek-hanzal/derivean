#pragma once

#include "deposited-voxel-grid/constant/DepositedVoxelGridConstants.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::depositedVoxelGrid {

// Permanent 0.25 m grid-aligned deposited voxel column committed when a ballistic ejecta or rockfall boulder lands.
struct DepositedVoxelColumn {
    std::int32_t cellX = 0;
    std::int32_t cellY = 0;
    float addedHeightMeters = 0.25f;
    float depositionTemperatureKelvin = 290.0f;
    float ambientTemperatureKelvin = 290.0f;
    double radiativeCoolingRateCoefficient = 0.0;
    liveSurfaceTime::ExactLiveSurfaceTimestamp depositionTimestamp{};
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
};

// Planet-fixed tangent chart patch holding permanently landed 0.25 m voxel columns with O(1) lookup and tight bounds.
struct DepositedVoxelChartPatch {
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    liveSurfaceTime::ExactLiveSurfaceTimestamp sourceImpactTimestamp{};
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6.371e6;
    std::int32_t minimumCellX = 0;
    std::int32_t maximumCellX = 0;
    std::int32_t minimumCellY = 0;
    std::int32_t maximumCellY = 0;
    core::Vector3Double boundingCenterDirection{0.0, 1.0, 0.0};
    double minimumNormalDot = 1.0;
    double boundingRadiusMeters = 0.0;
    float maximumAddedHeightMeters = 0.0f;
    std::vector<DepositedVoxelColumn> columns;
    std::vector<std::uint32_t> cellHashSlots;
    std::vector<std::uint64_t> occupiedBlockKeys;
    bool isMacroStreamEvent = false;
};

using DepositedVoxelPatchHistoryChannel =
    simulation::history::PagedHistoryChannel<DepositedVoxelChartPatch, depositedVoxelPatchHistoryRecordsPerPage>;

} // namespace derivean::engine::depositedVoxelGrid

namespace derivean::simulation::history {
namespace detail {
extern template class PagedHistoryPageDirectory<engine::depositedVoxelGrid::DepositedVoxelChartPatch,
                                                engine::depositedVoxelGrid::depositedVoxelPatchHistoryRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<engine::depositedVoxelGrid::DepositedVoxelChartPatch,
                                          engine::depositedVoxelGrid::depositedVoxelPatchHistoryRecordsPerPage>;
} // namespace derivean::simulation::history
