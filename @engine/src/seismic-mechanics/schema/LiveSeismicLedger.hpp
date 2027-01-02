#pragma once

#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::seismicMechanics {

// Permanent jagged brittle ground fissure carved directly into 0.25 m voxel relief.
// Strictly material-first: emergentMelt fields stay zero unless authoritative shallow melt exists at the site.
struct PersistentSeismicFissureEdit {
    std::uint64_t eventIdentifier = 0U;
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    liveSurfaceTime::ExactLiveSurfaceTimestamp ruptureTimestamp{};
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 crossAxisUnit{0.0, 0.0, 1.0};
    core::Vector3Double boundingCenterDirection{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6.371e6;
    double boundingRadiusMeters = 0.0;
    double minimumNormalDot = 1.0;
    double halfLengthMeters = 18.0;
    double maximumHalfWidthMeters = 1.25;
    double maximumDepthMeters = 3.25;
    double branchStartNormalizedAlong = 0.15;
    double branchHalfLengthMeters = 7.0;
    double branchAngleRadians = 0.42;
    std::uint64_t roughnessSeed = 1U;
    glm::vec3 fracturedWallMatteAlbedoRgb{0.085f, 0.080f, 0.075f};
    glm::vec3 floorMatteAlbedoRgb{0.060f, 0.056f, 0.052f};
    bool hasEmergentMelt = false;
    bool meltTransferredToSurfaceFlow = false;
    double emergentMeltInitialTemperatureKelvin = 0.0;
    double ambientFloorTemperatureKelvin = 290.0;
    double radiativeCoolingRateCoefficient = 0.0;
    double emergentMeltFillDepthMeters = 0.0;
};

// Exact detached 0.25 m cliff-lip voxel column carved out by a coseismic Newmark sliding-block rockfall.
struct RockfallCarvedVoxelColumn {
    std::int32_t cellX = 0;
    std::int32_t cellY = 0;
    float removedHeightMeters = 0.25f;
    glm::vec3 exposedBedrockMatteAlbedoRgb{0.11f, 0.105f, 0.10f};
};

// Planet-fixed tangent chart patch holding exact carved cliff-lip columns with O(1) hash lookup.
struct PersistentRockfallCarveEdit {
    std::uint64_t eventIdentifier = 0U;
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    double planetRadiusMeters = 6.371e6;
    double totalCarvedVolumeCubicMeters = 0.0;
    float maximumRemovedHeightMeters = 0.0f;
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    std::vector<RockfallCarvedVoxelColumn> columns;
    std::vector<std::uint32_t> cellHashSlots;
    std::vector<std::uint64_t> occupiedBlockKeys;
    core::Vector3Double boundingCenterDirection{0.0, 1.0, 0.0};
    double minimumNormalDot = 1.0;
    double boundingRadiusMeters = 0.0;
    std::int32_t minimumCellX = 0;
    std::int32_t maximumCellX = 0;
    std::int32_t minimumCellY = 0;
    std::int32_t maximumCellY = 0;
};

} // namespace derivean::engine::seismicMechanics

namespace derivean::simulation::history {
namespace detail {
extern template class PagedHistoryPageDirectory<engine::seismicMechanics::PersistentSeismicFissureEdit,
                                                engine::seismicMechanics::seismicFissureHistoryRecordsPerPage>;
extern template class PagedHistoryPageDirectory<engine::seismicMechanics::PersistentRockfallCarveEdit,
                                                engine::seismicMechanics::seismicRockfallCarveHistoryRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<engine::seismicMechanics::PersistentSeismicFissureEdit,
                                          engine::seismicMechanics::seismicFissureHistoryRecordsPerPage>;
extern template class PagedHistoryChannel<engine::seismicMechanics::PersistentRockfallCarveEdit,
                                          engine::seismicMechanics::seismicRockfallCarveHistoryRecordsPerPage>;
} // namespace derivean::simulation::history

namespace derivean::engine::seismicMechanics {

using SeismicFissureHistoryChannel =
    simulation::history::PagedHistoryChannel<PersistentSeismicFissureEdit, seismicFissureHistoryRecordsPerPage>;
using SeismicRockfallCarveHistoryChannel =
    simulation::history::PagedHistoryChannel<PersistentRockfallCarveEdit, seismicRockfallCarveHistoryRecordsPerPage>;

// Immutable copy-on-write ledger of permanent brittle fissures, carved rockfall scarps, and deposited 0.25 m talus.
struct LiveSeismicLedger {
    std::uint64_t ledgerRevision = 0U;
    std::uint64_t thermalBucketRevision = 0U;
    liveSurfaceTime::ExactLiveSurfaceTimestamp currentTimestamp{};
    SeismicFissureHistoryChannel fissures{};
    SeismicRockfallCarveHistoryChannel rockfallCarves{};
    depositedVoxelGrid::DepositedVoxelPatchHistoryChannel depositedTalusPatches{};
};

} // namespace derivean::engine::seismicMechanics
