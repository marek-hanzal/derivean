#pragma once

#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <unordered_set>
#include <vector>

namespace derivean::simulation::history {
class CausalHistoryLedger;

namespace detail {
extern template class PagedHistoryPageDirectory<std::uint64_t,
                                                engine::surfaceBolides::bolideProcessedEventHistoryRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<std::uint64_t,
                                          engine::surfaceBolides::bolideProcessedEventHistoryRecordsPerPage>;
} // namespace derivean::simulation::history

namespace derivean::engine::surfaceBolides {

struct BolideClusterVoxelOffset {
    glm::vec3 localOffsetMeters{0.0f, 0.0f, 0.0f};
    float voxelEdgeMeters = 0.25f;
    std::uint32_t materialSeed = 0U;
};

struct ActiveIncomingBolide {
    UpcomingBolideForecast forecast{};
    glm::dvec3 impactGroundWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 impactVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 currentWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 spinAxisUnit{0.0, 1.0, 0.0};
    double spinRateRadiansPerSecond = 0.0;
    glm::quat voxelGridOrientation{1.0f, 0.0f, 0.0f, 0.0f};
    double groundElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 278.0;
    double atmosphericPressureScale = 0.0;
    double atmosphericScaleHeightMeters = 8'400.0;
    glm::vec3 voxelMatteAlbedoRgb{0.15f, 0.14f, 0.13f};
    std::vector<BolideClusterVoxelOffset> clusterVoxels;
    bool usesAuthoritativeRelief = true;
    bool impacted = false;
};

using ActiveBallisticEjectaVoxel = ballisticVoxels::ActiveBallisticVoxel;

using ProcessedBolideEventHistoryChannel =
    simulation::history::PagedHistoryChannel<std::uint64_t, bolideProcessedEventHistoryRecordsPerPage>;

// Runtime Day-Time bolide flight, permanent crater excavation ledger, and ballistic ejecta state.
struct LiveSurfaceBolideSystem {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t planetSeed = 0U;
    std::uint64_t forcedWatchEventIdentifier = 0U;
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double escapeVelocityMetersPerSecond = 11'186.0;
    ExactBolideTimestamp currentTimestamp{};
    simulation::time::TimeMode lastTimeMode = simulation::time::TimeMode::DeepTime;
    std::vector<ActiveIncomingBolide> incomingBolides;
    std::vector<ActiveBallisticEjectaVoxel> ejectaVoxels;
    ProcessedBolideEventHistoryChannel processedImpactEventIdentifiers{};
    std::unordered_set<std::uint64_t> processedImpactEventIdentifierIndex{};
    std::shared_ptr<const LiveBolideCraterLedger> craterLedger;
    simulation::history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t visualRevision = 0U;
    bool initialized = false;
};

struct ActiveInboundBolideWarning {
    UpcomingBolideForecast forecast{};
    double remainingSeconds = 0.0;
    double surfaceDistanceMeters = 0.0;
};

} // namespace derivean::engine::surfaceBolides
