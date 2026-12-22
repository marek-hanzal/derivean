#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <array>
#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <unordered_set>
#include <vector>

namespace derivean::simulation::history {
class CausalHistoryLedger;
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

struct ActiveBallisticEjectaVoxel {
    ExactBolideTimestamp launchTimestamp{};
    ExactBolideTimestamp sourceImpactTimestamp{};
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 launchVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 gravityAccelerationWorldMetersPerSecondSquared{0.0, 0.0, 0.0};
    glm::dvec3 targetWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 worldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 worldVelocityMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 chartUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    glm::quat voxelGridOrientation{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec3 spinAxisUnit{0.0f, 1.0f, 0.0f};
    float spinAngleRadians = 0.0f;
    float spinRateRadiansPerSecond = 0.0f;
    float voxelEdgeMeters = 0.25f;
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 1600.0f;
    float temperatureKelvin = 1600.0f;
    float ambientTemperatureKelvin = 290.0f;
    double radiativeCoolingRateCoefficient = 0.0;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    double launchDelaySeconds = 0.0;
    double ageSeconds = 0.0;
    double flightDurationSeconds = 0.0;
    double maximumLifetimeSeconds = 40.0;
    std::int32_t targetBaseCellX = 0;
    std::int32_t targetBaseCellY = 0;
    std::uint8_t targetSpanCells = 1U;
    std::array<float, 16U> targetCellAddedHeightMeters{};
    double physicalVolumeCubicMeters = 0.0;
    std::uint32_t materialSeed = 0U;
    std::uint8_t bounceCount = 0U;
    std::uint64_t causeHistoryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::size_t pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
    glm::vec3 secondaryMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    float secondaryInitialTemperatureKelvin = 0.0f;
    float secondaryTemperatureKelvin = 0.0f;
    bool pendingLiquidAbsorption = false;
    bool settled = false;
    bool isMacroStreamEvent = false;
};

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
