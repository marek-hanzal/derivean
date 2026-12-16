#pragma once

#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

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
    double spinRateRadiansPerSecond = 1.2;
    double groundElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 950.0;
    glm::vec3 voxelMatteAlbedoRgb{0.15f, 0.14f, 0.13f};
    std::vector<BolideClusterVoxelOffset> clusterVoxels;
    bool impacted = false;
};

struct ActiveBallisticEjectaVoxel {
    glm::dvec3 worldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 worldVelocityMetersPerSecond{0.0, 0.0, 0.0};
    glm::vec3 spinAxisUnit{0.0f, 1.0f, 0.0f};
    float spinAngleRadians = 0.0f;
    float spinRateRadiansPerSecond = 0.0f;
    float voxelEdgeMeters = 0.25f;
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float temperatureKelvin = 1600.0f;
    float ambientTemperatureKelvin = 290.0f;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    double ageSeconds = 0.0;
    double maximumLifetimeSeconds = 40.0;
    std::uint32_t materialSeed = 0U;
    std::uint8_t bounceCount = 0U;
    bool settled = false;
};

// Runtime Day-Time bolide flight, permanent crater excavation ledger, and ballistic ejecta state.
struct LiveSurfaceBolideSystem {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t planetSeed = 0U;
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double escapeVelocityMetersPerSecond = 11'186.0;
    ExactBolideTimestamp currentTimestamp{};
    std::vector<ActiveIncomingBolide> incomingBolides;
    std::vector<ActiveBallisticEjectaVoxel> ejectaVoxels;
    std::vector<std::uint64_t> processedImpactEventIdentifiers;
    std::shared_ptr<const LiveBolideCraterLedger> craterLedger;
    std::uint64_t visualRevision = 0U;
    bool initialized = false;
};

struct ActiveInboundBolideWarning {
    UpcomingBolideForecast forecast{};
    double remainingSeconds = 0.0;
    double surfaceDistanceMeters = 0.0;
};

} // namespace derivean::engine::surfaceBolides
