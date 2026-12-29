#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Read-only live DayTime surficial event overlay applied orthogonally on top of committed WorldArchetypeContext.
struct LiveArchetypeEvents {
    double livePrecipitationRateMetersPerSecond = 0.0;
    double liveDepositedThicknessMeters = 0.0;
    double liveThermalFluxWattsPerSquareMeter = 0.0;
    double liveSnowMassDeltaKilogramsPerSquareMeter = 0.0;
    double liveMoistureDeltaFraction = 0.0;
    double liveFlowVelocityMetersPerSecond = 0.0;
    bool hasLiveDepositedMaterialOverride = false;
    glm::vec3 liveDepositedLinearAlbedoRgb{0.0f, 0.0f, 0.0f};
    float liveDepositedRoughness = 0.85f;
    std::uint64_t eventRevision = 0U;

    bool operator==(const LiveArchetypeEvents&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
