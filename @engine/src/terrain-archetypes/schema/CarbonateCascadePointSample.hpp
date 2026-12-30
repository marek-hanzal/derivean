#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double carbonateCascadeBaseFloorMeters = 10.5;
inline constexpr double carbonateCascadeMinimumReliefMeters = 8.5;

// Macro landform and rimstone hydrology morphology sample for stepped carbonate cascade corridors.
struct CarbonateCascadePointSample {
    double reliefMeters = carbonateCascadeBaseFloorMeters;
    double cascadeFloorElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double corridorInteriorMask = 0.0;
    double poolWaterMask = 0.0;
    double poolShallowRimFactor = 0.0;
    double travertineRimMask = 0.0;
    double damCurtainWallMask = 0.0;
    double spillwayWaterfallMask = 0.0;
    double waterfallSplashMask = 0.0;
    double rimstoneLipElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double flutePhase = 0.5;
    double poolToneSeed = 0.5;
    double effectiveUpslopeMeters = 0.0;
    double lateralNormalizedDistance = 0.0;
    double fluidSurfaceElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    glm::vec3 downhillDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    bool hasChannelWater = false;
};

} // namespace derivean::engine::terrainArchetypes::detail
