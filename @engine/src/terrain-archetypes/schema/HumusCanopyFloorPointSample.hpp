#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double humusCanopyFloorMinimumReliefMeters = 6.8;
inline constexpr double humusCanopyFloorChannelFloorBaseMeters = 8.8;

// Macro landform and drainage morphology sample for humus-mantled temperate hillslopes and incised streams.
struct HumusCanopyFloorPointSample {
    double reliefMeters = humusCanopyFloorChannelFloorBaseMeters;
    double channelFloorElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters;
    double gullyRimElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters + 11.5;
    double streamWaterMask = 0.0;
    double streamShallowFactor = 0.0;
    double gravelBarMask = 0.0;
    double tributaryBedMask = 0.0;
    double cutBankWallMask = 0.0;
    double gullyBankZoneMask = 0.0;
    double outerBendMask = 0.0;
    double moundKnollMask = 0.0;
    double cradlePitMask = 0.0;
    double moundSlumpMask = 0.0;
    double ridgeHeightFactor = 0.0;
    double swaleMoistureMask = 0.0;
    double aspectCoolnessMask = 0.5;
    double lateralDistanceFromChannelMeters = 0.0;
    double fluidSurfaceElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    glm::vec3 downhillDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    bool hasChannelWater = false;
};

} // namespace derivean::engine::terrainArchetypes::detail
