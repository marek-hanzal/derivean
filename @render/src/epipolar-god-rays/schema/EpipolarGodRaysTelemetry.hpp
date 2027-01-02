#pragma once

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"

#include <cstdint>

namespace derivean::render::epipolarGodRays {

// Live telemetry snapshot for Yusov (SIGGRAPH 2013) Epipolar Sampling volumetric light shafts.
struct EpipolarGodRaysTelemetry {
    double epipolarGodRaysPassMilliseconds = 0.0;
    double epipolarRaymarchedSampleFraction = 0.0;
    bool epipolarGodRaysActive = false;
    std::uint32_t raymarchedSampleCount = 0U;
    std::uint32_t discontinuitySampleCount = 0U;
    std::uint32_t totalEpipolarSampleCount = epipolarTotalSampleCount;
    std::uint32_t textureAllocationCount = 0U;
};

} // namespace derivean::render::epipolarGodRays
