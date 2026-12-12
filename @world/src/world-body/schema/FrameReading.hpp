#pragma once
#include "world-frame/schema/MaterialFrame.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <optional>

namespace derivean::world {

struct FrameReading {
    MaterialFrame frame;
    MetricCube local;
    double roundTripErrorMeters{};
    std::optional<double> localVolumeFraction;
    bool sameCenterMaterial{};
};

} // namespace derivean::world
