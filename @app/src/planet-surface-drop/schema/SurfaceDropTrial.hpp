#pragma once

#include "vertical-drop/schema/VerticalDropReading.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceDropTrial {
    std::optional<double> siteFractureAgeSeconds;
    simulation::verticalDrop::VerticalDropReading fall{};
    double elapsedSeconds = 0.0;
    double initialBondEnergyJoules = 0.0;
    double actuatorWorkJoules = 0.0;
    double fractureWorkJoules = 0.0;
    bool falling = false;
};

} // namespace derivean::application
