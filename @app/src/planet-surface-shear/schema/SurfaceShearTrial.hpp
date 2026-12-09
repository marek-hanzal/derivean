#pragma once

#include "viscous-shear-travel/schema/ViscousShearTravel.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceShearTrial {
    std::optional<double> fractureAgeSeconds;
    simulation::viscousShearTravel::ViscousShearTravel travel{};
    double elapsedSeconds = 0.0;
    bool running = false;
};

} // namespace derivean::application
