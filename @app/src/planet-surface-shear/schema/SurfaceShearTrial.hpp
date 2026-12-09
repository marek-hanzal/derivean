#pragma once

#include "planet-surface-shear/schema/SurfaceShearRun.hpp"
#include "shear-bond-fracture/schema/ShearBondLoading.hpp"
#include "viscous-shear-travel/schema/ViscousShearTravel.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceShearTrial {
    std::optional<double> fractureAgeSeconds;
    simulation::viscousShearTravel::ViscousShearTravel travel{};
    double elapsedSeconds = 0.0;
    bool running = false;
    SurfaceShearRun run = SurfaceShearRun::Flow;
    simulation::shearBondFracture::ShearBondLoading bond{};
    double followerDisplacementMeters = 0.0;
    double freeFollowerMomentumKilogramMetersPerSecond = 0.0;
};

} // namespace derivean::application
