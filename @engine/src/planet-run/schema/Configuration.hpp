#pragma once

#include "planet-initialization/schema/PhysicsStage.hpp"

#include <cstdint>

namespace derivean::engine::planetRun {

struct Configuration {
    std::uint64_t seed = 42U;
    // Geodesic icosahedral subdivision level: 3 -> 642 cols, 4 -> 2,562 cols, 5 -> 10,242 cols (production default,
    // paired with L=7 = 163,842 2D crustal surface cells; 1 -> 42 for fast tests).
    unsigned surfaceRefinements = 5U;
    // Deep Time spans 4 568 000 000 Julian years. Each default interval covers 1 000 000 Julian years.
    std::uint64_t stepCount = 4568U;
    std::uint64_t targetStep = 0U;
    double mixingAmplitude = 0.05;
    double massKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double potentialTemperatureKelvin = 2400.0;
    simulation::planetInitialization::PhysicsStage physicsStage =
        simulation::planetInitialization::PhysicsStage::FullImpacts;

    bool operator==(const Configuration&) const = default;
};

} // namespace derivean::engine::planetRun
