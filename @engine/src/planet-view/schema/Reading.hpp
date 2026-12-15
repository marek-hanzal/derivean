#pragma once

#include "thermodynamics/schema/ComponentPhases.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::planetView {

struct Reading {
    bool occupied = false;
    bool isCentralCore = false;
    world::Vector3Double positionMeters{};
    world::Vector3Double unitDirection{1.0, 0.0, 0.0};
    std::uint32_t columnIndex = 0U;
    std::uint32_t cellIndex = 0U;
    std::uint32_t layerIndex = 0U;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double radiusMeters = 0.0;
    double surfaceRadiusMeters = 0.0;
    double depthBelowSurfaceMeters = 0.0;
    double signedHeightMeters = 0.0;
    double temperatureKelvin = 0.0;
    double pressurePascals = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double massKilograms = 0.0;
    double volumeCubicMeters = 0.0;
    double ironMassFraction = 0.0;
    double silicateMassFraction = 0.0;
    double liquidMassFraction = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    world::Vector3Double gravityAccelerationMetersPerSecondSquared{};
    std::vector<simulation::thermodynamics::ComponentPhases> components;
};

} // namespace derivean::engine::planetView
