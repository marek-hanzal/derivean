#pragma once
#include "gravity/schema/GravitySample.hpp"
#include "matter/schema/PointProperties.hpp"
#include "planet-view/schema/MaterialObservation.hpp"
#include "planet-view/schema/NeighborhoodReading.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Reading {
    world::SurfaceReference reference;
    world::Vector3Double positionMeters;
    double signedHeightMeters;
    std::optional<double> depthMeters;
    std::optional<world::PointProperties> material;
    std::optional<simulation::thermodynamics::ThermodynamicState> state;
    std::optional<double> ironMassPercent;
    std::optional<double> liquidMassPercent;
    std::optional<double> meanGravityMetersPerSecondSquared;
    simulation::gravity::GravitySample gravity;
    double gravityMetersPerSecondSquared;
    std::vector<world::SurfaceCrossing> crossings;
    std::vector<NeighborhoodReading> neighborhoods;
    std::optional<world::Vector3Double> velocityMetersPerSecond{};
    std::optional<MaterialObservation> trackedMaterial{};
};
} // namespace derivean::engine::planetView
