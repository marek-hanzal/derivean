#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::crustalTectonics {

// Persistent per-Voronoi-column surface emplacement, orogenic, rift, and brittle-damage morphology memory.
struct ColumnMorphologyState {
    double cumulativeVolcanicVolumeCubicMeters = 0.0;
    double cumulativeVolcanicDepositMeters = 0.0;
    core::Vector3Double volcanicVentDirectionUnit{};
    double cumulativeThrustUpliftMeters = 0.0;
    double cumulativeRiftSubsidenceMeters = 0.0;
    double accumulatedPlasticStrain = 0.0;

    bool operator==(const ColumnMorphologyState&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
