#pragma once

#include "gravity/schema/GravityMechanics.hpp"
#include "matter/schema/MatterSnapshot.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::planetInitialization {

struct InitializedPlanet {
    world::MatterView matter;
    std::vector<thermodynamics::ThermodynamicState> material;
    gravity::GravityMechanics mechanics;
    double totalMassKilograms = 0.0;
    double totalIronMassKilograms = 0.0;
    double totalSilicateMassKilograms = 0.0;
    double totalSulfurMassKilograms = 0.0;
    double surfaceRadiusMeters = 0.0;
    double centralPressurePascals = 0.0;
    double centralTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::planetInitialization
