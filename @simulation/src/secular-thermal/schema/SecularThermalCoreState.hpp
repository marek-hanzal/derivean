#pragma once

namespace derivean::simulation::secularThermal {

struct SecularThermalCoreState {
    double coreMantleBoundaryTemperatureKelvin = 0.0;
    double innerCoreRadiusMeters = 0.0;
    double innerCoreMassKilograms = 0.0;
    double coreMantleBoundaryTotalPowerWatts = 0.0;
    double coreEnthalpyJoules = 0.0;
    double initialCoreEnthalpyJoules = 0.0;
};

} // namespace derivean::simulation::secularThermal
