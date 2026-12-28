#pragma once

namespace derivean::simulation::columnThermal {

// Pre-integrated radiogenic and solar forcing parameters for one thermal substep.
struct ThermalSubstepForcing {
    double beginSeconds = 0.0;
    double endSeconds = 0.0;
    double durationSeconds = 0.0;
    double bulkSilicateRadiogenicJoulesPerKilogram = 0.0;
    double basaltRadiogenicJoulesPerKilogram = 0.0;
    double felsicRadiogenicJoulesPerKilogram = 0.0;
    double depletedMantleRadiogenicJoulesPerKilogram = 0.0;
    double crustalRadiogenicScaleFactor = 1.0;
    double solarConstantWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::columnThermal
