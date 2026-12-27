#pragma once

#include "planet-diagnostics/schema/MassWeightedRange.hpp"

namespace derivean::engine::planetDiagnostics {

// Committed planetary column & core thermodynamic summaries weighted by conserved reservoir mass.
struct PlanetThermodynamics {
    MassWeightedRange temperatureKelvin;
    MassWeightedRange pressurePascals;
    double liquidMassKilograms = 0.0;
    double coveredMassKilograms = 0.0;
    double liquidMassFraction = 0.0;
};

} // namespace derivean::engine::planetDiagnostics
