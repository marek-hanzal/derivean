#pragma once
#include "planet-diagnostics/schema/MassWeightedRange.hpp"

namespace derivean::engine::planetDiagnostics {
// Committed occupied-volume S04 model estimates, with each owner's S01 mass as its weight.
struct PlanetThermodynamics {
    MassWeightedRange temperatureKelvin;
    MassWeightedRange pressurePascals;
    double liquidMassKilograms;
    double coveredMassKilograms;
    double liquidMassFraction;
};
} // namespace derivean::engine::planetDiagnostics
