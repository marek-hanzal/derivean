#pragma once
#include "thermodynamics/schema/SimonGlatzelCurve.hpp"
#include <cstdint>
#include <optional>

namespace derivean::simulation::thermodynamics {
// Murnaghan (1944) compression with Simon-Glatzel (1929) melting band.
// See docs/credits.md#universal-multi-material-equation-of-state.
struct MaterialEquationOfState {
    std::uint32_t component = 0;
    SimonGlatzelCurve solidus{};
    std::optional<SimonGlatzelCurve> liquidus{};
    double meltingBandKelvin = 50.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    double latentHeatOfFusionJoulesPerKilogram = 0.0;
    double referenceDensityKilogramsPerCubicMeter = 0.0;
    double referenceBulkModulusPascals = 0.0;
    double bulkModulusPressureDerivative = 0.0;
    double thermalExpansionCoefficientPerKelvin = 0.0;
    double meltingExpansionFraction = 0.0;
    double referenceTemperatureKelvin = 300.0;
    double maximumPressurePascals = 1.0e12;
    double maximumTemperatureKelvin = 20000.0;
};
} // namespace derivean::simulation::thermodynamics
