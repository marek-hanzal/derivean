#pragma once

#include <cstdint>

namespace derivean::simulation::crustalSurface {

// Strictly material-agnostic fluid emergence record for L_surface surface fluid transport.
// Populated from equation-of-state properties for any ascending or surface-fed mobile fluid phase
// (silicate melts, aqueous fluids, cryomagmas) with zero species-name checks.
struct SurfaceFluidSourceRecord {
    std::uint32_t mantleColumnIndex = 0U;
    double emergingFluidVolumeCubicMeters = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double basalReturnFraction = 0.0;
    double sourceFluidTemperatureKelvin = 0.0;
    double remainingCoolingDurationSeconds = 0.0;
    std::uint32_t dominantFluidComponent = 0U;
    double liquidViscosityPascalSeconds = 100.0;
    double solidusTemperatureKelvin = 1320.0;
    double liquidusTemperatureKelvin = 1520.0;
    double fluidDensityKilogramsPerCubicMeter = 2950.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1150.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double thermalEmissivity = 0.92;
    std::uint32_t condensableVolatileComponent = 0U;
    double exsolvedVolatileVolumeCubicMeters = 0.0;
    double volatileCondensationTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::crustalSurface
