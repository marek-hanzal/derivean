#pragma once

#include <array>
#include <cstdint>
#include <optional>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t maximumSurfaceFluidSpeciesCount = 8U;

// Volume-fraction entry for one refractory species inside an ascending mobile fluid mixture.
struct SurfaceFluidSpeciesComponent {
    std::uint8_t speciesKey = 0U;
    double volumeFraction = 0.0;

    bool operator==(const SurfaceFluidSpeciesComponent&) const = default;
};

// Strictly material-agnostic fluid emergence record for L_surface surface fluid transport.
// Populated from equation-of-state properties for any ascending or surface-fed mobile fluid phase
// (silicate melts, aqueous fluids, cryomagmas) with zero species-name checks.
struct SurfaceFluidSourceRecord {
    std::uint32_t mantleColumnIndex = 0U;
    double emergingFluidVolumeCubicMeters = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double basalReturnFraction = 0.0;
    double sourceFluidTemperatureKelvin = 0.0;
    // Unspecified (std::nullopt) defaults to full stepDurationSeconds; explicit 0.0 means zero post-emergence
    // spreading time (in-place emplacement without backward-in-time transport).
    std::optional<double> remainingCoolingDurationSeconds = std::nullopt;
    std::uint32_t dominantFluidComponent = 0U;
    std::uint32_t refractorySpeciesCount = 0U;
    std::array<SurfaceFluidSpeciesComponent, maximumSurfaceFluidSpeciesCount> refractorySpecies{};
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
