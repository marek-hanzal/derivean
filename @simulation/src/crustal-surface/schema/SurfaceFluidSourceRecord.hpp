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

// Distinguishes instantaneous timestamped fluid emplacement (e.g. bolide impact melt sheets whose remaining
// cooling/spreading duration can legitimately be 0.0 at a step boundary) from continuous volcanic interval flux
// whose remaining cooling duration carries the substep-invariant continuous-flux first time moment.
enum class SurfaceFluidSourceTimingMode : std::uint8_t {
    instantaneousTimestamp = 0U,
    continuousIntervalFlux = 1U,
};

// Strictly material-agnostic fluid emergence record for L_surface surface fluid transport.
// Populated from equation-of-state properties for any ascending or surface-fed mobile fluid phase
// (silicate melts, aqueous fluids, cryomagmas) with zero species-name checks.
struct SurfaceFluidSourceRecord {
    std::uint32_t mantleColumnIndex = 0U;
    // Cold-reference 2D stratigraphic refractory rock volume [m^3] = sum_s (m_s / rho_s,ref) entering surface flow.
    // Strictly excludes volatile volume, hydrous phase volume, and 3D hot liquid thermal/melting expansion.
    double emergingFluidVolumeCubicMeters = 0.0;
    // Actual 3D hot liquid + volatile volume extracted from upper mantle K-2 [m^3] (for 3D radial accounting).
    double extractedThreeDimensionalVolumeCubicMeters = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double basalReturnFraction = 0.0;
    double sourceFluidTemperatureKelvin = 0.0;
    // Unspecified (std::nullopt) defaults to full stepDurationSeconds; explicit 0.0 on an instantaneousTimestamp event
    // means zero post-emergence spreading time (in-place emplacement without backward-in-time transport).
    std::optional<double> remainingCoolingDurationSeconds = std::nullopt;
    SurfaceFluidSourceTimingMode timingMode = SurfaceFluidSourceTimingMode::instantaneousTimestamp;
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
