#pragma once

#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalTectonics {

// Purely local per-column physical context for adjacent-layer volcanic ascent (K-2 -> K-1).
// Contains zero planetary mean/standard-deviation statistics and zero global mean-volume bounds.
struct VolcanicColumnContext {
    std::uint32_t columnIndex = 0U;
    std::uint32_t surfaceCellIndex = 0U;
    std::uint32_t primarySourceCellIndex = 0U;
    double radialUpwellingSpeedMetersPerSecond = 0.0;
    double sourceViscosityPascalSeconds = 0.0;
    double drivingStressPascals = 0.0;
    double conductiveCrustThicknessMeters = 0.0;
    double surfaceSolidFraction = 1.0;
    double peakLithosphericStrengthPascals = 0.0;
    double cohesionPascals = 0.0;
    double accumulatedPlasticStrain = 0.0;
    double totalPlanetMassKilograms = 0.0;
    double durationSeconds = 0.0;
};

struct VolcanicColumnEruptionRecord {
    std::uint32_t columnIndex = 0U;
    double eruptedVolumeCubicMeters = 0.0;
    double eruptedMagmaTemperatureKelvin = 0.0;
    double remainingCoolingDurationSeconds = 0.0;
    std::uint32_t dominantLavaComponent = 0U;
    double lavaLiquidViscosityPascalSeconds = 100.0;
    double lavaSolidusTemperatureKelvin = 1320.0;
    double lavaLiquidusTemperatureKelvin = 1520.0;
    double lavaDensityKilogramsPerCubicMeter = 2950.0;
    double lavaSpecificHeatCapacityJoulesPerKilogramKelvin = 1150.0;
    double lavaLatentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double lavaEmissivity = 0.92;
    std::uint32_t volatileComponent = 0U;
    double volatileExsolvedVolumeCubicMeters = 0.0;
    double volatileCondensationTemperatureKelvin = 0.0;
};

struct VolcanicColumnOutcome {
    double eruptedMassKilograms = 0.0;
    double eruptedVolumeCubicMeters = 0.0;
    double clippedVolumeCubicMeters = 0.0;
    double eruptedMagmaTemperatureKelvin = 0.0;
    double remainingCoolingDurationSeconds = 0.0;
    double energyResidualJoules = 0.0;
    VolcanicColumnEruptionRecord eruptionRecord{};
    bool massTransferred = false;
};

// Integrates buoyant Darcy partial-melt extraction strictly between adjacent layers (K-2 -> K-1) paired
// with local Airy isostatic basal crust return using adaptive per-column substeps and exact coupled
// mass-energy conservation.
[[nodiscard]] VolcanicColumnOutcome advanceVolcanicColumn(world::MaterialFields& fields,
                                                          std::span<const thermodynamics::ThermodynamicState> states,
                                                          std::span<const thermodynamics::ComponentLaw> laws,
                                                          const TectonicColumnDiagnostics& columnDiagnostics,
                                                          const VolcanicColumnContext& context,
                                                          const CrustalTectonicsConfiguration& configuration);

} // namespace derivean::simulation::crustalTectonics
