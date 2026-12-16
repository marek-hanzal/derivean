#pragma once

#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "crustal-tectonics/fn/VolcanicSpeciesCatalog.hpp"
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

struct VolcanicColumnOutcome {
    double eruptedMassKilograms = 0.0;
    double eruptedVolumeCubicMeters = 0.0;
    double returnedBasalVolumeCubicMeters = 0.0;
    double netRadialVolumeDeltaCubicMeters = 0.0;
    double clippedVolumeCubicMeters = 0.0;
    double eruptedMagmaTemperatureKelvin = 0.0;
    double remainingCoolingDurationSeconds = 0.0;
    double energyResidualJoules = 0.0;
    crustalSurface::SurfaceFluidSourceRecord surfaceFluidSource{};
    bool massTransferred = false;
};

// Parallel-safe dense-species integration for one independent column (mutates ONLY the caller's source/surface slices
// and this column's cell volumes/radii/internal energy).
[[nodiscard]] VolcanicColumnOutcome advanceVolcanicColumnWithDenseSpecies(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const VolcanicSpeciesCatalog& catalog, std::span<double> sourceSpeciesMassesKilograms,
    std::span<double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const VolcanicColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    VolcanicColumnScratch& scratch);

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
