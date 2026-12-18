#pragma once

#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"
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
struct BuoyantMeltColumnContext {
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
    double surfaceSkinTemperatureKelvin = 0.0;
    // Authoritative 2D crustal column thickness [m] projected from L_surface (negative falls back to 3D K-1 crust).
    double authoritativeCrustThicknessMeters = -1.0;
    // Authoritative 2D lower-crust component [m] subject to Airy basal return (negative defaults to full thickness).
    double authoritativeLowerCrustThicknessMeters = -1.0;
    // Authoritative 2D crustal column mean density [kg/m^3] for Ryan (1987) melt-vs-crust neutral buoyancy
    // (non-positive derives density directly from 3D K-1 surface species/state).
    double authoritativeCrustDensityKilogramsPerCubicMeter = -1.0;
    // Optional explicit substep override for N=1 vs N=2 vs N=4 timing-invariance verification (0 = adaptive).
    std::uint32_t forcedSubstepCount = 0U;
};

struct BuoyantMeltColumnOutcome {
    double eruptedMassKilograms = 0.0;
    double eruptedVolumeCubicMeters = 0.0;
    double eruptedRefractoryVolumeCubicMeters = 0.0;
    double returnedRestiteMassKilograms = 0.0;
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
[[nodiscard]] BuoyantMeltColumnOutcome advanceBuoyantMeltColumnWithDenseSpecies(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<double> sourceSpeciesMassesKilograms,
    std::span<double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const BuoyantMeltColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    BuoyantMeltColumnScratch& scratch);

// Integrates buoyant Darcy partial-melt extraction strictly between adjacent layers (K-2 -> K-1) paired
// with local Airy isostatic basal crust return using adaptive per-column substeps and exact coupled
// mass-energy conservation.
[[nodiscard]] BuoyantMeltColumnOutcome advanceBuoyantMeltColumn(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const TectonicColumnDiagnostics& columnDiagnostics,
    const BuoyantMeltColumnContext& context, const CrustalTectonicsConfiguration& configuration);

} // namespace derivean::simulation::crustalTectonics
