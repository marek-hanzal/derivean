#pragma once

#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <map>
#include <span>

namespace derivean::simulation::crustalTectonics {

struct ExtractedMeltDepositOutcome {
    double ascendedMassKilograms = 0.0;
    double returnedRestiteMassKilograms = 0.0;
    double ascendedRefractoryVolumeCubicMeters = 0.0;
};

// Conservatively transfers extracted melt from sourceSpeciesMasses to surfaceSpeciesMasses in dense form,
// applying data-driven partial-melt differentiation strictly from pre-indexed MaterialEquationOfState catalog entries
// and conservatively returning dense eclogitic/garnet restite to sourceSpeciesMasses (K-2) whenever defined.
[[nodiscard]] ExtractedMeltDepositOutcome depositDenseExtractedMeltWithDifferentiation(
    const BuoyantMeltSpeciesCatalog& catalog, std::span<double> sourceSpeciesMasses,
    std::span<double> surfaceSpeciesMasses, std::uint32_t speciesSlot, double deltaMeltMass,
    double sourcePressurePascals, std::span<double> depositedMassBySpeciesOut) noexcept;

// Summarizes ascending mobile fluid composition and EOS rheology directly from pre-indexed dense deposited masses.
// Sets record.emergingFluidVolumeCubicMeters strictly to cold-reference refractory rock volume (never 3D hot/volatile
// volume), while recording extractedThreeDimensionalVolumeCubicMeters separately.
void populateSurfaceFluidSourceRecordFromDense(
    crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<const double> depositedMassBySpecies,
    double extractedThreeDimensionalVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
    double basalReturnFraction, double sourceFluidTemperatureKelvin, double remainingCoolingDurationSeconds,
    crustalSurface::SurfaceFluidSourceTimingMode timingMode =
        crustalSurface::SurfaceFluidSourceTimingMode::continuousIntervalFlux) noexcept;

// Summarizes ascending mobile fluid composition, geometric-mean liquid viscosity, phase boundaries, density,
// and exsolved volatile volume directly from MaterialEquationOfState properties into a material-agnostic source record.
void populateSurfaceFluidSourceRecord(
    crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
    const std::map<std::uint32_t, double>& depositedMassBySpecies, std::span<const thermodynamics::ComponentLaw> laws,
    double extractedThreeDimensionalVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
    double basalReturnFraction, double sourceFluidTemperatureKelvin, double remainingCoolingDurationSeconds,
    crustalSurface::SurfaceFluidSourceTimingMode timingMode =
        crustalSurface::SurfaceFluidSourceTimingMode::instantaneousTimestamp) noexcept;

} // namespace derivean::simulation::crustalTectonics
