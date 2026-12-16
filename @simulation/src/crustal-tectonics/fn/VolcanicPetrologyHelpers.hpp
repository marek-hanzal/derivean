#pragma once

#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "crustal-tectonics/fn/VolcanicSpeciesCatalog.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <map>
#include <span>

namespace derivean::simulation::crustalTectonics {

// Conservatively transfers extracted melt from sourceSpeciesMasses to surfaceSpeciesMasses in dense form,
// applying data-driven partial-melt differentiation strictly from pre-indexed MaterialEquationOfState catalog entries.
void depositDenseExtractedMeltWithDifferentiation(const VolcanicSpeciesCatalog& catalog,
                                                  std::span<double> sourceSpeciesMasses,
                                                  std::span<double> surfaceSpeciesMasses, std::uint32_t speciesSlot,
                                                  double deltaMeltMass, double sourcePressurePascals,
                                                  std::span<double> depositedMassBySpeciesOut) noexcept;

// Summarizes ascending mobile fluid composition and EOS rheology directly from pre-indexed dense deposited masses.
void populateSurfaceFluidSourceRecordFromDense(crustalSurface::SurfaceFluidSourceRecord& record,
                                               std::uint32_t mantleColumnIndex, const VolcanicSpeciesCatalog& catalog,
                                               std::span<const double> depositedMassBySpecies,
                                               double emergingFluidVolumeCubicMeters,
                                               double netRadialVolumeDeltaCubicMeters, double basalReturnFraction,
                                               double sourceFluidTemperatureKelvin,
                                               double remainingCoolingDurationSeconds) noexcept;

// Summarizes ascending mobile fluid composition, geometric-mean liquid viscosity, phase boundaries, density,
// and exsolved volatile volume directly from MaterialEquationOfState properties into a material-agnostic source record.
void populateSurfaceFluidSourceRecord(crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
                                      const std::map<std::uint32_t, double>& depositedMassBySpecies,
                                      std::span<const thermodynamics::ComponentLaw> laws,
                                      double emergingFluidVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
                                      double basalReturnFraction, double sourceFluidTemperatureKelvin,
                                      double remainingCoolingDurationSeconds) noexcept;

} // namespace derivean::simulation::crustalTectonics
