#pragma once

#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <map>
#include <span>

namespace derivean::simulation::crustalTectonics {

// Conservatively transfers extracted melt from sourceCell to surfaceCell, applying data-driven partial-melt
// differentiation (parent -> partialMeltProductComponent) strictly from MaterialEquationOfState fields.
void depositExtractedMeltWithDifferentiation(world::MaterialFields& fields,
                                             std::span<const thermodynamics::ComponentLaw> laws,
                                             std::uint32_t sourceCell, std::uint32_t surfaceCell,
                                             std::uint32_t sourceComponent, double deltaMeltMass,
                                             double sourcePressurePascals,
                                             std::map<std::uint32_t, double>& depositedMassBySpeciesOut);

// Summarizes the ascending mobile fluid composition, geometric-mean liquid viscosity, phase boundaries, density,
// and exsolved volatile volume directly from MaterialEquationOfState properties into a material-agnostic source record.
void populateSurfaceFluidSourceRecord(crustalSurface::SurfaceFluidSourceRecord& record, std::uint32_t mantleColumnIndex,
                                      const std::map<std::uint32_t, double>& depositedMassBySpecies,
                                      std::span<const thermodynamics::ComponentLaw> laws,
                                      double emergingFluidVolumeCubicMeters, double netRadialVolumeDeltaCubicMeters,
                                      double basalReturnFraction, double sourceFluidTemperatureKelvin,
                                      double remainingCoolingDurationSeconds) noexcept;

} // namespace derivean::simulation::crustalTectonics
