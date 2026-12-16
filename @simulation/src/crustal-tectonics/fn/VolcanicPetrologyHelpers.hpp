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

// Summarizes the erupted volcanic magma composition, geometric-mean melt viscosity, phase boundaries, density,
// and exsolved volcanic volatile condensate volume directly from MaterialEquationOfState properties.
void populateVolcanicEruptionRecord(VolcanicColumnEruptionRecord& record, std::uint32_t columnIndex,
                                    const std::map<std::uint32_t, double>& depositedMassBySpecies,
                                    std::span<const thermodynamics::ComponentLaw> laws, double eruptedVolumeCubicMeters,
                                    double magmaTemperatureKelvin, double remainingCoolingDurationSeconds) noexcept;

} // namespace derivean::simulation::crustalTectonics
