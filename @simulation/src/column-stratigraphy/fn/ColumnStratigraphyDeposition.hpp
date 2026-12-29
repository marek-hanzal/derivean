#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/StratigraphicDepositionOutput.hpp"
#include "column-stratigraphy/schema/StratigraphicDepositionRequest.hpp"

#include <cstddef>

namespace derivean::simulation::columnStratigraphy {

// Deposits conserved solid material onto the exposed top of a column (unit activeUnitCount - 1), saturating freshly
// deposited subaqueous pore space conservatively from available unfrozen surface water and ambient dissolved surface
// solute reservoirs using data-driven geochemical saturation caps, opening a new horizon on lithological regime
// transitions or post-erosion unconformities, and merging the two deepest compatible basement units deterministically
// if already at capacity 16. Returns exact withdrawn surface water and solute areal mass densities [kg/m^2].
StratigraphicDepositionOutput depositOntoColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                            const StratigraphicDepositionRequest& request) noexcept;

// Emplaces crystalline mafic or felsic magma strictly at the base of the crust (Moho, unit 0) for underplating,
// deep plutonic batholith accretion, and lower-crustal Poiseuille inflow, leaving overlying sedimentary cover intact.
void emplaceBasalCrustIntoColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                             double addedMaficMassPerAreaKilogramsPerSquareMeter,
                                             double addedFelsicMassPerAreaKilogramsPerSquareMeter,
                                             float emplacementTimeGigayears = 0.0F,
                                             std::uint64_t causalHistoryEventIdentifier = 0U) noexcept;

// Converts thickened basal mafic crust in units 0..k into felsic plutonic rock (partial melting / Archean TTG) and
// returns dense restite to mantle, leaving overlying sedimentary units untouched.
void convertBasalMaficToFelsicInColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                   double removedMaficMassPerAreaKilogramsPerSquareMeter,
                                                   double addedFelsicMassPerAreaKilogramsPerSquareMeter,
                                                   float conversionTimeGigayears = 0.0F) noexcept;

} // namespace derivean::simulation::columnStratigraphy
