#pragma once

#include "atmosphere-state/fn/OxidizeOrBuryDestroyedVegetationCarbon.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-impacts/schema/BasinQuadratureSummary.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts::detail {

[[nodiscard]] BasinQuadratureSummary sampleResolvedBasinFootprintQuadrature(
    const planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace);

// Clears living vegetation carbon on one destroyed column (bolide excavation or shock incineration), oxidizing it to
// atmospheric CO2 when O2 is present and refreshing hydrostatic Dalton partial pressures when atmosphere is enabled.
inline double oxidizeOrBuryColumnDestroyedVegetationCarbon(planetColumns::PlanetColumns& columns,
                                                           std::uint32_t cellIndex,
                                                           bool refreshHydrostaticPressures = true) noexcept {
    if (cellIndex >= columns.vegetationCarbonMassKilograms.size()) {
        return 0.0;
    }
    const double destroyedCarbonKilograms = columns.vegetationCarbonMassKilograms[cellIndex];
    if (!(destroyedCarbonKilograms > 0.0)) {
        return 0.0;
    }
    columns.vegetationCarbonMassKilograms[cellIndex] = 0.0;
    const double oxidizedCarbonKilograms =
        atmosphereState::oxidizeOrBuryDestroyedVegetationCarbon(columns.atmosphere, destroyedCarbonKilograms);
    if (refreshHydrostaticPressures && oxidizedCarbonKilograms > 0.0 && columns.parameters.enableAtmosphere) {
        const double gravityMetersPerSecondSquared =
            std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
        const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
        const double surfaceAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
        const double referenceTemperatureKelvin =
            cellIndex < columns.surfaceTemperatureKelvin.size()
                ? std::clamp(columns.surfaceTemperatureKelvin[cellIndex], 50.0, 6000.0)
                : 288.0;
        columnAtmosphere::refreshHydrostaticAtmosphereState(columns.atmosphere, gravityMetersPerSecondSquared,
                                                            surfaceAreaSquareMeters, referenceTemperatureKelvin);
    }
    return oxidizedCarbonKilograms;
}

} // namespace derivean::simulation::columnImpacts::detail
