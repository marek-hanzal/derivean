#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-tectonics/fn/GatherCrustalAdvectionTransfers.hpp"
#include "column-tectonics/fn/PreserveMarineSeaIcePoreFluidReturn.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

inline void recordSubductedAdvectionVolatiles(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double cellArea,
    double safeCationEnthalpyPerKilogram, const columnStratigraphy::ColumnAdvectionStratigraphyOutput& advectionResult,
    CellAdvectionTransferTotals& totals, world::CompensatedSum& localSubductedCarbonate,
    world::CompensatedSum& localSubductedEvaporite, world::CompensatedSum& localSubductedPoreFluid,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localSurfaceExchange,
    world::CompensatedSum& localDeltaVolatileEnergy) noexcept {
    if (advectionResult.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0) {
        const double subductedCarbonate =
            advectionResult.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
        const double freedCalciumOxide =
            subductedCarbonate * atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;
        const double cationEnergy = std::max(0.0, freedCalciumOxide * safeCationEnthalpyPerKilogram);
        totals.mantleDeltaKilograms += freedCalciumOxide;
        totals.mantleEnergyDeltaJoules += cationEnergy;
        if (cationEnergy > 0.0) {
            world::accumulate(localDeltaVolatileEnergy, -cationEnergy);
        }
        world::accumulate(localSubductedCarbonate, subductedCarbonate);
    }
    if (advectionResult.subductedEvaporiteMassPerAreaKilogramsPerSquareMeter > 0.0) {
        world::accumulate(localSubductedEvaporite,
                          advectionResult.subductedEvaporiteMassPerAreaKilogramsPerSquareMeter * cellArea);
    }
    if (advectionResult.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
        const double subductedFluidMass =
            advectionResult.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
        if (columns.parameters.enableAtmosphere) {
            world::accumulate(localSubductedPoreFluid, subductedFluidMass);
        } else {
            returnLiberatedPoreFluidPreservingMarineSeaIce(columns, columnIndex, subductedFluidMass);
        }
    }
    localSurfaceExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
        .dissolvedCarbonateSoluteMassKilograms =
            advectionResult.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
        .dissolvedSilicaSoluteMassKilograms =
            advectionResult.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
        .dissolvedHaliteSaltMassKilograms =
            advectionResult.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
    });
}

} // namespace derivean::simulation::columnTectonics::detail
