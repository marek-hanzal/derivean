#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

void summarizeSecularThermalPlanet(SecularThermalPlanetState& state, bool captureInitialEnergy) noexcept {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        state.grid->totalSurfaceAreaSquareMeters <= 0.0) {
        return;
    }

    const auto& grid = *state.grid;
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;

    double mantleTemperatureSum = 0.0;
    double surfaceTemperatureSum = 0.0;
    double geothermalPowerSum = 0.0;
    double corePowerSum = 0.0;
    double meltFractionSum = 0.0;
    double mantleAndSkinEnergyJoules = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto& cell = state.cells[cellIndex];
        mantleTemperatureSum += cell.mantlePotentialTemperatureKelvin * area;
        surfaceTemperatureSum += cell.surfaceTemperatureKelvin * area;
        geothermalPowerSum += cell.geothermalHeatFluxWattsPerSquareMeter * area;
        corePowerSum += cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter * area;
        meltFractionSum += cell.mantleMeltFraction * area;
        mantleAndSkinEnergyJoules +=
            (cell.mantleColumnEnthalpyJoulesPerSquareMeter +
             surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * cell.surfaceTemperatureKelvin) * area;
    }

    state.meanMantlePotentialTemperatureKelvin = mantleTemperatureSum * inverseTotalArea;
    state.meanSurfaceTemperatureKelvin = surfaceTemperatureSum * inverseTotalArea;
    state.totalGeothermalPowerWatts = geothermalPowerSum;
    state.meanGeothermalHeatFluxWattsPerSquareMeter = geothermalPowerSum * inverseTotalArea;
    state.meanMantleMeltFraction = meltFractionSum * inverseTotalArea;
    state.core.coreMantleBoundaryTotalPowerWatts = corePowerSum;

    auto interiorConfiguration = state.configuration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
    state.radiogenicPowerWatts = mantleTotalMassKilograms *
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, state.elapsedSeconds);

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    const double solarAgeSeconds = state.configuration.enableEvolvingSolarConstant ? state.elapsedSeconds : 0.0;
    state.solarConstantWattsPerSquareMeter =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, solarAgeSeconds).solarConstantWattsPerSquareMeter;

    const double elapsedYears = state.elapsedSeconds / chronology::secondsPerJulianYear;
    state.isMagmaOceanLockedUp = state.meanMantleMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears.has_value()) {
        state.magmaOceanLockupAgeYears = elapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears.has_value()) {
        state.innerCoreNucleationAgeYears = elapsedYears;
    }

    const double currentTotalEnergyJoules = mantleAndSkinEnergyJoules + state.core.coreEnthalpyJoules;
    if (captureInitialEnergy) {
        state.ledger.initialTotalEnergyJoules = currentTotalEnergyJoules;
        state.core.initialCoreEnthalpyJoules = state.core.coreEnthalpyJoules;
    }
    state.ledger.currentTotalEnergyJoules = currentTotalEnergyJoules;

    const double storedEnergyChangeJoules =
        state.ledger.currentTotalEnergyJoules - state.ledger.initialTotalEnergyJoules;
    const double netExternalInputJoules =
        state.ledger.cumulativeRadiogenicEnergyJoules +
        state.ledger.cumulativeSolarAbsorbedEnergyJoules -
        state.ledger.cumulativeRadiatedEnergyJoules;
    state.ledger.energyBalanceResidualJoules = storedEnergyChangeJoules - netExternalInputJoules;

    const double energyScaleJoules = std::max({
        std::abs(state.ledger.initialTotalEnergyJoules),
        std::abs(state.ledger.cumulativeRadiatedEnergyJoules),
        std::abs(state.ledger.cumulativeRadiogenicEnergyJoules),
        std::abs(state.ledger.cumulativeSolarAbsorbedEnergyJoules),
        1.0,
    });
    state.ledger.relativeEnergyBalanceResidual =
        state.ledger.energyBalanceResidualJoules / energyScaleJoules;
    state.ledger.energyBalanceWithinTolerance =
        std::isfinite(state.ledger.energyBalanceResidualJoules) &&
        std::isfinite(state.ledger.relativeEnergyBalanceResidual) &&
        std::abs(state.ledger.relativeEnergyBalanceResidual) <= secularEnergyBalanceRelativeTolerance;
}

} // namespace derivean::simulation::secularThermal
