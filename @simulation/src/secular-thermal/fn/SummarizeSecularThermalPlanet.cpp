#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/UpdateSecularEnergyLedger.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::simulation::secularThermal {

void summarizeSecularThermalPlanet(SecularThermalPlanetState& state, bool captureInitialEnergy) {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        state.grid->totalSurfaceAreaSquareMeters <= 0.0) {
        return;
    }

    const auto& grid = *state.grid;
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;

    double mantleTemperatureSum = 0.0;
    double lowerMantleTemperatureSum = 0.0;
    double minimumMantleTemperature = state.cells.front().mantlePotentialTemperatureKelvin;
    double maximumMantleTemperature = minimumMantleTemperature;
    double surfaceTemperatureSum = 0.0;
    double crustTemperatureAreaSum = 0.0;
    double solidCrustAreaSum = 0.0;
    double geothermalPowerSum = 0.0;
    double mantleToCrustPowerSum = 0.0;
    double corePowerSum = 0.0;
    double meltFractionSum = 0.0;
    double mantleAndSkinEnergyJoules = 0.0;
    double totalMantleRadiogenicMassKilograms = 0.0;
    double totalCrustRadiogenicMassKilograms = 0.0;
    double maximumUpwelling = 0.0;
    double maximumDownwelling = 0.0;
    double upwellingAreaSum = 0.0;

    const bool hasCrustCells = state.crust.cells.size() == state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto& cell = state.cells[cellIndex];
        mantleTemperatureSum += cell.mantlePotentialTemperatureKelvin * area;
        lowerMantleTemperatureSum += cell.lowerMantlePotentialTemperatureKelvin * area;
        minimumMantleTemperature = std::min(minimumMantleTemperature, cell.mantlePotentialTemperatureKelvin);
        maximumMantleTemperature = std::max(maximumMantleTemperature, cell.mantlePotentialTemperatureKelvin);
        surfaceTemperatureSum += cell.surfaceTemperatureKelvin * area;
        geothermalPowerSum += cell.geothermalHeatFluxWattsPerSquareMeter * area;
        mantleToCrustPowerSum += cell.mantleToCrustHeatFluxWattsPerSquareMeter * area;
        corePowerSum += cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter * area;
        meltFractionSum += cell.mantleMeltFraction * area;
        totalMantleRadiogenicMassKilograms +=
            (cell.upperMantleRadiogenicMassPerSquareMeter + cell.lowerMantleRadiogenicMassPerSquareMeter) * area;
        double crustEnthalpy = 0.0;
        if (hasCrustCells) {
            const auto& crustCell = state.crust.cells[cellIndex];
            crustEnthalpy = crustCell.crustColumnEnthalpyJoulesPerSquareMeter;
            totalCrustRadiogenicMassKilograms +=
                crustEvolution::computeCrustRadiogenicMassPerSquareMeter(crustCell) * area;
            if (crustEvolution::hasSolidCrustTemperatureSample(crustCell)) {
                crustTemperatureAreaSum += crustCell.crustMeanTemperatureKelvin * area;
                solidCrustAreaSum += area;
            }
        }
        const double columnMantleEnthalpy =
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
        mantleAndSkinEnergyJoules +=
            (columnMantleEnthalpy + crustEnthalpy +
             surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * cell.surfaceTemperatureKelvin) *
            area;
        if (cell.mantleUpwellingVelocityMetersPerSecond > 0.0) {
            maximumUpwelling = std::max(maximumUpwelling, cell.mantleUpwellingVelocityMetersPerSecond);
            upwellingAreaSum += area;
        } else if (cell.mantleUpwellingVelocityMetersPerSecond < 0.0) {
            maximumDownwelling = std::max(maximumDownwelling, -cell.mantleUpwellingVelocityMetersPerSecond);
        }
    }

    state.meanMantlePotentialTemperatureKelvin = mantleTemperatureSum * inverseTotalArea;
    state.meanLowerMantlePotentialTemperatureKelvin = lowerMantleTemperatureSum * inverseTotalArea;
    state.mantlePotentialTemperatureContrastKelvin = maximumMantleTemperature - minimumMantleTemperature;
    state.meanSurfaceTemperatureKelvin = surfaceTemperatureSum * inverseTotalArea;
    state.meanCrustTemperatureKelvin = solidCrustAreaSum > 0.0 ? (crustTemperatureAreaSum / solidCrustAreaSum) : 0.0;
    state.totalGeothermalPowerWatts = geothermalPowerSum;
    state.meanGeothermalHeatFluxWattsPerSquareMeter = geothermalPowerSum * inverseTotalArea;
    state.meanMantleToCrustHeatFluxWattsPerSquareMeter = mantleToCrustPowerSum * inverseTotalArea;
    state.meanMantleMeltFraction = meltFractionSum * inverseTotalArea;
    state.core.coreMantleBoundaryTotalPowerWatts = corePowerSum;
    // RMS and peak horizontal mantle speeds are owned solely by commitMantleConvectionVelocityField /
    // solveMantleConvectionVelocityField so diagnostic summaries never mutate canonical substep-selection inputs.
    state.maximumMantleUpwellingVelocityMetersPerSecond = maximumUpwelling;
    state.maximumMantleDownwellingVelocityMetersPerSecond = maximumDownwelling;
    state.upwellingAreaFraction = upwellingAreaSum * inverseTotalArea;

    // Count distinct active mantle plume heads using mesh-independent physical geodesic separation
    // (non-maximum suppression over 1-ring SCVT local upwelling maxima sorted by upwelling strength).
    std::vector<std::size_t> candidatePlumeCells;
    const double minimumPlumeUpwelling = activePlumePeakUpwellingShareThreshold * maximumUpwelling;
    const double minimumPlumeTemperature =
        state.meanMantlePotentialTemperatureKelvin + activePlumeMinimumExcessTemperatureKelvin;
    if (maximumUpwelling > 0.0) {
        for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            if (cell.mantleUpwellingVelocityMetersPerSecond < minimumPlumeUpwelling ||
                cell.mantlePotentialTemperatureKelvin < minimumPlumeTemperature) {
                continue;
            }
            bool isLocalMaximum = true;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                const double neighborUpwelling = state.cells[neighborIndex].mantleUpwellingVelocityMetersPerSecond;
                if (neighborUpwelling > cell.mantleUpwellingVelocityMetersPerSecond ||
                    (neighborUpwelling == cell.mantleUpwellingVelocityMetersPerSecond && neighborIndex < cellIndex)) {
                    isLocalMaximum = false;
                    break;
                }
            }
            if (isLocalMaximum) {
                candidatePlumeCells.push_back(cellIndex);
            }
        }
    }
    std::sort(candidatePlumeCells.begin(), candidatePlumeCells.end(), [&](std::size_t first, std::size_t second) {
        const double firstUpwelling = state.cells[first].mantleUpwellingVelocityMetersPerSecond;
        const double secondUpwelling = state.cells[second].mantleUpwellingVelocityMetersPerSecond;
        return firstUpwelling != secondUpwelling ? (firstUpwelling > secondUpwelling) : (first < second);
    });
    const double minimumAngularSeparationRadians =
        grid.planetRadiusMeters > 0.0 ? (activePlumeMinimumSeparationMeters / grid.planetRadiusMeters) : 0.0;
    const double maximumDotProductForDistinctPlumes =
        std::cos(std::min(minimumAngularSeparationRadians, std::numbers::pi));
    std::vector<std::size_t> acceptedPlumeCells;
    for (const std::size_t candidateIndex : candidatePlumeCells) {
        const auto& candidateDirection = grid.cellDirections[candidateIndex];
        bool separatedFromAccepted = true;
        for (const std::size_t acceptedIndex : acceptedPlumeCells) {
            if (math::computeDotProduct(candidateDirection, grid.cellDirections[acceptedIndex]) >
                maximumDotProductForDistinctPlumes) {
                separatedFromAccepted = false;
                break;
            }
        }
        if (separatedFromAccepted) {
            acceptedPlumeCells.push_back(candidateIndex);
        }
    }
    state.activePlumeCount = static_cast<std::uint32_t>(acceptedPlumeCells.size());

    auto interiorConfiguration = state.configuration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
    const double instantaneousSpecificRadiogenicPower =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, state.elapsedSeconds);
    const double totalRadiogenicMass = totalMantleRadiogenicMassKilograms + totalCrustRadiogenicMassKilograms;
    state.mantleRadiogenicPowerWatts = totalMantleRadiogenicMassKilograms * instantaneousSpecificRadiogenicPower;
    state.crustRadiogenicPowerWatts = totalCrustRadiogenicMassKilograms * instantaneousSpecificRadiogenicPower;
    state.radiogenicPowerWatts = state.mantleRadiogenicPowerWatts + state.crustRadiogenicPowerWatts;
    state.radiogenicBalanceRelativeResidual =
        mantleTotalMassKilograms > 0.0 ? (totalRadiogenicMass - mantleTotalMassKilograms) / mantleTotalMassKilograms
                                       : 0.0;
    if (hasCrustCells) {
        for (auto& crustCell : state.crust.cells) {
            crustCell.crustRadiogenicHeatFluxWattsPerSquareMeter =
                crustCell.crustRadiogenicMassPerSquareMeter * instantaneousSpecificRadiogenicPower;
        }
    }

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    const double solarAgeSeconds = state.configuration.enableEvolvingSolarConstant ? state.elapsedSeconds : 0.0;
    state.solarConstantWattsPerSquareMeter =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, solarAgeSeconds).solarConstantWattsPerSquareMeter;

    const double elapsedYears = state.elapsedSeconds / chronology::secondsPerJulianYear;
    state.isMagmaOceanLockedUp =
        isPlanetarySurfaceLockedUp(state.meanMantleMeltFraction, state.magmaOceanLockupAgeYears.has_value(),
                                   state.crust.meanCrustThicknessMeters, state.meanCrustTemperatureKelvin);
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears.has_value()) {
        state.magmaOceanLockupAgeYears = elapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears.has_value()) {
        state.innerCoreNucleationAgeYears = elapsedYears;
    }

    const double currentTotalEnergyJoules = mantleAndSkinEnergyJoules + state.core.coreEnthalpyJoules;
    if (captureInitialEnergy) {
        state.core.initialCoreEnthalpyJoules = state.core.coreEnthalpyJoules;
    }
    finalizeSecularCumulativeLedger(state.ledger, currentTotalEnergyJoules, captureInitialEnergy);
}

} // namespace derivean::simulation::secularThermal
