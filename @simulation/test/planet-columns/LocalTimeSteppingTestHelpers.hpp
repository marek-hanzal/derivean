// Shared fixture builders and < 1e-14 conservation / 1T == NT parity verifiers for Issue #876 active-set LTS tests.
#pragma once

#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::test::localTimeSteppingSupport {

[[nodiscard]] inline double computeRelativeDrift(double beforeValue, double afterValue) noexcept {
    const double denominator = std::max({std::abs(beforeValue), std::abs(afterValue), 1.0});
    return std::abs(afterValue - beforeValue) / denominator;
}

inline void verifyConservationWithinTolerance(int& failures, const char* label,
                                              const planetColumns::PlanetColumnBalance& beforeBalance,
                                              const planetColumns::PlanetColumnBalance& afterBalance,
                                              double relativeTolerance = 1.0e-14) {
    const double totalMassDrift =
        computeRelativeDrift(beforeBalance.totalMassKilograms, afterBalance.totalMassKilograms);
    const double silicateBefore = beforeBalance.basaltMassKilograms + beforeBalance.felsicMassKilograms +
                                  beforeBalance.mantleMassKilograms + beforeBalance.boundCarbonateCationMassKilograms +
                                  beforeBalance.dissolvedSurfaceSilicaMassKilograms +
                                  beforeBalance.crustalPoreSilicaAndIronSoluteMassKilograms;
    const double silicateAfter = afterBalance.basaltMassKilograms + afterBalance.felsicMassKilograms +
                                 afterBalance.mantleMassKilograms + afterBalance.boundCarbonateCationMassKilograms +
                                 afterBalance.dissolvedSurfaceSilicaMassKilograms +
                                 afterBalance.crustalPoreSilicaAndIronSoluteMassKilograms;
    const double rockMassDrift = computeRelativeDrift(silicateBefore, silicateAfter);
    const double ironBefore = beforeBalance.surfaceIronMassKilograms + beforeBalance.coreMassKilograms;
    const double ironAfter = afterBalance.surfaceIronMassKilograms + afterBalance.coreMassKilograms;
    const double ironMassDrift = computeRelativeDrift(ironBefore, ironAfter);
    const double waterDrift = computeRelativeDrift(beforeBalance.totalConservedWaterMassKilograms,
                                                   afterBalance.totalConservedWaterMassKilograms);
    const double carbonDioxideDrift = computeRelativeDrift(beforeBalance.totalConservedCarbonDioxideMassKilograms,
                                                           afterBalance.totalConservedCarbonDioxideMassKilograms);
    const double evaporiteDrift = computeRelativeDrift(beforeBalance.totalConservedEvaporiteSaltMassKilograms,
                                                       afterBalance.totalConservedEvaporiteSaltMassKilograms);
    const double totalEnergyDrift =
        computeRelativeDrift(beforeBalance.totalEnergyJoules, afterBalance.totalEnergyJoules);
    if (totalMassDrift > relativeTolerance || rockMassDrift > relativeTolerance || ironMassDrift > relativeTolerance ||
        waterDrift > relativeTolerance || carbonDioxideDrift > relativeTolerance ||
        evaporiteDrift > relativeTolerance || totalEnergyDrift > relativeTolerance) {
        std::fprintf(stderr,
                     "  [Conservation failure %s] totalMass=%.3e rock=%.3e iron=%.3e water=%.3e co2=%.3e evap=%.3e "
                     "energy=%.3e (tol=%.1e)\n",
                     label, totalMassDrift, rockMassDrift, ironMassDrift, waterDrift, carbonDioxideDrift,
                     evaporiteDrift, totalEnergyDrift, relativeTolerance);
    }
    requireSimulationCondition(failures,
                               totalMassDrift <= relativeTolerance && rockMassDrift <= relativeTolerance &&
                                   ironMassDrift <= relativeTolerance && waterDrift <= relativeTolerance &&
                                   carbonDioxideDrift <= relativeTolerance && evaporiteDrift <= relativeTolerance &&
                                   totalEnergyDrift <= relativeTolerance,
                               label);
}

[[nodiscard]] inline bool arePlanetColumnsBitEqual(const planetColumns::PlanetColumns& first,
                                                   const planetColumns::PlanetColumns& second) noexcept {
    if (first.basaltMassKilograms != second.basaltMassKilograms ||
        first.felsicMassKilograms != second.felsicMassKilograms ||
        first.surfaceIronMassKilograms != second.surfaceIronMassKilograms ||
        first.mantleMassKilograms != second.mantleMassKilograms ||
        first.crustInternalEnergyJoules != second.crustInternalEnergyJoules ||
        first.mantleInternalEnergyJoules != second.mantleInternalEnergyJoules ||
        first.mantleTemperatureKelvin != second.mantleTemperatureKelvin ||
        first.elevationMeters != second.elevationMeters || first.brittleDamage != second.brittleDamage ||
        first.lithosphereThicknessMeters != second.lithosphereThicknessMeters ||
        first.cratonicKeelThicknessMeters != second.cratonicKeelThicknessMeters ||
        first.stratigraphy.activeUnitCount != second.stratigraphy.activeUnitCount ||
        first.stratigraphy.layers.size() != second.stratigraphy.layers.size()) {
        return false;
    }
    for (std::size_t layerIndex = 0U; layerIndex < first.stratigraphy.layers.size(); ++layerIndex) {
        const auto& leftLayer = first.stratigraphy.layers[layerIndex];
        const auto& rightLayer = second.stratigraphy.layers[layerIndex];
        if (leftLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter !=
                rightLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter ||
            leftLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter !=
                rightLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter ||
            leftLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter !=
                rightLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter ||
            leftLayer.evaporiteMassPerAreaKilogramsPerSquareMeter !=
                rightLayer.evaporiteMassPerAreaKilogramsPerSquareMeter ||
            leftLayer.poreFluidMassPerAreaKilogramsPerSquareMeter !=
                rightLayer.poreFluidMassPerAreaKilogramsPerSquareMeter) {
            return false;
        }
    }
    return true;
}

// Populates a multi-horizon (up to 16 layers) planet fixture with continental/oceanic contrast, clastics, carbonate,
// evaporite, pore fluid, dissolved solutes, soil, vegetation, and surface iron for full-stack LTS testing.
[[nodiscard]] inline std::expected<planetColumns::PlanetColumns, std::string> buildStratifiedTectonicFixture(
    std::uint32_t subdivisionLevel, std::uint32_t horizonCount) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = false;
    parameters.enableBiosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }
    auto columns = std::move(*initialized);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t clampedHorizons =
        std::clamp(horizonCount, 3U, columnStratigraphy::maximumStratigraphicUnitsPerColumn);
    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, clampedHorizons);

    double totalCarbonateKilograms = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const bool isContinent = direction.coordinateX > 0.20;
        const bool isOrogenCore = direction.coordinateX > 0.72 && std::abs(direction.coordinateY) < 0.35;

        columnStratigraphy::StratigraphicHorizonUnit basement{};
        basement.maficSilicateMassPerAreaKilogramsPerSquareMeter =
            7'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
        basement.surfaceIronMassPerAreaKilogramsPerSquareMeter = isContinent ? 150.0 : 50.0;
        basement.cementationFraction = 1.0F;
        basement.depositionTimeGigayears = 0.2F;
        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 0U, basement);

        std::uint32_t slot = 1U;
        if (isContinent) {
            const double felsicThicknessMeters = isOrogenCore ? 64'000.0 : 32'000.0;
            columnStratigraphy::StratigraphicHorizonUnit crystallineFelsic{};
            crystallineFelsic.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
                felsicThicknessMeters * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
            crystallineFelsic.cementationFraction = 1.0F;
            crystallineFelsic.depositionTimeGigayears = 0.8F;
            columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, slot++,
                                                              crystallineFelsic);
        }

        const std::uint32_t remainingSlots = clampedHorizons - slot;
        for (std::uint32_t coverIndex = 0U; coverIndex < remainingSlots; ++coverIndex) {
            columnStratigraphy::StratigraphicHorizonUnit cover{};
            const double clasticCoarse = (isContinent ? 220.0 : 40.0) * (1.0 + 0.05 * static_cast<double>(coverIndex));
            const double clasticFine = (isContinent ? 180.0 : 90.0) * (1.0 + 0.04 * static_cast<double>(coverIndex));
            cover.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
                (clasticCoarse + clasticFine) * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
            cover.coarseClasticMassPerAreaKilogramsPerSquareMeter =
                clasticCoarse * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
            cover.fineClasticMassPerAreaKilogramsPerSquareMeter =
                clasticFine * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
            cover.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = isContinent ? 1.5e4 : 4.0e4;
            cover.evaporiteMassPerAreaKilogramsPerSquareMeter = isContinent ? 2.0e3 : 5.0e2;
            cover.poreFluidMassPerAreaKilogramsPerSquareMeter = isContinent ? 8.0e3 : 2.0e4;
            cover.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 12.0;
            cover.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 8.0;
            cover.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 25.0;
            cover.porosityFraction = 0.22F;
            cover.cementationFraction = 0.45F;
            cover.depositionTimeGigayears = 1.0F + 0.1F * static_cast<float>(coverIndex);
            columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, slot++, cover);
        }
        columns.stratigraphy.activeUnitCount[cellIndex] = static_cast<std::uint8_t>(slot);

        columns.surfaceTemperatureKelvin[cellIndex] = 290.0;
        columns.crustTemperatureKelvin[cellIndex] = isOrogenCore ? 780.0 : 420.0;
        columns.mantleTemperatureKelvin[cellIndex] = isOrogenCore ? 1'680.0 : 1'610.0;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.cratonicKeelThicknessMeters[cellIndex] = (isContinent && !isOrogenCore) ? 90'000.0 : 0.0;
        columns.lithosphereThicknessMeters[cellIndex] = isContinent ? 155'000.0 : 85'000.0;
        columns.crustAgeSeconds[cellIndex] = (isContinent ? 900.0e6 : 110.0e6) * chronology::secondsPerJulianYear;
        columns.brittleDamage[cellIndex] = std::abs(direction.coordinateX - 0.20) < 0.14 ? 0.65 : 0.08;
        columns.lithosphereFabric[cellIndex] = direction.coordinateY * 0.5;
        columns.soilRegolithMassKilograms[cellIndex] = isContinent ? (400.0 * cellArea) : 0.0;
        columns.vegetationCarbonMassKilograms[cellIndex] = isContinent ? (5.0 * cellArea) : 0.0;
    }

    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        columns.crustInternalEnergyJoules[cellIndex] =
            bulk.totalMassKilograms *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[cellIndex],
                                                                  bulk.felsicMassFraction, bulk.ironMassFraction);
        columns.mantleInternalEnergyJoules[cellIndex] =
            columns.mantleMassKilograms[cellIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(columns.mantleTemperatureKelvin[cellIndex]);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = bulk.totalMassKilograms / cellArea;
        totalCarbonateKilograms += columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
    }
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = totalCarbonateKilograms;
    planetColumns::computeColumnIsostasy(columns);
    static_cast<void>(columnTectonics::detail::recomputeColumnSlabPullBuoyancyLoads(columns, nullptr));
    return columns;
}

// Builds a smooth divergence-free rigid rotation plus a localized fast tectonic band on x near 0.20 so ~6-15% of cells
// require fine CFL subcycling while the quiescent bulk advances cleanly on coarse-interior edges.
inline void buildLocalizedHighCourantEdgeVelocityField(const planetColumns::PlanetColumns& columns,
                                                       double localizedPeakSpeedMetersPerSecond,
                                                       double backgroundSpeedMetersPerSecond, double bandHalfWidth,
                                                       std::vector<double>& edgeNormalVelocityOut) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = grid.edges.size();
    edgeNormalVelocityOut.assign(edgeCount, 0.0);
    const auto evaluateVelocityAtDirection = [&](const core::Vector3Double& direction) noexcept {
        const double distanceFromBand = std::abs(direction.coordinateX - 0.20);
        const double localizationWeight =
            distanceFromBand < bandHalfWidth
                ? (0.5 * (1.0 + std::cos(3.14159265358979323846 * distanceFromBand / bandHalfWidth)))
                : 0.0;
        const double speed = backgroundSpeedMetersPerSecond + localizedPeakSpeedMetersPerSecond * localizationWeight;
        const core::Vector3Double zonalTangent{-direction.coordinateY, direction.coordinateX, 0.0};
        const double tangentLength = core::computeVectorLength(zonalTangent);
        if (!(tangentLength > 1.0e-12)) {
            return core::Vector3Double{};
        }
        return core::scaleVector(zonalTangent, speed / tangentLength);
    };
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto firstVelocity = evaluateVelocityAtDirection(grid.cellDirections[edge.firstCellIndex]);
        const auto secondVelocity = evaluateVelocityAtDirection(grid.cellDirections[edge.secondCellIndex]);
        edgeNormalVelocityOut[edgeIndex] =
            0.5 * (core::computeDotProduct(firstVelocity, edge.outwardTangentFromFirst) -
                   core::computeDotProduct(secondVelocity, edge.outwardTangentFromSecond));
    }
}

} // namespace derivean::simulation::test::localTimeSteppingSupport
