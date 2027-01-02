#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "planet-columns/fn/DepositSurficialStratigraphy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

[[nodiscard]] double computeRelativeClosureDrift(double actual, double expected) noexcept {
    return std::abs(actual - expected) / std::max(std::abs(expected), 1.0);
}

[[nodiscard]] double sumSilicateWithCationAndDissolvedSilica(
    const planetColumns::PlanetColumnBalance& balance) noexcept {
    return balance.mantleMassKilograms + balance.basaltMassKilograms + balance.felsicMassKilograms +
           balance.atmosphericSilicateVaporMassKilograms + balance.boundCarbonateCationMassKilograms +
           balance.dissolvedSurfaceSilicaMassKilograms + balance.crustalPoreSilicaAndIronSoluteMassKilograms;
}

} // namespace

void runColumnPoreSoluteAuditChecks(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 2U;
    parameters.seed = 137ULL;
    parameters.enableAtmosphere = true;
    auto built = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, built.has_value(), "Pore-solute conservation audit planet initializes");
    if (!built) {
        return;
    }
    auto singleColumns = std::move(*built);
    setUniformCoolCrustState(singleColumns, 7'000.0, 10'000.0, 320.0, 80'000.0);
    singleColumns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;

    const double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    double totalSurfaceWater = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < singleColumns.columnCount(); ++cellIndex) {
        const double cellWater = 4'000.0 * singleColumns.grid->cellAreasSquareMeters[cellIndex] * waterDensity;
        singleColumns.waterMassKilograms[cellIndex] = cellWater;
        totalSurfaceWater += cellWater;
    }
    singleColumns.atmosphere.dissolvedSurfaceCarbonateMassKilograms = totalSurfaceWater * 1.40e-4;
    singleColumns.atmosphere.dissolvedSurfaceSilicaMassKilograms = totalSurfaceWater * 1.16e-4;
    singleColumns.atmosphere.dissolvedSurfaceSaltMassKilograms = totalSurfaceWater * 3.5e-2;
    const auto balanceInitial = planetColumns::computePlanetColumnBalance(singleColumns);

    const auto ratios = planetColumns::computeAmbientSurfaceSoluteRatios(singleColumns);
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange depositionExchange{};
    const double clasticPerArea = 2'500.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < singleColumns.columnCount(); ++cellIndex) {
        const double cellArea = singleColumns.grid->cellAreasSquareMeters[cellIndex];
        depositionExchange.accumulate(planetColumns::depositSurficialClasticsAndCarbonateIntoColumn(
            singleColumns, cellIndex, cellArea, 1.0 / cellArea, 0.0, clasticPerArea, 0.0, clasticPerArea, 0.0,
            columnStratigraphy::fineClasticInitialPorosityFraction, true, ratios));
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(singleColumns, cellIndex);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(singleColumns, depositionExchange.combined());
    const auto balanceBeforeDiagenesis = planetColumns::computePlanetColumnBalance(singleColumns);
    auto multiColumns = singleColumns;

    const double durationSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    columnErosion::evolveColumnSedimentDiagenesis(singleColumns, durationSeconds, false, nullptr, nullptr);
    core::WorkQueue workQueue(4U);
    columnErosion::evolveColumnSedimentDiagenesis(multiColumns, durationSeconds, false, &workQueue, nullptr);

    const auto balanceAfter = planetColumns::computePlanetColumnBalance(singleColumns);
    const double silicateBefore = sumSilicateWithCationAndDissolvedSilica(balanceBeforeDiagenesis);
    const bool bitwiseParity = stratigraphyLayersBitwiseEqual(singleColumns.stratigraphy, multiColumns.stratigraphy) &&
                               singleColumns.atmosphere.dissolvedSurfaceSaltMassKilograms ==
                                   multiColumns.atmosphere.dissolvedSurfaceSaltMassKilograms &&
                               singleColumns.atmosphere.dissolvedSurfaceCarbonateMassKilograms ==
                                   multiColumns.atmosphere.dissolvedSurfaceCarbonateMassKilograms &&
                               singleColumns.atmosphere.dissolvedSurfaceSilicaMassKilograms ==
                                   multiColumns.atmosphere.dissolvedSurfaceSilicaMassKilograms;

    const std::uint32_t porousUnitIndex =
        static_cast<std::uint32_t>(singleColumns.stratigraphy.activeUnitCount[0U] - 1U);
    auto invalidCap = singleColumns;
    invalidCap.stratigraphy.layers[porousUnitIndex].dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[0U] =
        invalidCap.stratigraphy.layers[porousUnitIndex].poreFluidMassPerAreaKilogramsPerSquareMeter[0U] * 0.10;
    auto invalidCombined = singleColumns;
    const double porousFluidMass =
        invalidCombined.stratigraphy.layers[porousUnitIndex].poreFluidMassPerAreaKilogramsPerSquareMeter[0U];
    invalidCombined.stratigraphy.layers[porousUnitIndex]
        .dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[0U] = porousFluidMass * 0.60;
    invalidCombined.stratigraphy.layers[porousUnitIndex]
        .dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[0U] = porousFluidMass * 0.45;
    auto invalidDry = singleColumns;
    invalidDry.stratigraphy.layers[porousUnitIndex].poreFluidMassPerAreaKilogramsPerSquareMeter[0U] = 0.0;
    invalidDry.stratigraphy.layers[porousUnitIndex].dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[0U] =
        10.0;

    requireSimulationCondition(
        failures,
        balanceBeforeDiagenesis.crustalPoreHaliteSoluteMassKilograms > 0.0 &&
            computeRelativeClosureDrift(balanceBeforeDiagenesis.totalConservedEvaporiteSaltMassKilograms,
                                        balanceInitial.totalConservedEvaporiteSaltMassKilograms) < 1.0e-12 &&
            balanceAfter.spatialCrustCarbonateMassKilograms > 0.0 && balanceAfter.spatialEvaporiteMassKilograms > 0.0 &&
            computeRelativeClosureDrift(balanceAfter.totalConservedEvaporiteSaltMassKilograms,
                                        balanceBeforeDiagenesis.totalConservedEvaporiteSaltMassKilograms) < 1.0e-12 &&
            computeRelativeClosureDrift(balanceAfter.totalConservedCarbonDioxideMassKilograms,
                                        balanceBeforeDiagenesis.totalConservedCarbonDioxideMassKilograms) < 1.0e-12 &&
            computeRelativeClosureDrift(sumSilicateWithCationAndDissolvedSilica(balanceAfter), silicateBefore) <
                1.0e-12 &&
            computeRelativeClosureDrift(balanceAfter.totalMassKilograms, balanceBeforeDiagenesis.totalMassKilograms) <
                1.0e-12 &&
            computeRelativeClosureDrift(balanceAfter.totalInternalEnergyJoules,
                                        balanceBeforeDiagenesis.totalInternalEnergyJoules) < 1.0e-12 &&
            bitwiseParity && planetColumns::validatePlanetColumnsState(singleColumns).has_value() &&
            !planetColumns::validatePlanetColumnsState(invalidCap).has_value() &&
            !planetColumns::validatePlanetColumnsState(invalidCombined).has_value() &&
            !planetColumns::validatePlanetColumnsState(invalidDry).has_value(),
        "Data-driven pore solutes conserve all species across deposition, cementation precipitation, and compaction "
        "expulsion (< 1e-12) with 1T == 4T bitwise parity and strict validator bounds");

    // Verify cached evaporiteAndSoluteTotals parity against direct layer sums, summarizeGlobalSurfaceColumns parity,
    // and deferred refreshColumnStratigraphyExposedSurfaceRange parity against
    // evaluateColumnStratigraphyDerivedSummary.
    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(singleColumns, nullptr);
    double exactEvaporiteKilograms = 0.0;
    double exactCarbonateSoluteKilograms = 0.0;
    double exactSilicaSoluteKilograms = 0.0;
    double exactHaliteSoluteKilograms = 0.0;
    bool cachedTotalsExact = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < singleColumns.columnCount(); ++cellIndex) {
        const double cellArea = std::max(singleColumns.grid->cellAreasSquareMeters[cellIndex], 0.0);
        const std::uint32_t activeCount = singleColumns.stratigraphy.activeUnitCount[cellIndex];
        double sumEvaporite = 0.0;
        double sumCarbonate = 0.0;
        double sumSilica = 0.0;
        double sumHalite = 0.0;
        for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
            const auto& layer = singleColumns.stratigraphy.layers[unitIndex];
            sumEvaporite += layer.evaporiteMassPerAreaKilogramsPerSquareMeter[cellIndex];
            sumCarbonate += layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex];
            sumSilica += layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex];
            sumHalite += layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex];
        }
        const auto& cached = singleColumns.stratigraphy.evaporiteAndSoluteTotals;
        cachedTotalsExact =
            cachedTotalsExact && cached.evaporiteMassPerAreaKilogramsPerSquareMeter[cellIndex] == sumEvaporite &&
            cached.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex] == sumCarbonate &&
            cached.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex] == sumSilica &&
            cached.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[cellIndex] == sumHalite;
        exactEvaporiteKilograms += sumEvaporite * cellArea;
        exactCarbonateSoluteKilograms += sumCarbonate * cellArea;
        exactSilicaSoluteKilograms += sumSilica * cellArea;
        exactHaliteSoluteKilograms += sumHalite * cellArea;
    }

    auto deferredExposedColumns = singleColumns;
    columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(deferredExposedColumns.stratigraphy, 0U,
                                                                     deferredExposedColumns.columnCount());
    bool exposedMatchesDerivedSummary = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < deferredExposedColumns.columnCount(); ++cellIndex) {
        const auto derived = columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(
            deferredExposedColumns.stratigraphy, cellIndex, deferredExposedColumns.crustTemperatureKelvin[cellIndex]);
        const auto& exposed = deferredExposedColumns.stratigraphy.exposedSurface;
        exposedMatchesDerivedSummary =
            exposedMatchesDerivedSummary &&
            std::abs(exposed.exposedThicknessMeters[cellIndex] - derived.exposedThicknessMeters) <= 1.0e-5F &&
            std::abs(exposed.exposedFineClasticFraction[cellIndex] - derived.exposedFineClasticFraction) <= 1.0e-6F &&
            std::abs(exposed.exposedCementationFraction[cellIndex] - derived.exposedCementationFraction) <= 1.0e-6F;
    }

    requireSimulationCondition(
        failures,
        cachedTotalsExact && exposedMatchesDerivedSummary &&
            computeRelativeClosureDrift(surfaceSummary.totalSpatialEvaporiteMassKilograms, exactEvaporiteKilograms) <
                1.0e-14 &&
            computeRelativeClosureDrift(surfaceSummary.totalCrustalPoreCarbonateSoluteMassKilograms,
                                        exactCarbonateSoluteKilograms) < 1.0e-14 &&
            computeRelativeClosureDrift(surfaceSummary.totalCrustalPoreSilicaSoluteMassKilograms,
                                        exactSilicaSoluteKilograms) < 1.0e-14 &&
            computeRelativeClosureDrift(surfaceSummary.totalCrustalPoreHaliteSoluteMassKilograms,
                                        exactHaliteSoluteKilograms) < 1.0e-14 &&
            computeRelativeClosureDrift(balanceAfter.spatialEvaporiteMassKilograms, exactEvaporiteKilograms) <
                1.0e-14 &&
            computeRelativeClosureDrift(balanceAfter.crustalPoreHaliteSoluteMassKilograms, exactHaliteSoluteKilograms) <
                1.0e-14,
        "Cached evaporiteAndSoluteTotals and deferred exposedSurface refresh match exact layer sums (< 1e-14)");
}

} // namespace derivean::simulation::test::columnStratigraphySuite
