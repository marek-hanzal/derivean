#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

void checkSingleSourceOfTruthCapacitySixteenAndPoreFluidBalance(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 fixture initializes for stratigraphy capacity-16 and pore-fluid balance check");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 7'000.0, 0.0, 290.0, 40'000.0);

    const std::size_t testColumn = 0U;
    const double cellArea = columns.grid->cellAreasSquareMeters[testColumn];
    columns.waterMassKilograms[testColumn] =
        4'000.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter * cellArea;
    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);

    double expectedMaficPerArea = columns.basaltMassKilograms[testColumn] / cellArea;
    double expectedFelsicPerArea = 0.0;
    double expectedCoarsePerArea = 0.0;
    double expectedFinePerArea = 0.0;
    double expectedCarbonatePerArea = 0.0;
    double expectedEvaporitePerArea = 0.0;
    double expectedIronPerArea = 0.0;

    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy,
                                                       columnStratigraphy::maximumStratigraphicUnitsPerColumn);
    for (int stepIndex = 0; stepIndex < 20; ++stepIndex) {
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.depositionTimeGigayears = 0.1F * static_cast<float>(stepIndex + 1);
        request.subaqueousDeposition = true;
        request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter =
            columns.waterMassKilograms[testColumn] / cellArea;
        request.forceUnconformityBoundary = (stepIndex % 5 == 0);
        if (stepIndex % 4 == 0) {
            const double massPerArea = 120.0 * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
            request.felsicSilicateMassPerAreaKilogramsPerSquareMeter = massPerArea;
            request.coarseClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
            request.initialPorosityFraction = columnStratigraphy::coarseClasticInitialPorosityFraction;
            expectedFelsicPerArea += massPerArea;
            expectedCoarsePerArea += massPerArea;
        } else if (stepIndex % 4 == 1) {
            const double massPerArea = 100.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
            request.maficSilicateMassPerAreaKilogramsPerSquareMeter = massPerArea;
            request.fineClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
            request.initialPorosityFraction = columnStratigraphy::fineClasticInitialPorosityFraction;
            expectedMaficPerArea += massPerArea;
            expectedFinePerArea += massPerArea;
        } else if (stepIndex % 4 == 2) {
            const double carbonateCarbonDioxidePerArea =
                (80.0 * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter) /
                columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;
            request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonateCarbonDioxidePerArea;
            request.initialPorosityFraction = columnStratigraphy::carbonateInitialPorosityFraction;
            expectedCarbonatePerArea += carbonateCarbonDioxidePerArea;
        } else {
            const double evaporitePerArea = 15.0 * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
            const double ironPerArea = 2.0 * columnStratigraphy::surfaceIronGrainDensityKilogramsPerCubicMeter;
            request.evaporiteMassPerAreaKilogramsPerSquareMeter = evaporitePerArea;
            request.surfaceIronMassPerAreaKilogramsPerSquareMeter = ironPerArea;
            request.initialPorosityFraction = columnStratigraphy::evaporiteInitialPorosityFraction;
            expectedEvaporitePerArea += evaporitePerArea;
            expectedIronPerArea += ironPerArea;
        }
        const auto deposition =
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, testColumn, request);
        if (deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter > 0.0) {
            planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(
                columns, testColumn, deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter * cellArea);
        }
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, testColumn);
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(columns);

    const std::uint8_t activeUnits = columns.stratigraphy.activeUnitCount[testColumn];
    const auto topLithology = columnStratigraphy::classifyHorizonDominantLithology(
        columnStratigraphy::readExposedTopHorizonUnit(columns.stratigraphy, testColumn));
    const double waterDrift =
        std::abs(balanceAfter.totalConservedWaterMassKilograms - balanceBefore.totalConservedWaterMassKilograms) /
        std::max(balanceBefore.totalConservedWaterMassKilograms, 1.0);
    const auto relativeError = [cellArea](double actualMass, double expectedPerArea) noexcept {
        return std::abs(actualMass - expectedPerArea * cellArea) / std::max(expectedPerArea * cellArea, 1.0);
    };
    const double expectedEvaporiteThickness =
        expectedEvaporitePerArea / columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    const double maximumConstituentError =
        std::max({relativeError(columns.basaltMassKilograms[testColumn], expectedMaficPerArea),
                  relativeError(columns.felsicMassKilograms[testColumn], expectedFelsicPerArea),
                  relativeError(columns.coarseSiliciclasticMassKilograms[testColumn], expectedCoarsePerArea),
                  relativeError(columns.fineSiliciclasticMassKilograms[testColumn], expectedFinePerArea),
                  relativeError(columns.crustCarbonateCarbonDioxideMassKilograms[testColumn], expectedCarbonatePerArea),
                  relativeError(columns.surfaceIronMassKilograms[testColumn], expectedIronPerArea),
                  std::abs(columns.evaporiteThicknessMeters[testColumn] - expectedEvaporiteThickness) /
                      std::max(expectedEvaporiteThickness, 1.0)});

    if (currentTest.verbose) {
        std::printf("  [Stratigraphy Capacity-16] units=%u poreFluid=%.3e kg waterDrift=%.2e maxConstituentErr=%.2e\n",
                    static_cast<unsigned>(activeUnits), columns.crustalPoreFluidMassKilograms[testColumn], waterDrift,
                    maximumConstituentError);
    }
    requireSimulationCondition(
        failures,
        activeUnits == columnStratigraphy::maximumStratigraphicUnitsPerColumn &&
            topLithology == columnStratigraphy::HorizonDominantLithology::Evaporite &&
            columns.crustalPoreFluidMassKilograms[testColumn] > 0.0 && waterDrift < 1.0e-14 &&
            maximumConstituentError < 1.0e-14,
        "Capacity-16 merges preserve exposed top horizon and conserve all 7 solid constituents + pore fluid (< 1e-14)");
}

void checkEvaporiteParityRejectionAndResolvedImpactConservation(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L4 fixture initializes for evaporite parity & impact conservation check");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 18'000.0, 12'000.0, 290.0, 60'000.0);

    constexpr double evaporiteThicknessMeters = 120.0;
    const double evaporitePerArea =
        evaporiteThicknessMeters * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 4U);
    for (std::uint32_t columnIndex = 0U; columnIndex < columns.columnCount(); ++columnIndex) {
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.evaporiteMassPerAreaKilogramsPerSquareMeter = evaporitePerArea;
        request.initialPorosityFraction = columnStratigraphy::evaporiteInitialPorosityFraction;
        request.initialCementationFraction = 1.0F;
        static_cast<void>(
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, columnIndex, request));
    }
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(columns);
    planetColumns::computeColumnIsostasy(columns);

    const bool synchronizedValid = planetColumns::validatePlanetColumnsState(columns).has_value();
    auto desynchronized = columns;
    desynchronized.evaporiteThicknessMeters[0U] += 25.0;
    const bool desynchronizedRejected = !planetColumns::validatePlanetColumnsState(desynchronized).has_value();

    const auto sumEvaporiteMassKilograms = [](const planetColumns::PlanetColumns& state) noexcept {
        double totalKilograms = 0.0;
        const auto& grid = *state.grid;
        for (std::uint32_t columnIndex = 0U; columnIndex < state.columnCount(); ++columnIndex) {
            const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
            const std::uint32_t activeCount =
                std::min(static_cast<std::uint32_t>(state.stratigraphy.activeUnitCount[columnIndex]),
                         static_cast<std::uint32_t>(state.stratigraphy.layers.size()));
            for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                totalKilograms +=
                    state.stratigraphy.layers[unitIndex].evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] *
                    cellArea;
            }
        }
        return totalKilograms;
    };

    const double evaporiteBeforeKilograms = sumEvaporiteMassKilograms(columns);
    const auto bolide = makeChondriticBolideEvent(columns.grid->cellDirections[0U], 120'000.0);
    const auto baseSnapshot = columns;
    const std::array<crustalImpacts::PhysicalBolideImpactEvent, 1U> events{bolide};
    const auto applied = columnImpacts::applyBolideImpactEventsToCandidate(columns, events);
    const bool stepValid =
        applied.has_value() && planetColumns::verifyPlanetColumnStep(baseSnapshot, columns).has_value();
    const double evaporiteAfterKilograms = sumEvaporiteMassKilograms(columns);
    const double evaporiteDrift =
        std::abs(evaporiteAfterKilograms - evaporiteBeforeKilograms) / std::max(evaporiteBeforeKilograms, 1.0);
    const bool bowlExcavatedEvaporite = columns.evaporiteThicknessMeters[0U] < evaporiteThicknessMeters - 1.0;

    if (currentTest.verbose) {
        std::printf("  [Evaporite Parity & Impact] syncValid=%d desyncRejected=%d resolved=%u bowlEvap=%.1f m "
                    "evapDrift=%.2e\n",
                    synchronizedValid ? 1 : 0, desynchronizedRejected ? 1 : 0,
                    applied ? static_cast<unsigned>(applied->resolvedBasinCount) : 0U,
                    columns.evaporiteThicknessMeters[0U], evaporiteDrift);
    }
    requireSimulationCondition(
        failures,
        synchronizedValid && desynchronizedRejected && stepValid && applied->resolvedBasinCount == 1U &&
            bowlExcavatedEvaporite && evaporiteDrift < 1.0e-12,
        "Validator rejects desynchronized evaporiteThicknessMeters and resolved impact basins conserve evaporite mass "
        "(< 1e-12)");
}

} // namespace

void runColumnStratigraphyCoreBalanceChecks(int& failures) {
    checkSingleSourceOfTruthCapacitySixteenAndPoreFluidBalance(failures);
    checkEvaporiteParityRejectionAndResolvedImpactConservation(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
