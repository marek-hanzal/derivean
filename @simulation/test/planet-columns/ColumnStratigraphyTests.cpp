// Cohesive ColumnStratigraphy physics, conservation, bitwise parity, L6 performance, and early Seed 42 carbonate
// regression test suite (verifies single-source-of-truth SoA stratigraphy, symmetric Airy/GPE, Fix #3 local layered
// decarbonation, thermal blanketing, Athy/Sclater-Christie compaction dewatering, Jordan H_c + H_keel <= H_L, single-
// pass resolved impact basin shock heat continuity across D = 2h, angular unconformity and top-down basement
// exhumation, Moho-only basal spreading, 1T == NT bitwise parity on L4 and L6, and L6 < 1 ms/step operator overhead).
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

template <typename ElementType>
[[nodiscard]] bool vectorsBitwiseEqual(const std::vector<ElementType>& left,
                                       const std::vector<ElementType>& right) noexcept {
    return left.size() == right.size() &&
           (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(ElementType)) == 0);
}

[[nodiscard]] bool stratigraphyLayersBitwiseEqual(const columnStratigraphy::ColumnStratigraphyState& left,
                                                  const columnStratigraphy::ColumnStratigraphyState& right,
                                                  bool checkExposedSurface = true) noexcept {
    if (left.columnCount != right.columnCount || !vectorsBitwiseEqual(left.activeUnitCount, right.activeUnitCount) ||
        !vectorsBitwiseEqual(left.erosionHiatusPending, right.erosionHiatusPending)) {
        return false;
    }
    const std::uint32_t maximumActive = std::max(columnStratigraphy::computeMaximumActiveUnitCount(left),
                                                 columnStratigraphy::computeMaximumActiveUnitCount(right));
    if (left.layers.size() < maximumActive || right.layers.size() < maximumActive) {
        return false;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < maximumActive; ++layerIndex) {
        const auto& leftLayer = left.layers[layerIndex];
        const auto& rightLayer = right.layers[layerIndex];
        if (!vectorsBitwiseEqual(leftLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.felsicSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.coarseClasticMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.fineClasticMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.fineClasticMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.evaporiteMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.evaporiteMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.surfaceIronMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.poreFluidMassPerAreaKilogramsPerSquareMeter,
                                 rightLayer.poreFluidMassPerAreaKilogramsPerSquareMeter) ||
            !vectorsBitwiseEqual(leftLayer.porosityFraction, rightLayer.porosityFraction) ||
            !vectorsBitwiseEqual(leftLayer.cementationFraction, rightLayer.cementationFraction) ||
            !vectorsBitwiseEqual(leftLayer.brittleDamageFraction, rightLayer.brittleDamageFraction) ||
            !vectorsBitwiseEqual(leftLayer.basalUnconformitySharpness, rightLayer.basalUnconformitySharpness)) {
            return false;
        }
    }
    if (!checkExposedSurface) {
        return true;
    }
    return vectorsBitwiseEqual(left.exposedSurface.exposedThicknessMeters,
                               right.exposedSurface.exposedThicknessMeters) &&
           vectorsBitwiseEqual(left.exposedSurface.exposedCarbonateFraction,
                               right.exposedSurface.exposedCarbonateFraction);
}

void setUniformCoolCrustState(planetColumns::PlanetColumns& columns, double basaltThicknessMeters,
                              double felsicThicknessMeters, double temperatureKelvin,
                              double lithosphereThicknessMeters) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        const double basaltMass = basaltThicknessMeters * basaltDensity * cellArea;
        const double felsicMass = felsicThicknessMeters * felsicDensity * cellArea;
        const double totalCrustMass = basaltMass + felsicMass;
        const double felsicFraction = totalCrustMass > 0.0 ? (felsicMass / totalCrustMass) : 0.0;
        columns.basaltMassKilograms[columnIndex] = basaltMass;
        columns.felsicMassKilograms[columnIndex] = felsicMass;
        columns.coarseSiliciclasticMassKilograms[columnIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[columnIndex] = 0.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = 0.0;
        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] = 0.0;
        columns.evaporiteThicknessMeters[columnIndex] = 0.0;
        columns.surfaceIronMassKilograms[columnIndex] = 0.0;
        columns.crustalPoreFluidMassKilograms[columnIndex] = 0.0;
        columns.crustTemperatureKelvin[columnIndex] = temperatureKelvin;
        columns.surfaceTemperatureKelvin[columnIndex] = temperatureKelvin;
        columns.crustInternalEnergyJoules[columnIndex] =
            totalCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(temperatureKelvin, felsicFraction);
        columns.surfaceLiquidFraction[columnIndex] =
            planetColumns::crustLiquidFractionFromTemperature(temperatureKelvin, felsicFraction);
        columns.lithosphereThicknessMeters[columnIndex] = lithosphereThicknessMeters;
        columns.cratonicKeelThicknessMeters[columnIndex] = 0.0;
        columns.brittleDamage[columnIndex] = 0.0;
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = totalCrustMass / cellArea;
        columns.waterMassKilograms[columnIndex] = 0.0;
        columns.surfaceIceMassKilograms[columnIndex] = 0.0;
        columns.surfaceIceFraction[columnIndex] = 0.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);
}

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
    const double initialWaterMass = 4'000.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter * cellArea;
    columns.waterMassKilograms[testColumn] = initialWaterMass;
    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);

    double expectedMaficPerArea = columns.basaltMassKilograms[testColumn] / cellArea;
    double expectedFelsicPerArea = 0.0;
    double expectedCoarsePerArea = 0.0;
    double expectedFinePerArea = 0.0;
    double expectedCarbonatePerArea = 0.0;
    double expectedEvaporitePerArea = 0.0;
    double expectedIronPerArea = 0.0;

    // Deposit 20 alternating thick formations (> 16 capacity) under water to exercise deterministic deepest-pair
    // merges.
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
        const double withdrawnWaterPerArea =
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, testColumn, request);
        if (withdrawnWaterPerArea > 0.0) {
            planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(columns, testColumn,
                                                                         withdrawnWaterPerArea * cellArea);
        }
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, testColumn);
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(columns);

    const std::uint8_t activeUnits = columns.stratigraphy.activeUnitCount[testColumn];
    const auto topUnit = columnStratigraphy::readExposedTopHorizonUnit(columns.stratigraphy, testColumn);
    const auto topLithology = columnStratigraphy::classifyHorizonDominantLithology(topUnit);
    const double waterDrift =
        std::abs(balanceAfter.totalConservedWaterMassKilograms - balanceBefore.totalConservedWaterMassKilograms) /
        std::max(balanceBefore.totalConservedWaterMassKilograms, 1.0);
    const double maficError = std::abs(columns.basaltMassKilograms[testColumn] - expectedMaficPerArea * cellArea) /
                              std::max(expectedMaficPerArea * cellArea, 1.0);
    const double felsicError = std::abs(columns.felsicMassKilograms[testColumn] - expectedFelsicPerArea * cellArea) /
                               std::max(expectedFelsicPerArea * cellArea, 1.0);
    const double coarseError =
        std::abs(columns.coarseSiliciclasticMassKilograms[testColumn] - expectedCoarsePerArea * cellArea) /
        std::max(expectedCoarsePerArea * cellArea, 1.0);
    const double fineError =
        std::abs(columns.fineSiliciclasticMassKilograms[testColumn] - expectedFinePerArea * cellArea) /
        std::max(expectedFinePerArea * cellArea, 1.0);
    const double carbonateError =
        std::abs(columns.crustCarbonateCarbonDioxideMassKilograms[testColumn] - expectedCarbonatePerArea * cellArea) /
        std::max(expectedCarbonatePerArea * cellArea, 1.0);
    const double ironError = std::abs(columns.surfaceIronMassKilograms[testColumn] - expectedIronPerArea * cellArea) /
                             std::max(expectedIronPerArea * cellArea, 1.0);
    const double expectedEvaporiteThickness =
        expectedEvaporitePerArea / columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    const double evaporiteError = std::abs(columns.evaporiteThicknessMeters[testColumn] - expectedEvaporiteThickness) /
                                  std::max(expectedEvaporiteThickness, 1.0);

    if (currentTest.verbose) {
        std::printf(
            "  [Stratigraphy Capacity-16] units=%u poreFluid=%.3e kg waterDrift=%.2e maxConstituentErr=%.2e\n",
            static_cast<unsigned>(activeUnits), columns.crustalPoreFluidMassKilograms[testColumn], waterDrift,
            std::max({maficError, felsicError, coarseError, fineError, carbonateError, ironError, evaporiteError}));
    }
    requireSimulationCondition(
        failures,
        activeUnits == columnStratigraphy::maximumStratigraphicUnitsPerColumn &&
            topLithology == columnStratigraphy::HorizonDominantLithology::Evaporite &&
            columns.crustalPoreFluidMassKilograms[testColumn] > 0.0 && waterDrift < 1.0e-14 && maficError < 1.0e-14 &&
            felsicError < 1.0e-14 && coarseError < 1.0e-14 && fineError < 1.0e-14 && carbonateError < 1.0e-14 &&
            ironError < 1.0e-14 && evaporiteError < 1.0e-14,
        "Capacity-16 merges preserve exposed top horizon and conserve all 7 solid constituents + pore fluid (< 1e-14)");
}

void checkSymmetricIsostasyAndHorizontalGpeForCarbonateAndStratification(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L3 fixture initializes for symmetric GPE test");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 7'000.0, 0.0, 290.0, 40'000.0);

    const std::uint32_t carbonateColumn = 0U;
    const std::uint32_t controlColumn = 1U;
    columns.mantleTemperatureKelvin[carbonateColumn] = 1'600.0;
    columns.mantleTemperatureKelvin[controlColumn] = 1'600.0;
    const double carbonateThicknessMeters = 5'000.0;
    const double carbonateRockMassPerArea =
        carbonateThicknessMeters * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
    const double carbonateCarbonDioxidePerArea =
        carbonateRockMassPerArea / columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;

    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 3U);
    columnStratigraphy::StratigraphicDepositionRequest carbonateRequest{};
    carbonateRequest.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonateCarbonDioxidePerArea;
    carbonateRequest.initialPorosityFraction = 0.0F;
    carbonateRequest.initialCementationFraction = 1.0F;
    columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, carbonateColumn, carbonateRequest);
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, carbonateColumn);
    planetColumns::computeColumnIsostasy(columns);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double basaltMassPerArea = 7'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    const double expectedTotalMassPerArea = basaltMassPerArea + carbonateRockMassPerArea;
    const double expectedAiryMeters = (7'000.0 + carbonateThicknessMeters) - expectedTotalMassPerArea / mantleDensity;
    const double expectedMoment = carbonateThicknessMeters * (0.5 * carbonateRockMassPerArea) +
                                  7'000.0 * (carbonateRockMassPerArea + 0.5 * basaltMassPerArea);
    const double expectedCrustalGpe =
        gravity * (expectedMoment - (expectedTotalMassPerArea * expectedTotalMassPerArea) / (2.0 * mantleDensity));

    const auto carbonateGpe = planetColumns::computeColumnLithosphericGpeComponents(columns, carbonateColumn, 1600.0);
    const auto controlGpe = planetColumns::computeColumnLithosphericGpeComponents(columns, controlColumn, 1600.0);
    const double carbonateStiffness =
        planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, carbonateColumn);
    const double controlStiffness =
        planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, controlColumn);
    const double airyError = std::abs(columns.crustalAiryElevationMeters[carbonateColumn] - expectedAiryMeters) /
                             std::max(std::abs(expectedAiryMeters), 1.0);
    const double momentError =
        std::abs(columns.crustalHydrostaticMomentKilogramsPerMeter[carbonateColumn] - expectedMoment) /
        std::max(expectedMoment, 1.0);
    const double gpeIncrease = carbonateGpe.crustAndLidGpeNewtonsPerMeter - controlGpe.crustAndLidGpeNewtonsPerMeter;
    const double basaltOnlyGpe =
        gravity * (0.5 * 7'000.0 * basaltMassPerArea - (basaltMassPerArea * basaltMassPerArea) / (2.0 * mantleDensity));
    const double expectedGpeIncrease = expectedCrustalGpe - basaltOnlyGpe;
    const double gpeError = std::abs(gpeIncrease - expectedGpeIncrease) / std::max(std::abs(expectedGpeIncrease), 1.0);

    // Density-order check: light felsic over dense mafic yields strictly larger hydrostatic moment than inverted order.
    const std::uint32_t normalOrderColumn = 2U;
    const std::uint32_t invertedOrderColumn = 3U;
    columnStratigraphy::StratigraphicHorizonUnit maficUnit{};
    maficUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        10'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    maficUnit.cementationFraction = 1.0F;
    columnStratigraphy::StratigraphicHorizonUnit felsicUnit{};
    felsicUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        10'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    felsicUnit.cementationFraction = 1.0F;

    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, normalOrderColumn, 0U, maficUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, normalOrderColumn, 1U, felsicUnit);
    columns.stratigraphy.activeUnitCount[normalOrderColumn] = 2U;
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, normalOrderColumn);

    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, invertedOrderColumn, 0U, felsicUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, invertedOrderColumn, 1U, maficUnit);
    columns.stratigraphy.activeUnitCount[invertedOrderColumn] = 2U;
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, invertedOrderColumn);

    // Putting denser mafic over lighter felsic places heavier mass at shallower depth, raising hydrostatic moment.
    const bool invertedMomentHigher = columns.crustalHydrostaticMomentKilogramsPerMeter[invertedOrderColumn] >
                                      columns.crustalHydrostaticMomentKilogramsPerMeter[normalOrderColumn];

    if (currentTest.verbose) {
        std::printf("  [Symmetric Carbonate GPE] dGPE=%.3e N/m (err=%.2e) stiffness=%.3e->%.3e N/m airyErr=%.2e "
                    "momentOrder=%d\n",
                    gpeIncrease, gpeError, controlStiffness, carbonateStiffness, airyError,
                    invertedMomentHigher ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        airyError < 1.0e-12 && momentError < 1.0e-12 && gpeError < 1.0e-10 && gpeIncrease > 1.0e11 &&
            carbonateStiffness > controlStiffness && invertedMomentHigher,
        "Thick carbonate horizon produces exact Airy buoyancy, symmetric horizontal GPE, positive stiffness, and "
        "density-ordered hydrostatic moment");
}

void checkLocalThermalDecarbonationAndPoreDehydrationUnderCoolGlobalMean(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 fixture initializes for Fix #3 local decarbonation check");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 7'000.0, 0.0, 290.0, 40'000.0);

    const std::size_t hotColumn = 0U;
    const std::size_t coolColumn = 1U;
    const double hotArea = columns.grid->cellAreasSquareMeters[hotColumn];
    const double coolArea = columns.grid->cellAreasSquareMeters[coolColumn];
    const double carbonatePerArea = 2.0e6;
    const double poreFluidPerArea = 2.0e5;

    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 2U);
    for (const std::size_t columnIndex : {hotColumn, coolColumn}) {
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonatePerArea;
        request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = poreFluidPerArea;
        request.initialPorosityFraction = 0.40F;
        request.initialCementationFraction = 0.20F;
        columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, columnIndex, request);
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
    }

    // Heat ONLY hotColumn to molten/high temperature while global mean surface temperature stays ~290 K (< 950 K!).
    const double hotCrustMass = columns.basaltMassKilograms[hotColumn] + columns.felsicMassKilograms[hotColumn];
    columns.surfaceTemperatureKelvin[hotColumn] = 1'250.0;
    columns.crustTemperatureKelvin[hotColumn] = 1'350.0;
    columns.crustInternalEnergyJoules[hotColumn] =
        hotCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(1'350.0, 0.0);
    columns.surfaceLiquidFraction[hotColumn] = planetColumns::crustLiquidFractionFromTemperature(1'350.0, 0.0);
    columns.lithosphereThicknessMeters[hotColumn] = 8'000.0;

    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = carbonatePerArea * (hotArea + coolArea);
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 1.0e18;
    columns.atmosphere.condensedSurfaceWaterMassKilograms = 1.0e20;
    columns.atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    columns.atmosphere.surfacePressurePascals = 100'000.0;

    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);
    const double coolCarbonateBefore = columns.crustCarbonateCarbonDioxideMassKilograms[coolColumn];
    const double hotCarbonateBefore = columns.crustCarbonateCarbonDioxideMassKilograms[hotColumn];
    const double hotFluidBefore = columns.crustalPoreFluidMassKilograms[hotColumn];

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e5 * chronology::secondsPerJulianYear)},
    };
    const auto atmosphereResult =
        columnAtmosphere::evolveColumnAtmosphere(columns, interval, columnAtmosphere::VolcanicAtmosphereForcing{});
    requireSimulationCondition(failures, atmosphereResult.has_value(),
                               "Local layered decarbonation atmosphere step succeeds");
    if (!atmosphereResult) {
        return;
    }

    const auto balanceAfter = planetColumns::computePlanetColumnBalance(columns);
    const double hotCarbonateAfter = columns.crustCarbonateCarbonDioxideMassKilograms[hotColumn];
    const double coolCarbonateAfter = columns.crustCarbonateCarbonDioxideMassKilograms[coolColumn];
    const double hotFluidAfter = columns.crustalPoreFluidMassKilograms[hotColumn];
    const double escapedCarbonDioxideDelta = balanceAfter.cumulativeEscapedCarbonDioxideMassKilograms -
                                             balanceBefore.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedWaterDelta =
        balanceAfter.cumulativeEscapedWaterMassKilograms - balanceBefore.cumulativeEscapedWaterMassKilograms;
    const double carbonDioxideDrift = std::abs((balanceAfter.totalConservedCarbonDioxideMassKilograms -
                                                balanceBefore.totalConservedCarbonDioxideMassKilograms) +
                                               escapedCarbonDioxideDelta) /
                                      std::max(balanceBefore.totalConservedCarbonDioxideMassKilograms, 1.0);
    const double waterDrift =
        std::abs((balanceAfter.totalConservedWaterMassKilograms - balanceBefore.totalConservedWaterMassKilograms) +
                 escapedWaterDelta) /
        std::max(balanceBefore.totalConservedWaterMassKilograms, 1.0);

    if (currentTest.verbose) {
        std::printf("  [Fix #3 Local Decarb] hotCarb=%.2e->%.2e coolCarb=%.2e->%.2e hotFluid=%.2e->%.2e "
                    "co2Drift=%.2e h2oDrift=%.2e\n",
                    hotCarbonateBefore, hotCarbonateAfter, coolCarbonateBefore, coolCarbonateAfter, hotFluidBefore,
                    hotFluidAfter, carbonDioxideDrift, waterDrift);
    }
    requireSimulationCondition(
        failures,
        hotCarbonateAfter < 0.05 * hotCarbonateBefore && hotFluidAfter < 0.25 * hotFluidBefore &&
            std::abs(coolCarbonateAfter - coolCarbonateBefore) <= 1.0e-3 * coolCarbonateBefore &&
            atmosphereResult->thermallyDecarbonatedMassKilograms > 0.5 * hotCarbonateBefore &&
            carbonDioxideDrift < 1.0e-12 && waterDrift < 1.0e-12,
        "Local layered decarbonation & dehydration strips > 95% carbonate and dehydrates hot column under 290 K "
        "global mean while leaving cool column intact (< 1e-12 drift)");
}

void checkThermalBlanketingAndBurialCompactionDewatering(int& failures) {
    columnStratigraphy::ColumnStratigraphyState state{};
    columnStratigraphy::initializeColumnStratigraphyState(state, 3U, 4U);

    // Column 0: bare 10 km crystalline felsic basement.
    // Column 1: 10 km felsic basement + 3 km porous water-saturated fine clastic cover (reactive solutes present).
    // Column 2: 10 km felsic basement + 3 km identical porous fine clastic cover (zero solutes for Steefel-Lasaga A/B).
    const double felsicMassPerArea = 10'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    const double fineSolidMassPerArea = 3'000.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
    for (std::size_t columnIndex = 0U; columnIndex < 3U; ++columnIndex) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, columnIndex, 0.0, felsicMassPerArea, 0.0F,
                                                                    0U);
    }
    for (const std::size_t columnIndex : {std::size_t{1U}, std::size_t{2U}}) {
        columnStratigraphy::StratigraphicDepositionRequest sedimentRequest{};
        sedimentRequest.felsicSilicateMassPerAreaKilogramsPerSquareMeter = fineSolidMassPerArea;
        sedimentRequest.fineClasticMassPerAreaKilogramsPerSquareMeter = fineSolidMassPerArea;
        sedimentRequest.initialPorosityFraction = 0.50F;
        sedimentRequest.initialCementationFraction = 0.0F;
        sedimentRequest.subaqueousDeposition = true;
        sedimentRequest.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 1.0e7;
        columnStratigraphy::depositOntoColumnStratigraphy(state, columnIndex, sedimentRequest);
    }
    // Strip solutes on column 2 for controlled Steefel & Lasaga (1994) reactive-solute cementation A/B check.
    state.layers[1U].dissolvedSilicaAndIronSoluteFraction[2U] = 0.0F;
    state.layers[1U].dissolvedCarbonateSoluteFraction[2U] = 0.0F;
    state.layers[1U].dissolvedHaliteSaltsSoluteFraction[2U] = 0.0F;

    const auto bareSummary = columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(state, 0U, 400.0);
    const auto blanketedSummary = columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(state, 1U, 400.0);
    const double bareMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        290.0, 1'600.0, 10'000.0, bareSummary.totalThicknessMeters, 80'000.0,
        chronology::planetGenerationEnd.epochSeconds, bareSummary.thermalResistanceSquareMeterKelvinPerWatt, 0.0);
    const double blanketedMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        290.0, 1'600.0, 10'000.0, blanketedSummary.totalThicknessMeters, 80'000.0,
        chronology::planetGenerationEnd.epochSeconds, blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt, 0.0);

    // Compaction dewatering + Walderhaug/Steefel-Lasaga cementation over 200 kyr transient burial window.
    const double poreFluidBeforeColumnOne = state.layers[1U].poreFluidMassPerAreaKilogramsPerSquareMeter[1U];
    const float porosityBeforeColumnOne = state.layers[1U].porosityFraction[1U];
    const double durationSeconds = 2.0e5 * chronology::secondsPerJulianYear;
    const auto diagenesisSolute = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
        state, 1U, 300.0, 420.0, 0.0, 0.065, 9.81, durationSeconds, 1'600.0, 80'000.0);
    const auto diagenesisPure = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
        state, 2U, 300.0, 420.0, 0.0, 0.065, 9.81, durationSeconds, 1'600.0, 80'000.0);
    const double poreFluidAfterColumnOne = state.layers[1U].poreFluidMassPerAreaKilogramsPerSquareMeter[1U];
    const double fluidClosureDrift =
        std::abs((poreFluidAfterColumnOne + diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter) -
                 poreFluidBeforeColumnOne) /
        std::max(poreFluidBeforeColumnOne, 1.0);
    const float porosityAfterColumnOne = state.layers[1U].porosityFraction[1U];
    const float cementationSolute = state.layers[1U].cementationFraction[1U];
    const float cementationPure = state.layers[1U].cementationFraction[2U];

    if (currentTest.verbose) {
        std::printf("  [Blanketing & Dewatering] R_th=%.0f->%.0f m2K/W T_moho=%.1f->%.1f K phi=%.3f->%.3f "
                    "expelled=%.2e kg/m2 cement(solute=%.3f vs pure=%.3f) drift=%.2e\n",
                    bareSummary.thermalResistanceSquareMeterKelvinPerWatt,
                    blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt, bareMohoKelvin, blanketedMohoKelvin,
                    porosityBeforeColumnOne, porosityAfterColumnOne,
                    diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter, cementationSolute,
                    cementationPure, fluidClosureDrift);
    }
    requireSimulationCondition(
        failures,
        blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt >
                1.5 * bareSummary.thermalResistanceSquareMeterKelvinPerWatt &&
            blanketedMohoKelvin > bareMohoKelvin + 30.0 && porosityAfterColumnOne < 0.70F * porosityBeforeColumnOne &&
            diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 &&
            diagenesisPure.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 &&
            cementationSolute > cementationPure && fluidClosureDrift < 1.0e-15,
        "Porous sedimentary cover increases serial R_th and Moho temperature, compacts with exact pore-fluid "
        "dewatering closure (< 1e-15), and accelerates cementation with reactive solutes");
}

void checkJordanKeelInvariantAndImpactBasinShockContinuity(int& failures) {
    // 1. Jordan (1978) H_c + H_keel <= H_L invariant clamping check.
    double lithosphereMeters = 90'000.0;
    double cratonicKeelMeters = 80'000.0;
    const double thickCrustMeters = 55'000.0;
    planetColumns::enforceColumnLithosphereKeelInvariant(lithosphereMeters, cratonicKeelMeters, thickCrustMeters);
    requireSimulationCondition(failures,
                               cratonicKeelMeters + thickCrustMeters <= lithosphereMeters + 1.0e-9 &&
                                   std::abs(cratonicKeelMeters - 35'000.0) < 1.0e-6,
                               "Jordan (1978) invariant clamps H_c + H_keel <= H_L cleanly under thickened crust");

    // 2. Single-pass resolved impact basin shock+fallback thermal deposition continuity across D = 2h.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U; // h ~ 446 km -> 2h ~ 892 km
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(),
                               "L4 initializes for resolved impact basin D = 2h continuity check");
    if (!baseState) {
        return;
    }
    setUniformCoolCrustState(*baseState, 20'000.0, 15'000.0, 290.0, 60'000.0);

    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const core::Vector3Double impactDirection = baseState->grid->cellDirections[0U];

    auto runImpactForImpactorDiameter = [&](double impactorDiameterMeters, double& peakTemperatureOut,
                                            double& energyDriftOut, std::uint32_t& resolvedCountOut) -> bool {
        auto state = *baseState;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(state);
        const double mass = species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) *
                            std::pow(impactorDiameterMeters, 3);
        const crustalImpacts::PhysicalBolideImpactEvent bolide{
            .impactTimeSeconds = 1.0e14,
            .impactDirectionUnit = impactDirection,
            .projectileMassKilograms = mass,
            .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
            .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
            .impactSpeedMetersPerSecond = 17'000.0,
            .impactAngleRadians = 0.25 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = 0.5 * mass * 17'000.0 * 17'000.0,
        };
        const std::array<crustalImpacts::PhysicalBolideImpactEvent, 1U> events{bolide};
        auto applied = columnImpacts::applyBolideImpactEventsToCandidate(state, events);
        if (!applied) {
            return false;
        }
        const auto& summary = *applied;
        const auto verified = planetColumns::verifyPlanetColumnStep(*baseState, state);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(state);
        const double actualEnergyGain =
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.coreInternalEnergyJoules, beforeBalance.coreInternalEnergyCompensationJoules,
                afterBalance.coreInternalEnergyJoules, afterBalance.coreInternalEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.mantleInternalEnergyJoules, beforeBalance.mantleInternalEnergyCompensationJoules,
                afterBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.crustInternalEnergyJoules, beforeBalance.crustInternalEnergyCompensationJoules,
                afterBalance.crustInternalEnergyJoules, afterBalance.crustInternalEnergyCompensationJoules) +
            (afterBalance.volatileAndAtmosphereInternalEnergyJoules -
             beforeBalance.volatileAndAtmosphereInternalEnergyJoules);
        const double expectedEnergyGain =
            planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.incomingEnthalpyJoules,
                                                         beforeBalance.bolideLedger.incomingEnthalpyCompensationJoules,
                                                         afterBalance.bolideLedger.incomingEnthalpyJoules,
                                                         afterBalance.bolideLedger.incomingEnthalpyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                beforeBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules,
                afterBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                afterBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.bolideLedger.shockThermalEnergyJoules,
                beforeBalance.bolideLedger.shockThermalEnergyCompensationJoules,
                afterBalance.bolideLedger.shockThermalEnergyJoules,
                afterBalance.bolideLedger.shockThermalEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.seismicEnergyJoules,
                                                         beforeBalance.bolideLedger.seismicEnergyCompensationJoules,
                                                         afterBalance.bolideLedger.seismicEnergyJoules,
                                                         afterBalance.bolideLedger.seismicEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(beforeBalance.bolideLedger.ejectaWorkEnergyJoules,
                                                         beforeBalance.bolideLedger.ejectaWorkEnergyCompensationJoules,
                                                         afterBalance.bolideLedger.ejectaWorkEnergyJoules,
                                                         afterBalance.bolideLedger.ejectaWorkEnergyCompensationJoules) -
            (afterBalance.cumulativeEscapedAtmosphericEnergyJoules -
             beforeBalance.cumulativeEscapedAtmosphericEnergyJoules);
        energyDriftOut =
            std::abs(actualEnergyGain - expectedEnergyGain) / std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
        peakTemperatureOut = *std::ranges::max_element(state.crustTemperatureKelvin);
        resolvedCountOut = summary.resolvedBasinCount;
        return verified.has_value();
    };

    // Bracket the D = 2h resolved-basin threshold on L4 (cellSpacing ~ 446 km -> 2h ~ 892 km).
    double subResolvedPeakKelvin = 0.0;
    double subResolvedEnergyDrift = 1.0;
    std::uint32_t subResolvedCount = 0U;
    double resolvedPeakKelvin = 0.0;
    double resolvedEnergyDrift = 1.0;
    std::uint32_t resolvedCount = 0U;
    const bool subOk =
        runImpactForImpactorDiameter(80'000.0, subResolvedPeakKelvin, subResolvedEnergyDrift, subResolvedCount);
    const bool resolvedOk =
        runImpactForImpactorDiameter(120'000.0, resolvedPeakKelvin, resolvedEnergyDrift, resolvedCount);
    if (currentTest.verbose) {
        std::printf("  [Impact D=2h Single-Pass] sub=(resolved=%u Tmax=%.1f K dE=%.2e) "
                    "res=(resolved=%u Tmax=%.1f K dE=%.2e)\n",
                    subResolvedCount, subResolvedPeakKelvin, subResolvedEnergyDrift, resolvedCount, resolvedPeakKelvin,
                    resolvedEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        subOk && resolvedOk && subResolvedCount == 0U && resolvedCount == 1U && subResolvedEnergyDrift < 1.0e-14 &&
            resolvedEnergyDrift < 1.0e-14 && resolvedPeakKelvin >= subResolvedPeakKelvin * 0.5 &&
            resolvedPeakKelvin <= subResolvedPeakKelvin * 2.5,
        "Resolved impact basin single-pass combined shock+fallback deposition conserves energy (< 1e-14) smoothly "
        "across D = 2h");
}

void checkAngularUnconformityTopDownExhumationAndBasalSpreading(int& failures) {
    columnStratigraphy::ColumnStratigraphyState state{};
    columnStratigraphy::initializeColumnStratigraphyState(state, 1U, 4U);

    // Moho crystalline basement: unit 0 = 6 km basalt, unit 1 = 15 km felsic, damaged by brittle tectonics.
    const double maficMassPerArea = 6'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    const double felsicMassPerArea = 15'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, 0U, maficMassPerArea, 0.0, 0.5F, 1U);
    columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, 0U, 0.0, felsicMassPerArea, 0.6F, 2U);
    columnStratigraphy::imprintTectonicDamageAndFabricOnColumnStratigraphy(state, 0U, 0.55, 0.75, 1.0, 0.5);

    // Deposit 500 m wet coarse clastic cover after a tectonic hiatus -> must open unit 2 with sharp unconformity.
    const double coverSolidPerArea = 500.0 * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::StratigraphicDepositionRequest coverRequest{};
    coverRequest.felsicSilicateMassPerAreaKilogramsPerSquareMeter = coverSolidPerArea;
    coverRequest.coarseClasticMassPerAreaKilogramsPerSquareMeter = coverSolidPerArea;
    coverRequest.initialPorosityFraction = 0.40F;
    coverRequest.depositionTimeGigayears = 1.2F;
    coverRequest.subaqueousDeposition = true;
    coverRequest.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 1.0e6;
    const double drawnFluid = columnStratigraphy::depositOntoColumnStratigraphy(state, 0U, coverRequest);

    const std::uint8_t unitsAfterDeposition = state.activeUnitCount[0U];
    const auto coverUnit = columnStratigraphy::readStratigraphicHorizonUnit(state, 0U, 2U);

    // Basal Poiseuille spreading removes 2 km of crystalline felsic strictly from basal units without touching cover.
    const double basalWithdrawRequest = 2'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    const double basalWithdrawn =
        columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(state, 0U, basalWithdrawRequest);
    const auto coverAfterSpreading = columnStratigraphy::readStratigraphicHorizonUnit(state, 0U, 2U);

    // Top-down erosion strips the entire 500 m clastic cover, exhuming crystalline felsic basement & liberating fluid.
    const auto excavation =
        columnStratigraphy::excavateColumnStratigraphyTopDown(state, 0U, coverSolidPerArea, false, true, 1.0);
    const auto exhumedTop = columnStratigraphy::readExposedTopHorizonUnit(state, 0U);
    const auto exhumedLithology = columnStratigraphy::classifyHorizonDominantLithology(exhumedTop);
    const double fluidLiberationError =
        std::abs(excavation.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter - drawnFluid) /
        std::max(drawnFluid, 1.0);

    if (currentTest.verbose) {
        std::printf("  [Unconformity & Exhumation] units=%u->%u unconf=%.2f basalWithdrawn=%.2e coverFluidErr=%.2e "
                    "exhumedFelsic=%d\n",
                    static_cast<unsigned>(unitsAfterDeposition), static_cast<unsigned>(state.activeUnitCount[0U]),
                    coverUnit.basalUnconformitySharpness, basalWithdrawn, fluidLiberationError,
                    exhumedLithology == columnStratigraphy::HorizonDominantLithology::CrystallineFelsic ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        unitsAfterDeposition == 3U && coverUnit.basalUnconformitySharpness >= 0.35F &&
            std::abs(basalWithdrawn - basalWithdrawRequest) <= 1.0e-9 * basalWithdrawRequest &&
            std::abs(coverAfterSpreading.coarseClasticMassPerAreaKilogramsPerSquareMeter - coverSolidPerArea) <=
                1.0e-9 * coverSolidPerArea &&
            state.activeUnitCount[0U] == 2U &&
            exhumedLithology == columnStratigraphy::HorizonDominantLithology::CrystallineFelsic &&
            fluidLiberationError < 1.0e-14 && state.erosionHiatusPending[0U] == 1U,
        "Angular unconformity forms over damaged basement, Moho spreading preserves cover, and top-down erosion "
        "exhumes crystalline basement while conservatively liberating pore fluid");
}

void checkLevelFourBitwiseParityAndLevelSixOperatorOverhead(int& failures) {
    core::WorkQueue workQueue(4U);

    // 1. L4 (2,562 columns) full coupled advancePlanetColumns 1T == 4T bitwise stratigraphy & balance closure.
    planetColumns::PlanetParameters levelFourParameters{};
    levelFourParameters.seed = 42U;
    levelFourParameters.subdivisionLevel = 4U;
    auto levelFourInitialized = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, levelFourInitialized.has_value(), "L4 initializes for 1T == 4T parity check");
    if (levelFourInitialized) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
        };
        const planetEvolution::PlanetStepInputs singleInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
        const planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
        auto singleStep = planetEvolution::advancePlanetColumns(*levelFourInitialized, interval, singleInputs);
        auto multiStep = planetEvolution::advancePlanetColumns(*levelFourInitialized, interval, multiInputs);
        const bool levelFourParity =
            singleStep.has_value() && multiStep.has_value() &&
            stratigraphyLayersBitwiseEqual(singleStep->columns.stratigraphy, multiStep->columns.stratigraphy, true) &&
            vectorsBitwiseEqual(singleStep->columns.crustalTotalThicknessMeters,
                                multiStep->columns.crustalTotalThicknessMeters) &&
            vectorsBitwiseEqual(singleStep->columns.crustalHydrostaticMomentKilogramsPerMeter,
                                multiStep->columns.crustalHydrostaticMomentKilogramsPerMeter) &&
            vectorsBitwiseEqual(singleStep->columns.crustalThermalResistanceSquareMeterKelvinPerWatt,
                                multiStep->columns.crustalThermalResistanceSquareMeterKelvinPerWatt);
        requireSimulationCondition(
            failures, levelFourParity,
            "L4 coupled advancePlanetColumns preserves exact 1T == 4T bitwise parity across stratigraphy and derived "
            "2D aggregates");
    }

    // 2. L6 (40,962 columns) multi-horizon ColumnStratigraphy operator benchmark (< 1.0 ms/step) + 1T == 4T parity.
    planetColumns::PlanetParameters levelSixParameters{};
    levelSixParameters.seed = 42U;
    levelSixParameters.subdivisionLevel = 6U;
    levelSixParameters.enableAtmosphere = false;
    auto levelSixInitialized = planetEvolution::initializePlanetColumns(levelSixParameters);
    requireSimulationCondition(failures, levelSixInitialized.has_value(),
                               "L6 (40,962 columns) initializes for stratigraphy operator overhead and parity check");
    if (!levelSixInitialized) {
        return;
    }
    auto levelSixColumns = std::move(*levelSixInitialized);
    const std::uint32_t cellCount = levelSixColumns.columnCount();
    columnStratigraphy::ensureStratigraphySlotCapacity(levelSixColumns.stratigraphy, 4U);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columnIndex % 3U == 0U) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                levelSixColumns.stratigraphy, columnIndex, 0.0,
                18'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter, 0.5F, 0U);
        }
        if (columnIndex % 5U == 0U) {
            columnStratigraphy::StratigraphicDepositionRequest request{};
            request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 4.0e5;
            request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = 8.0e4;
            request.initialPorosityFraction = 0.30F;
            request.initialCementationFraction = 0.25F;
            columnStratigraphy::depositOntoColumnStratigraphy(levelSixColumns.stratigraphy, columnIndex, request);
        }
    }

    auto levelSixSingle = levelSixColumns;
    auto levelSixMulti = levelSixColumns;
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixSingle, nullptr);
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixMulti, &workQueue);

    const bool levelSixParity =
        vectorsBitwiseEqual(levelSixSingle.crustalTotalThicknessMeters, levelSixMulti.crustalTotalThicknessMeters) &&
        vectorsBitwiseEqual(levelSixSingle.crustalAiryElevationMeters, levelSixMulti.crustalAiryElevationMeters) &&
        vectorsBitwiseEqual(levelSixSingle.crustalHydrostaticMomentKilogramsPerMeter,
                            levelSixMulti.crustalHydrostaticMomentKilogramsPerMeter) &&
        vectorsBitwiseEqual(levelSixSingle.crustalThermalResistanceSquareMeterKelvinPerWatt,
                            levelSixMulti.crustalThermalResistanceSquareMeterKelvinPerWatt);

    // Measure median per-step L6 refresh + snapshot copy time across 15 iterations on core::WorkQueue.
    columnStratigraphy::ColumnStratigraphyState snapshot{};
    columnStratigraphy::prepareActiveStratigraphySnapshotCapacity(levelSixMulti.stratigraphy, snapshot);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    std::vector<double> refreshMilliseconds{};
    std::vector<double> snapshotMilliseconds{};
    constexpr int benchmarkIterations = 15;
    refreshMilliseconds.reserve(benchmarkIterations);
    snapshotMilliseconds.reserve(benchmarkIterations);
    for (int iteration = 0; iteration < benchmarkIterations; ++iteration) {
        const auto refreshStart = std::chrono::steady_clock::now();
        planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixMulti, &workQueue);
        refreshMilliseconds.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - refreshStart).count());

        const auto snapshotStart = std::chrono::steady_clock::now();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, &workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                columnStratigraphy::copyActiveStratigraphySnapshotRange(levelSixMulti.stratigraphy, snapshot,
                                                                        beginIndex, endIndex);
            });
        snapshotMilliseconds.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - snapshotStart).count());
    }
    std::ranges::sort(refreshMilliseconds);
    std::ranges::sort(snapshotMilliseconds);
    const double medianRefreshMilliseconds = refreshMilliseconds[benchmarkIterations / 2];
    const double medianSnapshotMilliseconds = snapshotMilliseconds[benchmarkIterations / 2];
    const bool snapshotMatches = stratigraphyLayersBitwiseEqual(levelSixMulti.stratigraphy, snapshot, false);

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    constexpr double maximumOperatorMilliseconds = 20.0;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
    constexpr double maximumOperatorMilliseconds = 20.0;
#else
    constexpr double maximumOperatorMilliseconds = 1.0;
#endif
#else
    constexpr double maximumOperatorMilliseconds = 1.0;
#endif
    if (currentTest.verbose) {
        std::printf("  [L6 %u columns Benchmark] refreshMedian=%.3f ms/step snapshotMedian=%.3f ms/step "
                    "limit=%.1f ms/step 1T==4T=%d snapshotExact=%d\n",
                    cellCount, medianRefreshMilliseconds, medianSnapshotMilliseconds, maximumOperatorMilliseconds,
                    levelSixParity ? 1 : 0, snapshotMatches ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        cellCount == 40'962U && levelSixParity && snapshotMatches &&
            medianRefreshMilliseconds < maximumOperatorMilliseconds &&
            medianSnapshotMilliseconds < maximumOperatorMilliseconds,
        "L6 (40,962 columns) ColumnStratigraphy derived refresh and snapshot copy achieve 1T == 4T parity and "
        "< 1.0 ms/step release overhead on WorkQueue");
}

void checkSeedFortyTwoEarlyEvolutionEliminatesCarbonateNeedles(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 5U; // 10,242 columns
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L5 initializes for 0 -> 150 Myr Fix #3 carbonate/elevation regression");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpointsMillionYears[] = {5.0,  10.0, 20.0,  30.0,  40.0,  50.0,  60.0,  70.0,
                                              80.0, 90.0, 100.0, 110.0, 120.0, 130.0, 140.0, 150.0};

    double elapsedMillionYears = 0.0;
    double maximumMassDrift = 0.0;
    double maximumEnergyDrift = 0.0;
    double peakCarbonateThicknessMeters = 0.0;
    double finalPeakCarbonateThicknessMeters = 0.0;
    double peakElevationMeters = -1.0e9;
    double maximumEffectiveKeelExcessMeters = 0.0;
    double maximumRawKeelExcessMeters = 0.0;
    std::uint32_t peakActiveUnits = 0U;

    for (const double targetMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStep = elapsedMillionYears < 10.0 ? 5.0 : 10.0;
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStep);
            const time::PhysicalInterval interval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(elapsedMillionYears * secondsPerMillionYears))},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(stepMillionYears * secondsPerMillionYears))},
            };
            const auto beforeBalance = planetColumns::computePlanetColumnBalance(state, &workQueue);
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            requireSimulationCondition(failures, next.has_value(),
                                       "Seed 42 L5 early 0 -> 150 Myr step succeeds without balance rejection");
            if (!next) {
                return;
            }
            const auto& afterBalance = next->balance;
            const double totalEscapedDelta =
                (afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms) +
                (afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                 beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms) +
                (afterBalance.cumulativeEscapedNitrogenMassKilograms -
                 beforeBalance.cumulativeEscapedNitrogenMassKilograms) +
                (afterBalance.cumulativeEscapedOxygenMassKilograms -
                 beforeBalance.cumulativeEscapedOxygenMassKilograms) +
                (afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                 beforeBalance.cumulativeEscapedSilicateVaporMassKilograms);
            const double bolideAccretedDelta = (afterBalance.bolideLedger.totalIronAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalIronAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalSilicateAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalSilicateAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalVolatileAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalVolatileAccretedMassKilograms());
            const double massDrift = std::abs((afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) +
                                              totalEscapedDelta - bolideAccretedDelta) /
                                     std::max(beforeBalance.totalMassKilograms, 1.0);
            const double energyExchange =
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiogenicHeatJoules,
                                                             beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
                                                             afterBalance.cumulativeRadiogenicHeatJoules,
                                                             afterBalance.cumulativeRadiogenicHeatCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.cumulativeSolarInputEnergyJoules,
                    beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
                    afterBalance.cumulativeSolarInputEnergyJoules,
                    afterBalance.cumulativeSolarInputEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.incomingEnthalpyJoules,
                    beforeBalance.bolideLedger.incomingEnthalpyCompensationJoules,
                    afterBalance.bolideLedger.incomingEnthalpyJoules,
                    afterBalance.bolideLedger.incomingEnthalpyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                    beforeBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules,
                    afterBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                    afterBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.shockThermalEnergyJoules,
                    beforeBalance.bolideLedger.shockThermalEnergyCompensationJoules,
                    afterBalance.bolideLedger.shockThermalEnergyJoules,
                    afterBalance.bolideLedger.shockThermalEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.seismicEnergyJoules,
                    beforeBalance.bolideLedger.seismicEnergyCompensationJoules,
                    afterBalance.bolideLedger.seismicEnergyJoules,
                    afterBalance.bolideLedger.seismicEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.ejectaWorkEnergyJoules,
                    beforeBalance.bolideLedger.ejectaWorkEnergyCompensationJoules,
                    afterBalance.bolideLedger.ejectaWorkEnergyJoules,
                    afterBalance.bolideLedger.ejectaWorkEnergyCompensationJoules) -
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiatedEnergyJoules,
                                                             beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
                                                             afterBalance.cumulativeRadiatedEnergyJoules,
                                                             afterBalance.cumulativeRadiatedEnergyCompensationJoules) -
                (afterBalance.cumulativeEscapedAtmosphericEnergyJoules -
                 beforeBalance.cumulativeEscapedAtmosphericEnergyJoules);
            const double energyDrift =
                std::abs((afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) -
                         energyExchange) /
                std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
            maximumMassDrift = std::max(maximumMassDrift, massDrift);
            maximumEnergyDrift = std::max(maximumEnergyDrift, energyDrift);

            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;

            const auto& grid = *state.grid;
            double stepPeakCarbonate = 0.0;
            for (std::uint32_t columnIndex = 0U; columnIndex < state.columnCount(); ++columnIndex) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double carbonateThicknessMeters =
                    (state.crustCarbonateCarbonDioxideMassKilograms[columnIndex] *
                     columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass) /
                    (cellArea * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter);
                stepPeakCarbonate = std::max(stepPeakCarbonate, carbonateThicknessMeters);
                peakCarbonateThicknessMeters = std::max(peakCarbonateThicknessMeters, carbonateThicknessMeters);
                peakElevationMeters = std::max(peakElevationMeters, state.elevationMeters[columnIndex]);
                peakActiveUnits = std::max(peakActiveUnits,
                                           static_cast<std::uint32_t>(state.stratigraphy.activeUnitCount[columnIndex]));
                const auto geometry = planetColumns::computeColumnLithosphereGeometry(state, columnIndex);
                if (geometry.effectiveSubMohoKeelThicknessMeters > 0.0) {
                    const double effectiveExcess =
                        (geometry.totalCrustThicknessMeters + geometry.effectiveSubMohoKeelThicknessMeters) -
                        geometry.thermalLithosphereThicknessMeters;
                    maximumEffectiveKeelExcessMeters = std::max(maximumEffectiveKeelExcessMeters, effectiveExcess);
                }
                if (state.cratonicKeelThicknessMeters[columnIndex] > 0.0) {
                    const double rawExcessMeters = (state.crustalTotalThicknessMeters[columnIndex] +
                                                    state.cratonicKeelThicknessMeters[columnIndex]) -
                                                   state.lithosphereThicknessMeters[columnIndex];
                    maximumRawKeelExcessMeters = std::max(maximumRawKeelExcessMeters, rawExcessMeters);
                }
            }
            finalPeakCarbonateThicknessMeters = stepPeakCarbonate;
        }
    }

    if (currentTest.verbose) {
        std::printf("  [Seed 42 L5 0->150 Myr] peakCarbonate=%.1f m finalPeakCarbonate=%.1f m peakElevation=%.1f m "
                    "peakUnits=%u effectiveKeelExcess=%.2e m rawKeelExcess=%.1f m massDrift=%.2e energyDrift=%.2e\n",
                    peakCarbonateThicknessMeters, finalPeakCarbonateThicknessMeters, peakElevationMeters,
                    peakActiveUnits, maximumEffectiveKeelExcessMeters, maximumRawKeelExcessMeters, maximumMassDrift,
                    maximumEnergyDrift);
    }
    requireSimulationCondition(failures,
                               peakCarbonateThicknessMeters < 15'000.0 &&
                                   finalPeakCarbonateThicknessMeters < 10'000.0 && peakElevationMeters < 15'000.0 &&
                                   maximumEffectiveKeelExcessMeters <= 1.0e-9 && maximumRawKeelExcessMeters < 500.0 &&
                                   maximumMassDrift < 1.0e-13 && maximumEnergyDrift < 1.0e-13,
                               "Seed 42 L5 0->150 Myr eliminates > 10-15 km carbonate pileups and +38.7 km stagnation "
                               "needles while preserving "
                               "H_c + H_keel <= H_L and < 1e-13 mass/energy closure");
}

} // namespace

int runColumnStratigraphyCoreTests() {
    int failures = 0;
    checkSingleSourceOfTruthCapacitySixteenAndPoreFluidBalance(failures);
    checkSymmetricIsostasyAndHorizontalGpeForCarbonateAndStratification(failures);
    checkLocalThermalDecarbonationAndPoreDehydrationUnderCoolGlobalMean(failures);
    checkThermalBlanketingAndBurialCompactionDewatering(failures);
    checkJordanKeelInvariantAndImpactBasinShockContinuity(failures);
    checkAngularUnconformityTopDownExhumationAndBasalSpreading(failures);
    checkLevelFourBitwiseParityAndLevelSixOperatorOverhead(failures);
    return failures;
}

int runColumnStratigraphyIntegrationTests() {
    int failures = 0;
    checkSeedFortyTwoEarlyEvolutionEliminatesCarbonateNeedles(failures);
    return failures;
}

} // namespace derivean::simulation::test
