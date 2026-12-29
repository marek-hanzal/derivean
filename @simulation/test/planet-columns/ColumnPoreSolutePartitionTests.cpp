#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

[[nodiscard]] double computeRelativeMassDrift(double actual, double expected) noexcept {
    return std::abs(actual - expected) / std::max(std::abs(expected), 1.0);
}

} // namespace

void runColumnPoreSolutePartitionRegressionChecks(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 2U;
    parameters.seed = 42ULL;
    parameters.enableAtmosphere = true;
    auto built = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, built.has_value(), "Pore-solute partition regression fixture initializes");
    if (!built) {
        return;
    }

    auto dehydrationColumns = std::move(*built);
    setUniformCoolCrustState(dehydrationColumns, 7'000.0, 0.0, 320.0, 40'000.0);
    dehydrationColumns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;

    // 1. Repeated hot exponential dehydration driving pore fluid from 1000 kg/m^2 through and below IEEE-754
    //    subnormals must keep strict solubility bounds at every step and conserve 100% of water and solutes.
    const std::size_t columnIndex = 0U;
    const std::uint32_t unitIndex = 0U;
    auto hotUnit =
        columnStratigraphy::readStratigraphicHorizonUnit(dehydrationColumns.stratigraphy, columnIndex, unitIndex);
    hotUnit.porosityFraction = 0.05F;
    hotUnit.poreFluidMassPerAreaKilogramsPerSquareMeter = 1'000.0;
    hotUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.14;
    hotUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.116;
    hotUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 420.0;
    columnStratigraphy::syncStratigraphicUnitSoluteFractionsFromMasses(hotUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(dehydrationColumns.stratigraphy, columnIndex, unitIndex, hotUnit);
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(dehydrationColumns, columnIndex);

    bool allDehydrationStepsValid = planetColumns::validatePlanetColumnsState(dehydrationColumns).has_value();
    double releasedFluidTotal = 0.0;
    double releasedCarbonateTotal = 0.0;
    double releasedSilicaTotal = 0.0;
    double releasedHaliteTotal = 0.0;
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    for (int stepIndex = 0; stepIndex < 100 && allDehydrationStepsValid; ++stepIndex) {
        const auto stepOutput = columnStratigraphy::evolveSingleColumnLayeredDecarbonationAndDehydration(
            dehydrationColumns.stratigraphy, columnIndex, 950.0, 1'100.0, 0.0, 0.12, 9.81, oneMegayearSeconds, 1'900.0,
            40'000.0);
        releasedFluidTotal += stepOutput.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter;
        releasedCarbonateTotal += stepOutput.dehydratedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
        releasedSilicaTotal += stepOutput.dehydratedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
        releasedHaliteTotal += stepOutput.dehydratedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(dehydrationColumns, columnIndex);
        allDehydrationStepsValid = planetColumns::validatePlanetColumnsState(dehydrationColumns).has_value();
    }
    const auto finalUnit =
        columnStratigraphy::readStratigraphicHorizonUnit(dehydrationColumns.stratigraphy, columnIndex, unitIndex);
    const bool dehydrationClosed = finalUnit.poreFluidMassPerAreaKilogramsPerSquareMeter == 0.0 &&
                                   finalUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter == 0.0 &&
                                   finalUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter == 0.0 &&
                                   finalUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter == 0.0 &&
                                   computeRelativeMassDrift(releasedFluidTotal, 1'000.0) < 1.0e-12 &&
                                   computeRelativeMassDrift(releasedCarbonateTotal, 0.14) < 1.0e-12 &&
                                   computeRelativeMassDrift(releasedSilicaTotal, 0.116) < 1.0e-12 &&
                                   computeRelativeMassDrift(releasedHaliteTotal, 420.0) < 1.0e-12;
    requireSimulationCondition(failures, allDehydrationStepsValid && dehydrationClosed,
                               "Repeated hot pore-fluid dehydration to zero preserves validity and mass closure");

    // 2. Direct subnormal round-to-even trap (4*DBL_TRUE_MIN water + 1*DBL_TRUE_MIN halite -> 1/3 > 0.30 if unguarded).
    const double trueMinimum = std::numeric_limits<double>::denorm_min();
    columnStratigraphy::StratigraphicHorizonUnit subnormalUnit{};
    subnormalUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.0e6;
    subnormalUnit.poreFluidMassPerAreaKilogramsPerSquareMeter = 4.0 * trueMinimum;
    subnormalUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 1.0 * trueMinimum;
    columnStratigraphy::syncStratigraphicUnitSoluteFractionsFromMasses(subnormalUnit);
    const auto subnormalPartition =
        columnStratigraphy::partitionUnitPoreFluidAndSolutesByRemovalFraction(subnormalUnit, 0.5);
    const bool subnormalFlushedConservatively =
        subnormalUnit.poreFluidMassPerAreaKilogramsPerSquareMeter == 0.0 &&
        subnormalUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter == 0.0 &&
        subnormalUnit.dissolvedHaliteSaltsSoluteFraction == 0.0F &&
        subnormalPartition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter == 4.0 * trueMinimum &&
        subnormalPartition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter == 1.0 * trueMinimum;

    // 3. Normal-magnitude horizon near halite saturation under extreme near-100% single-step decay (exp(-36)).
    columnStratigraphy::StratigraphicHorizonUnit extremeDecayUnit{};
    extremeDecayUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.0e6;
    extremeDecayUnit.poreFluidMassPerAreaKilogramsPerSquareMeter = 1'000.0;
    extremeDecayUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 420.0;
    columnStratigraphy::syncStratigraphicUnitSoluteFractionsFromMasses(extremeDecayUnit);
    const double retainedFluidAfterExtremeDecay = columnStratigraphy::computeExponentiallyRetainedMass(1'000.0, 36.0);
    const auto extremePartition = columnStratigraphy::partitionUnitPoreFluidAndSolutesByRetainedFluid(
        extremeDecayUnit, retainedFluidAfterExtremeDecay);
    const double extremeSolutionMass = extremeDecayUnit.poreFluidMassPerAreaKilogramsPerSquareMeter +
                                       extremeDecayUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
    const double extremeHaliteFraction =
        extremeSolutionMass > 0.0
            ? (extremeDecayUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter / extremeSolutionMass)
            : 0.0;
    const bool extremeDecayValid =
        extremeDecayUnit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 &&
        extremeHaliteFraction <=
            columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::haliteSaltsAqueousSoluteIndex]
                .maximumPhysicalSolutionMassFraction &&
        computeRelativeMassDrift(extremeDecayUnit.poreFluidMassPerAreaKilogramsPerSquareMeter +
                                     extremePartition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter,
                                 1'000.0) < 1.0e-14 &&
        computeRelativeMassDrift(extremeDecayUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +
                                     extremePartition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
                                 420.0) < 1.0e-14;

    // 4. Conservative horizontal advection on a subnormal horizon (4*trueMin * 0.6 -> 2*trueMin, 1*trueMin * 0.6 -> 1).
    auto advectionColumns = dehydrationColumns;
    auto advectionUnit =
        columnStratigraphy::readStratigraphicHorizonUnit(advectionColumns.stratigraphy, columnIndex, unitIndex);
    advectionUnit.poreFluidMassPerAreaKilogramsPerSquareMeter = 4.0 * trueMinimum;
    advectionUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    advectionUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    advectionUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 1.0 * trueMinimum;
    columnStratigraphy::syncStratigraphicUnitSoluteFractionsFromMasses(advectionUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(advectionColumns.stratigraphy, columnIndex, unitIndex,
                                                      advectionUnit);
    const auto snapshotStratigraphy = advectionColumns.stratigraphy;
    const auto advectionOutput = columnStratigraphy::applyConservativeStratigraphyAdvectionForColumn(
        advectionColumns.stratigraphy, snapshotStratigraphy, columnIndex,
        columnStratigraphy::SelfRetentionAdvectionFractions{
            .retainedBasaltFraction = 1.0,
            .retainedFelsicFraction = 1.0,
            .retainedIronFraction = 1.0,
            .retainedVolatileAndCarbonateFraction = 0.6,
            .subductedCarbonateAndFluidFraction = 0.0,
        },
        {});
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(advectionColumns, columnIndex);
    const bool advectionSubnormalValid =
        planetColumns::validatePlanetColumnsState(advectionColumns).has_value() &&
        advectionOutput.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter == 2.0 * trueMinimum &&
        advectionOutput.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter == 1.0 * trueMinimum;

    requireSimulationCondition(failures, subnormalFlushedConservatively && extremeDecayValid && advectionSubnormalValid,
                               "Subnormal round-to-even removal, near-100% decay, and sub-floor advection preserve "
                               "solubility bounds and exact mass closure");
}

} // namespace derivean::simulation::test::columnStratigraphySuite
