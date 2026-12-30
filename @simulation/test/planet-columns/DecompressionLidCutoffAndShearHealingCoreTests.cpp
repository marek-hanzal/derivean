#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionAccumulator.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

void configureSolidTestColumn(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                              double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
                              double lithosphereThicknessMeters, double basaltThicknessMeters,
                              double felsicThicknessMeters, double cratonicKeelThicknessMeters) {
    const double areaSquareMeters = columns.grid->cellAreasSquareMeters[cellIndex];
    const double basaltMass =
        basaltThicknessMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters;
    const double felsicMass =
        felsicThicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters;
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = std::min(1000.0, surfaceTemperatureKelvin + 420.0);
    columns.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
    columns.lithosphereThicknessMeters[cellIndex] = std::max(
        lithosphereThicknessMeters, basaltThicknessMeters + felsicThicknessMeters + cratonicKeelThicknessMeters);
    columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelThicknessMeters;
    columns.basaltMassKilograms[cellIndex] = basaltMass;
    columns.felsicMassKilograms[cellIndex] = felsicMass;
    columns.basaltThicknessMeters[cellIndex] = basaltThicknessMeters;
    columns.felsicThicknessMeters[cellIndex] = felsicThicknessMeters;
    columns.maficVolcanicEdificeThicknessMeters[cellIndex] = 0.0;
    columns.felsicVolcanicEdificeThicknessMeters[cellIndex] = 0.0;
    columns.brittleDamage[cellIndex] = 0.0;
    columns.waterMassKilograms[cellIndex] = 0.0;
    columns.surfaceIceMassKilograms[cellIndex] = 0.0;
    columns.surfaceIceFraction[cellIndex] = 0.0;
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    columns.crustInternalEnergyJoules[cellIndex] =
        bulk.totalMassKilograms *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[cellIndex],
                                                              bulk.felsicMassFraction, bulk.ironMassFraction);
    columns.mantleInternalEnergyJoules[cellIndex] =
        columns.mantleMassKilograms[cellIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
}

void checkThickLidDecompressionCutoffAndPostClinopyroxeneMelting(int& failures, core::WorkQueue& workQueue) {
    constexpr double earthGravity = 9.81;

    // 1. Direct decompression law checks (Stolper et al. 1981 3.5 GPa lid cutoff & Katz et al. 2003 post-cpx-out).
    const double thickLidExcessMeters = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
        2000.0, 1920.0, 130'000.0, 10'000.0, 15'000.0, earthGravity);
    requireSimulationNear(failures, "Thick 130 km lid (> 3.5 GPa) shuts off buoyant decompression melting identically",
                          thickLidExcessMeters, 0.0, 1.0e-12, "m");

    const double thinHotPlumeExcessMeters = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
        2010.0, 1920.0, 35'000.0, 25'000.0, 0.0, earthGravity);
    const double modernPassiveRidgeMeters =
        columnTectonics::computeAdiabaticDecompressionMeltMeters(1600.0, 7'000.0, 0.0, 0.0, earthGravity);
    if (currentTest.verbose) {
        std::printf("  [decompression] thickLid=%.2f m thinHotPlume=%.1f m modernRidge=%.1f m\n", thickLidExcessMeters,
                    thinHotPlumeExcessMeters, modernPassiveRidgeMeters);
    }
    requireSimulationCondition(
        failures, thinHotPlumeExcessMeters > 1'500.0 && thinHotPlumeExcessMeters < 15'000.0,
        "Hot Archean plume (2010 vs 1920 K) over 35 km oceanic lid yields positive post-cpx-out decompression melt");
    requireSimulationCondition(
        failures, modernPassiveRidgeMeters > 5'500.0 && modernPassiveRidgeMeters < 8'500.0,
        "Modern 1600 K passive ridge decompression melt remains in terrestrial 6-8 km MORB band");

    // 2. Coupled differentiation: thick craton stays unburied while hot thin-lid plume emplaces with 0.15 edifice
    // ratio,
    //    exact mass/energy closure, and exact 1T == 4T bitwise parity.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L2 decompression fixture initializes cleanly");
    if (!initialized) {
        return;
    }

    auto stateSingle = std::move(*initialized);
    for (std::uint32_t cellIndex = 0U; cellIndex < stateSingle.columnCount(); ++cellIndex) {
        configureSolidTestColumn(stateSingle, cellIndex, 285.0, 1920.0, 35'000.0, 24'000.0, 0.0, 0.0);
    }
    // Cell 0: thick mature craton (130 km lid, 15 km felsic, 95 km keel) over +80 K sub-continental blanketing anomaly.
    configureSolidTestColumn(stateSingle, 0U, 285.0, 2000.0, 130'000.0, 10'000.0, 15'000.0, 95'000.0);
    // Cell 1: hot thin-lid Archean plume (35 km lid, 24 km mafic plateau, 0 km felsic) at 2010 K.
    configureSolidTestColumn(stateSingle, 1U, 285.0, 2010.0, 35'000.0, 24'000.0, 0.0, 0.0);
    planetColumns::seedPlanetStratigraphyFromBulkScalars(stateSingle);
    planetColumns::computeColumnIsostasy(stateSingle);

    auto stateParallel = stateSingle;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(stateSingle);
    const double cratonInitialBasaltMass = stateSingle.basaltMassKilograms[0U];
    const double plumeInitialBasaltMeters = stateSingle.basaltThicknessMeters[1U];

    columnTectonics::CrustalDifferentiationWorkspace workspaceSingle{};
    columnTectonics::ColumnTectonicsStepSummary summarySingle{};
    columnTectonics::differentiateCrustalColumnsSubstep(stateSingle, 0.0, 0.0, workspaceSingle, summarySingle, nullptr,
                                                        nullptr, 0.0, 0.5);

    columnTectonics::CrustalDifferentiationWorkspace workspaceParallel{};
    columnTectonics::ColumnTectonicsStepSummary summaryParallel{};
    columnTectonics::differentiateCrustalColumnsSubstep(stateParallel, 0.0, 0.0, workspaceParallel, summaryParallel,
                                                        &workQueue, nullptr, 0.0, 0.5);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(stateSingle);
    const double massDrift = std::abs(afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) /
                             std::max(beforeBalance.totalMassKilograms, 1.0);
    const double energyDrift =
        std::abs(afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) /
        std::max(std::abs(beforeBalance.totalInternalEnergyJoules), 1.0);
    const double plumeAddedBasaltMeters = stateSingle.basaltThicknessMeters[1U] - plumeInitialBasaltMeters;
    const double expectedEdificeMeters =
        plumeAddedBasaltMeters * columnTectonics::decompressionMeltExtrusiveEdificeFraction;

    requireSimulationNear(failures, "Thick 130 km craton receives zero decompression basalt under +80 K anomaly",
                          stateSingle.basaltMassKilograms[0U] - cratonInitialBasaltMass, 0.0, 1.0e-6, "kg");
    requireSimulationNear(failures, "Thick 130 km craton accumulates zero extrusive volcanic edifice burial",
                          stateSingle.maficVolcanicEdificeThicknessMeters[0U], 0.0, 1.0e-12, "m");
    requireSimulationCondition(failures, plumeAddedBasaltMeters > 500.0,
                               "Hot thin-lid Archean plume emplaces decompression basalt plateau");
    requireSimulationNear(failures, "Plume edifice height matches unified 0.15 extrusive partition",
                          stateSingle.maficVolcanicEdificeThicknessMeters[1U], expectedEdificeMeters,
                          expectedEdificeMeters * 1.0e-12, "m");
    requireSimulationCondition(failures, massDrift < 1.0e-13 && energyDrift < 1.0e-13,
                               "Decompression melting conserves mass and energy to < 1e-13");
    const bool parityMatches =
        std::memcmp(stateSingle.basaltMassKilograms.data(), stateParallel.basaltMassKilograms.data(),
                    stateSingle.basaltMassKilograms.size() * sizeof(double)) == 0 &&
        std::memcmp(stateSingle.maficVolcanicEdificeThicknessMeters.data(),
                    stateParallel.maficVolcanicEdificeThicknessMeters.data(),
                    stateSingle.maficVolcanicEdificeThicknessMeters.size() * sizeof(double)) == 0 &&
        std::memcmp(stateSingle.mantleInternalEnergyJoules.data(), stateParallel.mantleInternalEnergyJoules.data(),
                    stateSingle.mantleInternalEnergyJoules.size() * sizeof(double)) == 0;
    requireSimulationCondition(failures, parityMatches,
                               "Decompression differentiation preserves exact 1T == 4T bitwise parity");
}

void checkArcheanPlumeKeelPreservationVersusMagmaOceanReset(int& failures) {
    constexpr double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto solidPlumeUpdate = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        130'000.0, 90'000.0, 35'000.0, 2020.0, 0.0, 0.62, oneMillionYearsSeconds);
    requireSimulationNear(failures, "Hot solid-state Archean plume (phi_m = 0.62) preserves 100% of cratonic keel",
                          solidPlumeUpdate.cratonicKeelThicknessMeters, 90'000.0, 1.0e-9, "m");
    requireSimulationCondition(failures, solidPlumeUpdate.lithosphereThicknessMeters >= 125'000.0,
                               "Hot solid-state Archean plume keeps proto-craton lithosphere intact");

    const auto magmaOceanUpdate = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        130'000.0, 90'000.0, 35'000.0, 2300.0, 1.0, 1.0, oneMillionYearsSeconds);
    requireSimulationCondition(failures,
                               magmaOceanUpdate.cratonicKeelThicknessMeters < 1'000.0 &&
                                   magmaOceanUpdate.lithosphereThicknessMeters < 5'000.0,
                               "Genuine liquid magma ocean (phi_m = 1.0) still destroys zombie cratonic keels");
}

void checkThinHotLidBrittleDamageAnnealingVersusMaturePlateRetention(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L2 brittle-damage annealing fixture initializes");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    for (std::uint32_t cellIndex = 0U; cellIndex < state.columnCount(); ++cellIndex) {
        configureSolidTestColumn(state, cellIndex, 285.0, 1950.0, 50'000.0, 7'000.0, 0.0, 0.0);
        state.brittleDamage[cellIndex] = 0.35;
    }
    // Cell 0: thin hot Archean lid (25 km); Cells 1-2: mature 50/80 km plates; Cell 3: cold cratonic suture.
    configureSolidTestColumn(state, 0U, 285.0, 1950.0, 25'000.0, 24'000.0, 0.0, 0.0);
    state.brittleDamage[0U] = 0.35;
    configureSolidTestColumn(state, 1U, 285.0, 1950.0, 50'000.0, 7'000.0, 0.0, 0.0);
    state.brittleDamage[1U] = 0.35;
    configureSolidTestColumn(state, 2U, 285.0, 1950.0, 80'000.0, 7'000.0, 0.0, 0.0);
    state.brittleDamage[2U] = 0.35;
    configureSolidTestColumn(state, 3U, 270.0, 1550.0, 130'000.0, 7'000.0, 35'000.0, 80'000.0);
    state.brittleDamage[3U] = 0.80;

    std::vector<double> zeroStrainRate(state.edgeCount(), 0.0);
    columnTectonics::updateAdvectedPlateDamage(state, zeroStrainRate, 20.0e6 * chronology::secondsPerJulianYear,
                                               &workQueue);

    if (currentTest.verbose) {
        std::printf("  [shearHealing 20Myr] thin25km=%.4f mature50km=%.4f mature80km=%.4f cratonSuture=%.4f\n",
                    state.brittleDamage[0U], state.brittleDamage[1U], state.brittleDamage[2U], state.brittleDamage[3U]);
    }
    requireSimulationCondition(
        failures, state.brittleDamage[0U] < 0.08 && state.brittleDamage[0U] < 0.30 * state.brittleDamage[1U],
        "Thin hot 25 km Archean oceanic lid anneals diffuse intraplate damage >3x faster");
    requireSimulationCondition(failures, state.brittleDamage[1U] > 0.25 && state.brittleDamage[3U] > 0.65,
                               "Mature >= 42 km oceanic plate and cold cratonic suture retain boundary inheritance");
    requireSimulationNear(failures, "Mature 50 km and 80 km plates share identical baseline annealing above 42 km",
                          state.brittleDamage[1U], state.brittleDamage[2U], 1.0e-12, "dimensionless");
}

void checkSubnormalStratigraphyAdvectionHorizonRemainsFinite(int& failures) {
    columnStratigraphy::detail::WorkingHorizonAccumulator accumulator{};
    const double subnormalMass = 2.0 * std::numeric_limits<double>::denorm_min();
    accumulator.felsicSilicateMassPerArea = subnormalMass;
    accumulator.solidMassSum = subnormalMass;
    const auto finalized = accumulator.finalizeUnit();
    requireSimulationCondition(failures,
                               std::isfinite(finalized.cementationFraction) &&
                                   std::isfinite(finalized.brittleDamageFraction) &&
                                   std::isfinite(finalized.fabricCoherenceFraction) &&
                                   std::isfinite(finalized.depositionLocalizationFraction) &&
                                   std::isfinite(finalized.depositionTimeGigayears) &&
                                   finalized.cementationFraction >= 0.0F && finalized.cementationFraction <= 1.0F,
                               "Subnormal trace horizon mass finalizes without 0 * +inf NaN corruption");
}

} // namespace

int runDecompressionLidCutoffAndShearHealingCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkThickLidDecompressionCutoffAndPostClinopyroxeneMelting(failures, workQueue);
    checkArcheanPlumeKeelPreservationVersusMagmaOceanReset(failures);
    checkThinHotLidBrittleDamageAnnealingVersusMaturePlateRetention(failures, workQueue);
    checkSubnormalStratigraphyAdvectionHorizonRemainsFinite(failures);
    return failures;
}

} // namespace derivean::simulation::test
