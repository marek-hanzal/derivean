#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SegregateImpactMetallicCore.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-tectonics/fn/EvaluateMetallicDiapirSegregation.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void configureSolidTestPlanet(planetColumns::PlanetColumns& columns, double basaltThicknessMeters,
                              double felsicThicknessMeters, double surfaceTemperatureKelvin,
                              double lithosphereThicknessMeters, double mantleTemperatureKelvin) {
    const auto& grid = *columns.grid;
    const std::uint32_t columnCount = columns.columnCount();
    const double mantleSpecificEnthalpy =
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double area = grid.cellAreasSquareMeters[columnIndex];
        const double basaltMass =
            basaltThicknessMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        const double felsicMass =
            felsicThicknessMeters * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        const double totalCrustMass = basaltMass + felsicMass;
        const double felsicFraction = totalCrustMass > 0.0 ? (felsicMass / totalCrustMass) : 0.0;
        const double crustTemperatureKelvin = surfaceTemperatureKelvin + 250.0;
        columns.basaltMassKilograms[columnIndex] = basaltMass;
        columns.felsicMassKilograms[columnIndex] = felsicMass;
        columns.surfaceIronMassKilograms[columnIndex] = 0.0;
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, columnIndex);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = totalCrustMass / area;
        columns.crustTemperatureKelvin[columnIndex] = crustTemperatureKelvin;
        columns.crustInternalEnergyJoules[columnIndex] =
            totalCrustMass *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(crustTemperatureKelvin, felsicFraction);
        columns.surfaceTemperatureKelvin[columnIndex] = surfaceTemperatureKelvin;
        columns.surfaceLiquidFraction[columnIndex] = 0.0;
        columns.lithosphereThicknessMeters[columnIndex] = lithosphereThicknessMeters;
        columns.mantleTemperatureKelvin[columnIndex] = mantleTemperatureKelvin;
        columns.mantleInternalEnergyJoules[columnIndex] =
            columns.mantleMassKilograms[columnIndex] * mantleSpecificEnthalpy;
        columns.brittleDamage[columnIndex] = 0.0;
    }
    columnImpacts::initializeColumnImpactCatalog(columns);
    planetColumns::computeColumnIsostasy(columns);
}

void checkPromptSolidImpactMetallicCoreSegregation(int& failures) {
    // 1. Pure analytical bounds, smooth ramp, airburst/braked zero, and molten-limit continuity.
    crustalImpacts::BolideImpactSurfaceResponse response{};
    response.hitSolidCrust = true;
    response.solidCrustCompetenceFactor = 1.0;
    response.finalRimDiameterMeters = 150'000.0;
    const double testIronMass = 1.0e16;
    const double testIronVolume = testIronMass / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    response.impactMeltVolumeCubicMeters = 20.0 * testIronVolume;
    response.lithosphericPenetrationRatio = 0.40;
    requireSimulationNear(failures, "Sub-half-lithosphere cavity keeps zero prompt core segregation",
                          columnImpacts::computePromptSolidImpactIronCoreSegregationFraction(response, testIronMass),
                          0.0, 1.0e-12, "");
    response.lithosphericPenetrationRatio = 0.75;
    const double midFraction =
        columnImpacts::computePromptSolidImpactIronCoreSegregationFraction(response, testIronMass);
    response.lithosphericPenetrationRatio = 1.25;
    const double fullSolidFraction =
        columnImpacts::computePromptSolidImpactIronCoreSegregationFraction(response, testIronMass);
    response.solidCrustCompetenceFactor = 0.0;
    const double moltenLimitFraction =
        columnImpacts::computePromptSolidImpactIronCoreSegregationFraction(response, testIronMass);
    requireSimulationCondition(failures,
                               midFraction > 0.30 && midFraction < fullSolidFraction &&
                                   std::abs(fullSolidFraction - 0.95) < 1.0e-12 &&
                                   std::abs(moltenLimitFraction - 1.0) < 1.0e-12,
                               "Prompt impact segregation ramps monotonically to 0.95 on solid breach and 1.0 at melt");
    response.airburstOccurred = true;
    requireSimulationNear(failures, "Airburst produces zero prompt impact core segregation",
                          columnImpacts::computePromptSolidImpactIronCoreSegregationFraction(response, testIronMass),
                          0.0, 1.0e-12, "");

    // 2. End-to-end giant iron bolide hitting thin 25 km solidified Hadean lithosphere closes conservation.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    parameters.uniformInsolationControl = true;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L3 solid planet initializes for prompt impact check");
    if (!state) {
        return;
    }
    configureSolidTestPlanet(*state, 18'000.0, 0.0, 350.0, 25'000.0, 1850.0);
    const auto before = *state;
    const double coreMassBefore = before.core.massKilograms;
    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    constexpr double diameterMeters = 26'000.0;
    const double projectileMass =
        species.metallicIronDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * std::pow(diameterMeters, 3);
    const crustalImpacts::PhysicalBolideImpactEvent giantIronBolide{
        .impactTimeSeconds = 1.0e14,
        .impactDirectionUnit = state->grid->cellDirections[0U],
        .projectileMassKilograms = projectileMass,
        .projectileDensityKilogramsPerCubicMeter = species.metallicIronDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.metallicIronSpeciesKey,
        .impactSpeedMetersPerSecond = 20'000.0,
        .impactAngleRadians = 0.35 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * projectileMass * 20'000.0 * 20'000.0,
    };
    const std::array<crustalImpacts::PhysicalBolideImpactEvent, 1U> events{giantIronBolide};
    auto summary = columnImpacts::applyBolideImpactEventsToCandidate(*state, events);
    requireSimulationCondition(failures, summary.has_value(), "Giant solid-crust iron impact applies cleanly");
    if (!summary) {
        return;
    }
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(*state);
    requireSimulationCondition(
        failures,
        summary->solidCrustImpactCount == 1U &&
            summary->accretedCoreMassKilograms > 0.90 * summary->accretedIronMassKilograms &&
            balanceAfter.surfaceIronMassKilograms > 0.0 &&
            balanceAfter.surfaceIronMassKilograms < 0.10 * summary->accretedIronMassKilograms &&
            std::abs((state->core.massKilograms - coreMassBefore) - summary->accretedCoreMassKilograms) <=
                1.0e-12 * std::max(coreMassBefore, 1.0),
        "Lithosphere-breaching solid-crust iron bolide segregates ~95% to core and retains thin surface ejecta");
    requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(before, *state).has_value(),
                               "Prompt solid-impact metallic core segregation satisfies exact 8-constituent & energy");
}

void checkSecularRayleighTaylorDiapirismAndStratigraphySync(int& failures) {
    // 1. Gravity, damage, and melt scaling of critical rock-supported metallic iron thickness.
    const double intactEarthCriticalMeters =
        columnTectonics::computeCriticalSupportedSurfaceIronThicknessMeters(9.81, 0.0, 0.0);
    const double damagedEarthCriticalMeters =
        columnTectonics::computeCriticalSupportedSurfaceIronThicknessMeters(9.81, 0.0, 0.85);
    const double intactMarsCriticalMeters =
        columnTectonics::computeCriticalSupportedSurfaceIronThicknessMeters(3.71, 0.0, 0.0);
    const double moltenCriticalMeters =
        columnTectonics::computeCriticalSupportedSurfaceIronThicknessMeters(9.81, 1.0, 0.0);
    requireSimulationCondition(failures,
                               intactEarthCriticalMeters > 30.0 && intactEarthCriticalMeters < 60.0 &&
                                   damagedEarthCriticalMeters < 0.35 * intactEarthCriticalMeters &&
                                   intactMarsCriticalMeters > 2.5 * intactEarthCriticalMeters &&
                                   moltenCriticalMeters == 0.0,
                               "Critical supported surface iron scales with rock cohesion, 1/g, damage, and melt");

    // 2. Exact semigroup invariance (1 x 10 Myr == 10 x 1 Myr) and zero sinking below h_crit.
    const double tenMillionYearsSeconds = 10.0e6 * chronology::secondsPerJulianYear;
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    requireSimulationNear(failures, "Thin 20 m meteoritic iron stays stably supported below h_crit",
                          columnTectonics::computeColumnMetallicDiapirSegregationThicknessMeters(
                              20.0, 9.81, 1850.0, 0.0, 0.0, tenMillionYearsSeconds),
                          0.0, 1.0e-12, "m");
    const double singleStepSunk = columnTectonics::computeColumnMetallicDiapirSegregationThicknessMeters(
        13'000.0, 9.81, 1850.0, 0.0, 0.5, tenMillionYearsSeconds);
    double steppedThickness = 13'000.0;
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        steppedThickness -= columnTectonics::computeColumnMetallicDiapirSegregationThicknessMeters(
            steppedThickness, 9.81, 1850.0, 0.0, 0.5, oneMillionYearsSeconds);
    }
    requireSimulationNear(failures, "Rayleigh-Taylor metallic diapir law is exact semigroup invariant across substeps",
                          13'000.0 - steppedThickness, singleStepSunk, 1.0e-9, "m");
    requireSimulationCondition(failures, (13'000.0 - singleStepSunk) < 200.0,
                               "13 km dense iron slab founders rapidly below 200 m within 10 Myr on damaged crust");
    // 3. Full column execution: bottom-up stratigraphy removal, 1T == 4T parity, exact conservation, tamper rejection.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 7U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    parameters.uniformInsolationControl = true;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(), "L3 initializes for Rayleigh-Taylor diapirism check");
    if (!baseState) {
        return;
    }
    configureSolidTestPlanet(*baseState, 12'000.0, 5'000.0, 320.0, 45'000.0, 1850.0);
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    for (const std::uint32_t cellIndex : {0U, 5U, 17U}) {
        const double area = baseState->grid->cellAreasSquareMeters[cellIndex];
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.surfaceIronMassPerAreaKilogramsPerSquareMeter = 13'000.0 * ironDensity;
        request.initialPorosityFraction = 0.0F;
        request.initialCementationFraction = 1.0F;
        request.forceUnconformityBoundary = true;
        columnStratigraphy::depositOntoColumnStratigraphy(baseState->stratigraphy, cellIndex, request);
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(*baseState, cellIndex);
        const double totalMass = baseState->basaltMassKilograms[cellIndex] + baseState->felsicMassKilograms[cellIndex] +
                                 baseState->surfaceIronMassKilograms[cellIndex];
        const double felsicFraction = baseState->felsicMassKilograms[cellIndex] / totalMass;
        const double ironFraction = baseState->surfaceIronMassKilograms[cellIndex] / totalMass;
        baseState->crustInternalEnergyJoules[cellIndex] =
            totalMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(570.0, felsicFraction, ironFraction);
        baseState->crustTemperatureKelvin[cellIndex] = 570.0;
        baseState->brittleDamage[cellIndex] = 0.5;
        baseState->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = totalMass / area;
    }
    const auto before = *baseState;
    auto serialState = before;
    auto parallelState = before;
    core::WorkQueue workQueue(4U);
    const auto serialSummary =
        columnTectonics::evolveColumnMetallicDiapirSegregation(serialState, tenMillionYearsSeconds, nullptr);
    const auto parallelSummary =
        columnTectonics::evolveColumnMetallicDiapirSegregation(parallelState, tenMillionYearsSeconds, &workQueue);

    requireSimulationCondition(
        failures,
        serialSummary.activeSegregatingColumnCount == 3U && serialSummary.segregatedCoreIronMassKilograms > 0.0 &&
            serialSummary.segregatedCoreIronMassKilograms == parallelSummary.segregatedCoreIronMassKilograms &&
            serialState.core.massKilograms == parallelState.core.massKilograms &&
            serialState.core.internalEnergyJoules == parallelState.core.internalEnergyJoules &&
            serialState.surfaceIronMassKilograms == parallelState.surfaceIronMassKilograms &&
            serialState.crustInternalEnergyJoules == parallelState.crustInternalEnergyJoules,
        "Rayleigh-Taylor diapirism executes deterministically with exact 1T == 4T parity");
    requireSimulationNear(failures, "Residual silicate crust stays isothermal after metallic iron core segregation",
                          serialState.crustTemperatureKelvin[0U], 570.0, 0.05, "K");
    requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(before, serialState).has_value(),
                               "Rayleigh-Taylor diapirism passes exact VerifyPlanetColumnStep mass & 106-bit energy");
    auto tamperedState = serialState;
    tamperedState.cumulativeSegregatedCoreIronMassKilograms += 1.0e18;
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(before, tamperedState).has_value(),
                               "VerifyPlanetColumnStep rejects tampered internal core-iron segregation ledger");
}

} // namespace

int runColumnMetallicCoreSegregationCoreTests() {
    int failures = 0;
    checkPromptSolidImpactMetallicCoreSegregation(failures);
    checkSecularRayleighTaylorDiapirismAndStratigraphySync(failures);
    return failures;
}

} // namespace derivean::simulation::test
