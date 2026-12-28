// Cohesive #578 geodynamics calibration unit test suite (305 lines): verifies primordial post-quench equilibrium,
// smooth Moho eclogitization/recycling, total-crust ceilings, hydrostatic continental support, water retention,
// stratigraphy scalar-vs-tiled bitwise parity, and convergent mantle advection headroom conservation.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"
#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkPrimordialEquilibriumAndCoreSuperheat(int& failures) {
    planetColumns::PlanetParameters hotParameters{};
    hotParameters.seed = 42U;
    hotParameters.subdivisionLevel = 2U;
    auto hotPlanet = planetEvolution::initializePlanetColumns(hotParameters);
    requireSimulationCondition(failures, hotPlanet.has_value(), "Hot Hadean planet initializes");
    if (!hotPlanet) {
        return;
    }
    const double mantleDepth =
        std::max(hotPlanet->parameters.referenceRadiusMeters - hotPlanet->core.radiusMeters, 0.0);
    const double lockupTemperature = planetColumns::computePostMagmaOceanMantleLockupTemperatureKelvin();
    const double expectedAdiabat =
        lockupTemperature +
        planetColumns::computeMantleAdiabaticTemperatureRiseKelvin(
            lockupTemperature, hotPlanet->parameters.surfaceGravityMetersPerSecondSquared, mantleDepth);
    requireSimulationCondition(
        failures, hotPlanet->basaltThicknessMeters[0U] >= 24'000.0 && hotPlanet->basaltThicknessMeters[0U] <= 25'500.0,
        "Hot Hadean initialization seeds ~25 km decompression-equilibrium primordial basalt");
    requireSimulationNear(failures, "Post-quench core-mantle boundary superheat matches physical 480 K anchor",
                          hotPlanet->core.temperatureKelvin - expectedAdiabat,
                          planetColumns::initialCoreSuperheatAboveLowerMantleKelvin, 25.0, "K");

    planetColumns::PlanetParameters coolParameters = hotParameters;
    coolParameters.initialPotentialTemperatureKelvin = 1550.0;
    auto coolPlanet = planetEvolution::initializePlanetColumns(coolParameters);
    requireSimulationCondition(failures, coolPlanet.has_value(), "Cool modern planet initializes");
    if (coolPlanet) {
        requireSimulationNear(failures, "Cool 1550 K planet preserves 7 km primordial oceanic basalt",
                              coolPlanet->basaltThicknessMeters[0U],
                              planetColumns::initialPrimordialBasaltThicknessMeters, 150.0, "m");
    }
}

void checkSmoothMohoEclogitizationAndRecycling(int& failures) {
    constexpr double gravity = 9.81;
    const double thinBelowSeven =
        columnTectonics::computeMaficEclogitizationFraction(6'990.0, 0.0, 6'990.0, 60'000.0, gravity);
    const double thinAboveSeven =
        columnTectonics::computeMaficEclogitizationFraction(7'010.0, 0.0, 7'010.0, 60'000.0, gravity);
    requireSimulationNear(failures, "Eclogitization fraction has zero 7 km discontinuity cliff", thinAboveSeven,
                          thinBelowSeven, 0.01, "");
    const double shallowPlateau =
        columnTectonics::computeMaficEclogitizationFraction(25'000.0, 0.0, 25'000.0, 25'000.0, gravity);
    const double deepPlateau =
        columnTectonics::computeMaficEclogitizationFraction(52'000.0, 0.0, 52'000.0, 52'000.0, gravity);
    const double ultraDeepPlateau =
        columnTectonics::computeMaficEclogitizationFraction(70'000.0, 0.0, 70'000.0, 70'000.0, gravity);
    requireSimulationCondition(failures,
                               shallowPlateau == 0.0 && deepPlateau > 0.01 && ultraDeepPlateau > 0.15 &&
                                   ultraDeepPlateau > deepPlateau,
                               "In-situ Moho eclogitization activates smoothly across 1.30-1.85 GPa without 7 km cap");

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Recycling test planet initializes");
    if (!planet) {
        return;
    }
    const double area = planet->grid->cellAreasSquareMeters[0U];
    planet->basaltThicknessMeters[0U] = 35'000.0;
    planet->basaltMassKilograms[0U] = 35'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
    planet->felsicThicknessMeters[0U] = 0.0;
    planet->felsicMassKilograms[0U] = 0.0;
    planet->lithosphereThicknessMeters[0U] = 85'000.0;
    planet->mantleTemperatureKelvin[0U] = 1880.0;
    planet->surfaceTemperatureKelvin[0U] = 288.0;
    planet->brittleDamage[0U] = 0.85;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*planet, 0U);

    columnTectonics::CrustalDifferentiationParameters differentiationParameters{};
    differentiationParameters.meanMantleTemperatureKelvin = 1880.0;
    differentiationParameters.ambientReferenceMantleTemperatureKelvin = 1880.0;
    differentiationParameters.ridgeRateFactor = 0.5;
    differentiationParameters.decompressionMeltRateFactor = 0.5;
    differentiationParameters.subductionRateFactor = 0.5;
    differentiationParameters.surfaceGravityMetersPerSecondSquared =
        planet->parameters.surfaceGravityMetersPerSecondSquared;
    columnTectonics::CrustalDifferentiationWorkspace workspace{};
    workspace.resize(planet->columnCount(), 1U);

    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 0.0;
    columnTectonics::CellDifferentiationDelta deltaAtZero{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaAtZero);
    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 100.0;
    columnTectonics::CellDifferentiationDelta deltaAtTiny{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaAtTiny);
    requireSimulationNear(failures, "Recycling threshold has zero step cliff at slabPullLoad = 0+",
                          deltaAtTiny.effectiveRecyclingThresholdMeters, deltaAtZero.effectiveRecyclingThresholdMeters,
                          10.0, "m");
}

void checkTotalCrustCeilingAndHydrostaticSupport(int& failures) {
    requireSimulationNear(failures, "Unconfined total-crust magmatic ceiling matches 25.5 km",
                          columnTectonics::computeConfinedMagmaticTotalCrustCeilingMeters(0.0),
                          columnTectonics::unconfinedMagmaticTotalCrustCeilingMeters, 1.0, "m");
    requireSimulationNear(failures, "Continent-backed total-crust magmatic ceiling matches 33.5 km",
                          columnTectonics::computeConfinedMagmaticTotalCrustCeilingMeters(35'000.0),
                          columnTectonics::confinedMagmaticTotalCrustCeilingMeters, 1.0, "m");

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Continental support test planet initializes");
    if (!planet) {
        return;
    }
    const double area = planet->grid->cellAreasSquareMeters[0U];
    planet->basaltThicknessMeters[0U] = 8'000.0;
    planet->basaltMassKilograms[0U] = 8'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
    planet->felsicThicknessMeters[0U] = 28'000.0;
    planet->felsicMassKilograms[0U] = 28'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
    planet->lithosphereThicknessMeters[0U] = 110'000.0;
    planet->cratonicKeelThicknessMeters[0U] = 0.0;
    planet->surfaceTemperatureKelvin[0U] = 288.0;
    planet->mantleTemperatureKelvin[0U] = 1650.0;
    planet->atmosphere.surfacePressurePascals = 101'325.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*planet, 0U);

    const double elapsedSeconds = 4.5e9 * chronology::secondsPerJulianYear;
    const auto wetNonCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 1.0);
    const auto vacuumNonCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 0.0);
    const double wetTotalSupport =
        planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*planet, 0U, elapsedSeconds, 1.0);
    planet->cratonicKeelThicknessMeters[0U] = 80'000.0;
    const auto dryCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 1.0);
    const double dryCratonTotalSupport =
        planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*planet, 0U, elapsedSeconds, 1.0);
    requireSimulationCondition(
        failures,
        wetNonCraton.integratedSupportForceNewtonsPerMeter < vacuumNonCraton.integratedSupportForceNewtonsPerMeter &&
            wetNonCraton.integratedSupportForceNewtonsPerMeter < dryCraton.integratedSupportForceNewtonsPerMeter &&
            wetNonCraton.brittleCrustThicknessMeters < vacuumNonCraton.brittleCrustThicknessMeters &&
            wetTotalSupport < dryCratonTotalSupport,
        "Hydrostatic pore fluid and wet quartz/olivine BDT weaken non-cratonic margins relative to dry cratons "
        "and vacuum planets");
}

void checkMantleHeadroomWaterRetentionAndStratigraphyParity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Parity and retention test planet initializes");
    if (!planet) {
        return;
    }

    auto singleCopy = *planet;
    auto rangeCopy = *planet;
    const std::size_t columnCount = planet->columnCount();
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(singleCopy, columnIndex);
    }
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(rangeCopy, nullptr);
    const bool bitwiseMatch =
        std::memcmp(singleCopy.crustalAiryElevationMeters.data(), rangeCopy.crustalAiryElevationMeters.data(),
                    columnCount * sizeof(double)) == 0 &&
        std::memcmp(singleCopy.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
                    rangeCopy.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
                    columnCount * sizeof(double)) == 0 &&
        std::memcmp(singleCopy.crustalHydrostaticMomentKilogramsPerMeter.data(),
                    rangeCopy.crustalHydrostaticMomentKilogramsPerMeter.data(), columnCount * sizeof(double)) == 0;
    requireSimulationCondition(failures, bitwiseMatch,
                               "Scalar single-column stratigraphy refresh matches tiled range evaluation bitwise");

    planet->atmosphere.minimumObservedMagmaOceanFraction = 0.0;
    const double totalWaterBefore = planet->atmosphere.mantleWaterMassKilograms +
                                    planet->atmosphere.atmosphericWaterVaporMassKilograms +
                                    planet->atmosphere.condensedSurfaceWaterMassKilograms;
    double totalMantleMass = 0.0;
    for (const double mass : planet->mantleMassKilograms) {
        totalMantleMass += mass;
    }
    columnAtmosphere::VolcanicAtmosphereForcing forcing{};
    forcing.ridgeBasaltEmplacedKilograms = 0.25 * totalMantleMass;
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    auto outgassingResult = columnAtmosphere::evolveColumnAtmosphere(*planet, interval, forcing, {}, nullptr, false);
    requireSimulationCondition(failures, outgassingResult.has_value(), "Intense volcanic outgassing step succeeds");
    if (outgassingResult) {
        double spatialWaterAfter = 0.0;
        for (const double water : planet->waterMassKilograms) {
            spatialWaterAfter += water;
        }
        const double totalWaterAfter = planet->atmosphere.mantleWaterMassKilograms +
                                       planet->atmosphere.atmosphericWaterVaporMassKilograms +
                                       planet->atmosphere.condensedSurfaceWaterMassKilograms + spatialWaterAfter;
        requireSimulationCondition(failures, planet->atmosphere.mantleWaterMassKilograms >= 0.199 * totalWaterBefore,
                                   "Secular volcanic outgassing preserves the 20% lower-mantle water retention floor");
        requireSimulationNear(failures, "Volcanic water outgassing conserves total water mass", totalWaterAfter,
                              totalWaterBefore, 1.0e-12 * totalWaterBefore, "kg");
    }

    auto serialMantle = *planet;
    auto parallelMantle = *planet;
    const auto& grid = *serialMantle.grid;
    for (std::uint32_t cellIndex = 0U; cellIndex < serialMantle.columnCount(); ++cellIndex) {
        const double temperature = (cellIndex == 0U) ? 1450.0 : 1850.0;
        serialMantle.mantleTemperatureKelvin[cellIndex] = temperature;
        serialMantle.mantleInternalEnergyJoules[cellIndex] =
            serialMantle.mantleMassKilograms[cellIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(temperature);
    }
    parallelMantle.mantleTemperatureKelvin = serialMantle.mantleTemperatureKelvin;
    parallelMantle.mantleInternalEnergyJoules = serialMantle.mantleInternalEnergyJoules;
    std::vector<core::Vector3Double> convergentVelocity(serialMantle.columnCount(), core::Vector3Double{});
    const core::Vector3Double targetDirection = grid.cellDirections[0U];
    for (std::uint32_t cellIndex = 1U; cellIndex < serialMantle.columnCount(); ++cellIndex) {
        const core::Vector3Double originDirection = grid.cellDirections[cellIndex];
        const double projection = targetDirection.coordinateX * originDirection.coordinateX +
                                  targetDirection.coordinateY * originDirection.coordinateY +
                                  targetDirection.coordinateZ * originDirection.coordinateZ;
        const core::Vector3Double tangent{targetDirection.coordinateX - projection * originDirection.coordinateX,
                                          targetDirection.coordinateY - projection * originDirection.coordinateY,
                                          targetDirection.coordinateZ - projection * originDirection.coordinateZ};
        const double length =
            std::sqrt(tangent.coordinateX * tangent.coordinateX + tangent.coordinateY * tangent.coordinateY +
                      tangent.coordinateZ * tangent.coordinateZ);
        if (length > 1.0e-12) {
            const double scale = 3.0e-9 / length;
            convergentVelocity[cellIndex] = {scale * tangent.coordinateX, scale * tangent.coordinateY,
                                             scale * tangent.coordinateZ};
        }
    }
    const auto runAdvection = [&](planetColumns::PlanetColumns& target, core::WorkQueue* workQueue) {
        columnMantle::MantleAdvectionContext context{};
        columnMantle::MantleTransportWorkspace workspace{};
        columnMantle::detail::computeMantleAdvectionAndOverturningMassFluxes(
            target, convergentVelocity, 5.0e6 * chronology::secondsPerJulianYear, context, workspace, workQueue);
        columnMantle::detail::applyMantleAdvectionAndOverturningSubstep(target, context, workspace, workQueue);
    };
    const auto sumMantleEnergy = [](const planetColumns::PlanetColumns& target) {
        double total = 0.0;
        for (const double energy : target.mantleInternalEnergyJoules) {
            total += energy;
        }
        return total;
    };
    const double mantleEnergyBefore = sumMantleEnergy(serialMantle);
    core::WorkQueue workQueue(4U);
    runAdvection(serialMantle, nullptr);
    runAdvection(parallelMantle, &workQueue);
    const double mantleEnergyAfter = sumMantleEnergy(serialMantle);
    requireSimulationNear(failures, "Convergent mantle advection conserves mantle energy", mantleEnergyAfter,
                          mantleEnergyBefore, 1.0e-14 * mantleEnergyBefore, "J");
    requireSimulationCondition(failures,
                               serialMantle.mantleTemperatureKelvin[0U] >= 1400.0 &&
                                   std::memcmp(serialMantle.mantleInternalEnergyJoules.data(),
                                               parallelMantle.mantleInternalEnergyJoules.data(),
                                               serialMantle.columnCount() * sizeof(double)) == 0,
                               "Mantle convergence headroom limiter prevents undercooling spikes with 1T == 4T parity");
}

} // namespace

int runColumnGeodynamicsCalibrationCoreTests() {
    int failures = 0;
    checkPrimordialEquilibriumAndCoreSuperheat(failures);
    checkSmoothMohoEclogitizationAndRecycling(failures);
    checkTotalCrustCeilingAndHydrostaticSupport(failures);
    checkMantleHeadroomWaterRetentionAndStratigraphyParity(failures);
    return failures;
}

} // namespace derivean::simulation::test
