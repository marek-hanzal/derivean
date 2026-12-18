#include "SimulationTestSupport.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/SyncSurfaceContinentalCrust.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"
#include "thermal-evolution/fn/BuildConductanceNetwork.hpp"
#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"
#include "thermal-evolution/fn/ComputeContinentalThermalBlanketing.hpp"
#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"
#include "thermal-evolution/fn/ComputeSurfaceInsolation.hpp"
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "tidal-orbit/fn/EvaluateTidalDissipation.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <stop_token>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace thermalEvolution;
using namespace thermodynamics;

struct SyntheticTwoCellWorld {
    world::MaterialFields fields;
    std::vector<ThermodynamicState> states;
    double coreHeatCapacityJoulesPerKelvin = 0.0;
    double shellHeatCapacityJoulesPerKelvin = 0.0;
    double pairConductanceWattsPerKelvin = 0.0;
    double surfaceAreaSquareMeters = 0.0;
};

SyntheticTwoCellWorld makeTwoCellWorld(const ComponentLaw& coreLaw, const ComponentLaw& shellLaw,
                                       double coreTemperatureKelvin, double shellTemperatureKelvin) {
    constexpr double coreRadiusMeters = 1.0e4;
    constexpr double outerRadiusMeters = 2.0e4;
    constexpr double fullSphereSolidAngle = 4.0 * std::numbers::pi;

    auto grid = std::make_shared<world::voronoiSphere::VoronoiSphereGrid>();
    grid->totalCellCount = 1U;
    grid->planetRadiusMeters = outerRadiusMeters;
    grid->totalSurfaceAreaSquareMeters = fullSphereSolidAngle * outerRadiusMeters * outerRadiusMeters;
    grid->cellDirections = {{1.0, 0.0, 0.0}};
    grid->cellSolidAnglesSteradians = {fullSphereSolidAngle};
    grid->cellAreasSquareMeters = {grid->totalSurfaceAreaSquareMeters};
    grid->cellPolygonVertexCounts = {0U};

    const double coreVolume = world::centralCoreVolumeCubicMeters(coreRadiusMeters);
    const double shellVolume =
        world::columnCellVolumeCubicMeters(fullSphereSolidAngle, coreRadiusMeters, outerRadiusMeters);
    const double coreMass = coreVolume * coreLaw.equationOfState.referenceDensityKilogramsPerCubicMeter;
    const double shellMass = shellVolume * shellLaw.equationOfState.referenceDensityKilogramsPerCubicMeter;

    const std::array coreMixture{world::ComponentMass{coreLaw.component, coreMass}};
    const std::array shellMixture{world::ComponentMass{shellLaw.component, shellMass}};
    const std::array laws{coreLaw, shellLaw};

    auto coreState = evaluateAtPressureAndTemperature(coreMixture, laws, 0.0, coreTemperatureKelvin).value();
    auto shellState = evaluateAtPressureAndTemperature(shellMixture, laws, 0.0, shellTemperatureKelvin).value();
    const double coreVolumeExact = coreState.volumeCubicMeters;
    const double shellVolumeExact = shellState.volumeCubicMeters;
    const double adjustedCoreRadius = std::cbrt((3.0 * coreVolumeExact) / fullSphereSolidAngle);
    const double adjustedOuterRadius = std::cbrt(adjustedCoreRadius * adjustedCoreRadius * adjustedCoreRadius +
                                                 (3.0 * shellVolumeExact) / fullSphereSolidAngle);

    world::MaterialFields fields{};
    fields.revision = 1U;
    fields.grid = grid;
    fields.radialLayerCount = 1U;
    fields.coreInnerRadiusMeters = adjustedCoreRadius;
    fields.surfaceRadiusMeters = {adjustedOuterRadius};
    fields.columnIndexByCell = {world::centralCoreColumnSentinel, 0U};
    fields.layerIndexByCell = {0U, 0U};
    fields.innerRadiusMeters = {0.0, adjustedCoreRadius};
    fields.outerRadiusMeters = {adjustedCoreRadius, adjustedOuterRadius};
    fields.volumeCubicMeters = {coreVolumeExact, shellVolumeExact};
    const double shellCentroidRadius = world::columnCellCentroidRadiusMeters(adjustedCoreRadius, adjustedOuterRadius);
    fields.centroidMeters = {{0.0, 0.0, 0.0}, {shellCentroidRadius, 0.0, 0.0}};
    fields.componentOffsets = {0U, 1U, 2U};
    fields.components = {coreMixture[0], shellMixture[0]};
    fields.internalEnergyJoules = {coreState.internalEnergyJoules, shellState.internalEnergyJoules};
    fields.momentumKilogramMetersPerSecond = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    auto recoveredStates = recoverMaterialStates(fields, laws).value();
    const double coreFaceArea = world::radialFaceAreaSquareMeters(fullSphereSolidAngle, adjustedCoreRadius);
    const double coreConductionDistance =
        adjustedCoreRadius - world::columnCellCentroidRadiusMeters(0.0, adjustedCoreRadius);
    const double conductance = computePairConductanceWattsPerKelvin(
        coreFaceArea, coreConductionDistance, coreLaw.equationOfState.thermalConductivityWattsPerMeterKelvin,
        shellCentroidRadius - adjustedCoreRadius, shellLaw.equationOfState.thermalConductivityWattsPerMeterKelvin);

    return SyntheticTwoCellWorld{
        .fields = std::move(fields),
        .states = std::move(recoveredStates),
        .coreHeatCapacityJoulesPerKelvin =
            coreMass * coreLaw.equationOfState.specificHeatCapacityJoulesPerKilogramKelvin,
        .shellHeatCapacityJoulesPerKelvin =
            shellMass * shellLaw.equationOfState.specificHeatCapacityJoulesPerKilogramKelvin,
        .pairConductanceWattsPerKelvin = conductance,
        .surfaceAreaSquareMeters = world::radialFaceAreaSquareMeters(fullSphereSolidAngle, adjustedOuterRadius),
    };
}

void checkAnalyticRadiogenicHeating(int& failures) {
    const double presentAgeSeconds = chronology::planetGenerationEnd.epochSeconds;
    const double presentForsteritePower =
        computeComponentRadiogenicPowerWattsPerKilogram(forsteriteEquationOfState, presentAgeSeconds);
    const double presentIronPower =
        computeComponentRadiogenicPowerWattsPerKilogram(ironEquationOfState, presentAgeSeconds);
    requireSimulationNear(failures, "Present BSE forsterite radiogenic power", presentForsteritePower, 7.38994e-12,
                          1.0e-15, "W/kg");
    requireSimulationCondition(failures, presentIronPower == 0.0, "Iron component has zero radiogenic heat production");

    const double primordialForsteritePower =
        computeComponentRadiogenicPowerWattsPerKilogram(forsteriteEquationOfState, 0.0);
    requireSimulationCondition(failures,
                               primordialForsteritePower > 4.0 * presentForsteritePower &&
                                   primordialForsteritePower < 5.5 * presentForsteritePower,
                               "Hadean radiogenic power is ~4.7x present BSE rate");

    // Single half-life halving check.
    constexpr RadiogenicIsotope syntheticIsotope{1.0e-10, 1.0e15};
    const double powerAtRef = computeIsotopeSpecificEnergyJoulesPerKilogram(syntheticIsotope, 2.0e15, 2.0e15, 1.0);
    requireSimulationNear(failures, "Short-interval non-cancellation radiogenic integral", powerAtRef, 1.0e-10, 1.0e-22,
                          "J/kg");

    // Exact interval additivity across both 1 s and Gyr intervals.
    const double firstHalf = computeComponentRadiogenicEnergyJoulesPerKilogram(
        forsteriteEquationOfState, 0.0, 1.2e9 * chronology::secondsPerJulianYear);
    const double secondHalf = computeComponentRadiogenicEnergyJoulesPerKilogram(
        forsteriteEquationOfState, 1.2e9 * chronology::secondsPerJulianYear,
        (4.568e9 - 1.2e9) * chronology::secondsPerJulianYear);
    const double fullSpan =
        computeComponentRadiogenicEnergyJoulesPerKilogram(forsteriteEquationOfState, 0.0, presentAgeSeconds);
    requireSimulationNear(failures, "Gyr radiogenic interval additivity", firstHalf + secondHalf, fullSpan,
                          1.0e-13 * fullSpan, "J/kg");

    const double oneSecondA = computeComponentRadiogenicEnergyJoulesPerKilogram(forsteriteEquationOfState, 1.0e12, 1.0);
    const double oneSecondB =
        computeComponentRadiogenicEnergyJoulesPerKilogram(forsteriteEquationOfState, 1.0e12 + 1.0, 1.0);
    const double twoSeconds = computeComponentRadiogenicEnergyJoulesPerKilogram(forsteriteEquationOfState, 1.0e12, 2.0);
    requireSimulationNear(failures, "1-second radiogenic interval additivity", oneSecondA + oneSecondB, twoSeconds,
                          1.0e-14 * twoSeconds, "J/kg");
}

void checkTwoCellAnalyticConduction(int& failures) {
    const auto laws = defaultComponentLaws();
    const auto worldModel = makeTwoCellWorld(ironLaw(), forsteriteLaw(), 900.0, 500.0);

    const double firstCapacity = worldModel.coreHeatCapacityJoulesPerKelvin;
    const double secondCapacity = worldModel.shellHeatCapacityJoulesPerKelvin;
    const double equilibriumTemperature =
        (firstCapacity * 900.0 + secondCapacity * 500.0) / (firstCapacity + secondCapacity);
    const double relaxationTauSeconds = (firstCapacity * secondCapacity) /
                                        (worldModel.pairConductanceWattsPerKelvin * (firstCapacity + secondCapacity));

    ThermalStepConfiguration configuration = makeDefaultThermalStepConfiguration();
    configuration.enableSolarInsolation = false;
    configuration.enableSurfaceRadiation = false;
    configuration.enableRadiogenicHeating = false;
    configuration.enableTidalHeating = false;
    configuration.enableThermalConduction = true;
    configuration.maximumAdaptiveSubsteps = 1U;

    // Fine 200-step integration to t = tau checks closed-form exponential decay and 1st-order convergence.
    auto runSubdivided = [&](std::uint32_t stepCount) {
        world::MaterialFields currentFields = worldModel.fields;
        std::vector<ThermodynamicState> currentStates = worldModel.states;
        const double stepDuration = relaxationTauSeconds / static_cast<double>(stepCount);
        const time::ExactSeconds exactStep(static_cast<std::int64_t>(std::llround(stepDuration)));
        for (std::uint32_t step = 0U; step < stepCount; ++step) {
            const time::PhysicalInterval interval{time::ExactSeconds{0}, exactStep};
            auto result = evolveThermalState(currentFields, currentStates, interval, laws, configuration);
            requireSimulationCondition(failures, result.has_value(), "2-cell conduction step succeeds");
            if (!result) {
                return std::pair{0.0, 0.0};
            }
            requireSimulationNear(failures, "2-cell pure conduction zero energy change",
                                  result->ledger.netInternalEnergyChangeJoules, 0.0,
                                  1.0e-12 * result->ledger.initialTotalInternalEnergyJoules, "J");
            requireSimulationNear(failures, "2-cell pure conduction zero internal residual",
                                  result->ledger.internalConductionResidualJoules, 0.0,
                                  1.0e-13 * result->ledger.initialTotalInternalEnergyJoules, "J");
            currentFields = std::move(result->fields);
            currentStates = std::move(result->states);
        }
        const double actualDuration = static_cast<double>(exactStep.wholeSeconds) * static_cast<double>(stepCount);
        const double expectedDifference = 400.0 * std::exp(-actualDuration / relaxationTauSeconds);
        const double actualDifference = currentStates[0].temperatureKelvin - currentStates[1].temperatureKelvin;
        return std::pair{std::abs(actualDifference - expectedDifference), expectedDifference};
    };

    const auto [coarseError, coarseExpected] = runSubdivided(100U);
    const auto [fineError, fineExpected] = runSubdivided(200U);
    requireSimulationCondition(failures, fineError < 3.0e-3 * fineExpected,
                               "2-cell conduction matches analytic exponential decay within 0.3%");
    requireSimulationCondition(failures, fineError < 0.6 * coarseError,
                               "Halving conduction step size halves Backward Euler truncation error");

    // Exact single-step Backward Euler amplification factor: Delta T(h) = Delta T_0 / (1 + h / tau).
    const time::ExactSeconds oneTauSeconds{static_cast<std::int64_t>(std::llround(relaxationTauSeconds))};
    auto singleTauResult = evolveThermalState(worldModel.fields, worldModel.states,
                                              {time::ExactSeconds{0}, oneTauSeconds}, laws, configuration);
    requireSimulationCondition(failures, singleTauResult.has_value(), "Single-tau Backward Euler conduction succeeds");
    if (singleTauResult) {
        const double actualTauSeconds = oneTauSeconds.toDouble();
        const double expectedStepDifference = 400.0 / (1.0 + actualTauSeconds / relaxationTauSeconds);
        const double actualStepDifference =
            singleTauResult->states[0].temperatureKelvin - singleTauResult->states[1].temperatureKelvin;
        requireSimulationNear(failures, "Single-step Backward Euler conduction factor", actualStepDifference,
                              expectedStepDifference, 1.0e-8, "K");
    }

    // Unconditional stability on giant step t = 1e5 * tau -> exact equilibrium temperature & zero energy drift.
    const time::PhysicalInterval giantInterval{time::ExactSeconds{0}, time::ExactSeconds{static_cast<std::int64_t>(
                                                                          std::llround(1.0e5 * relaxationTauSeconds))}};
    auto giantResult = evolveThermalState(worldModel.fields, worldModel.states, giantInterval, laws, configuration);
    requireSimulationCondition(failures, giantResult.has_value(), "Giant conduction step converges cleanly");
    if (giantResult) {
        requireSimulationNear(failures, "Equilibrated core temperature", giantResult->states[0].temperatureKelvin,
                              equilibriumTemperature, 0.01, "K");
        requireSimulationNear(failures, "Equilibrated shell temperature", giantResult->states[1].temperatureKelvin,
                              equilibriumTemperature, 0.01, "K");
        requireSimulationNear(failures, "Giant conduction step zero net energy drift",
                              giantResult->ledger.netInternalEnergyChangeJoules, 0.0,
                              1.0e-12 * giantResult->ledger.initialTotalInternalEnergyJoules, "J");
    }
}

void checkOneCellRadiativeCoolingAndEquilibrium(int& failures) {
    const auto laws = defaultComponentLaws();
    const auto worldModel = makeTwoCellWorld(ironLaw(), forsteriteLaw(), 900.0, 1000.0);
    const double shellCapacity = worldModel.shellHeatCapacityJoulesPerKelvin;
    const double radiationCoefficient = forsteriteEquationOfState.surfaceThermalEmissivity *
                                        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        worldModel.surfaceAreaSquareMeters;

    // 1. Pure radiative cooling against closed form T(t)^(-3) - T_0^(-3) = (3 * eps * sigma * A / C) * t.
    const double targetFinalTemperature = 600.0;
    const double exactCoolDuration = (shellCapacity / (3.0 * radiationCoefficient)) *
                                     (1.0 / (targetFinalTemperature * targetFinalTemperature * targetFinalTemperature) -
                                      1.0 / (1000.0 * 1000.0 * 1000.0));

    ThermalStepConfiguration coolingConfiguration = makeDefaultThermalStepConfiguration();
    coolingConfiguration.spaceTemperatureKelvin = 1.0e-3;
    coolingConfiguration.enableSolarInsolation = false;
    coolingConfiguration.enableSurfaceRadiation = true;
    coolingConfiguration.enableRadiogenicHeating = false;
    coolingConfiguration.enableTidalHeating = false;
    coolingConfiguration.enableThermalConduction = false;
    coolingConfiguration.maximumAdaptiveSubsteps = 1U;

    auto runCooling = [&](std::uint32_t steps) {
        world::MaterialFields currentFields = worldModel.fields;
        std::vector<ThermodynamicState> currentStates = worldModel.states;
        const double stepDuration = exactCoolDuration / static_cast<double>(steps);
        const time::ExactSeconds exactStep(static_cast<std::int64_t>(std::llround(stepDuration)));
        for (std::uint32_t step = 0U; step < steps; ++step) {
            auto result = evolveThermalState(currentFields, currentStates, {time::ExactSeconds{0}, exactStep}, laws,
                                             coolingConfiguration);
            requireSimulationCondition(failures, result.has_value(), "1-cell radiative cooling step succeeds");
            if (!result) {
                return 1.0e9;
            }
            requireSimulationNear(
                failures, "1-cell radiative step exact energy balance", result->ledger.balanceResidualJoules, 0.0,
                1.0e-11 * std::abs(result->ledger.radiatedEnergyOutputJoules) +
                    64.0 * std::numeric_limits<double>::epsilon() * result->ledger.initialTotalInternalEnergyJoules,
                "J");
            currentFields = std::move(result->fields);
            currentStates = std::move(result->states);
        }
        const double actualDuration = static_cast<double>(exactStep.wholeSeconds) * static_cast<double>(steps);
        const double exactTemperature =
            std::cbrt(1.0 / (1.0e-9 + (3.0 * radiationCoefficient / shellCapacity) * actualDuration));
        return std::abs(currentStates[1].temperatureKelvin - exactTemperature);
    };

    const double coarseCoolError = runCooling(100U);
    const double fineCoolError = runCooling(200U);
    requireSimulationCondition(failures, fineCoolError < 2.0,
                               "1-cell radiative cooling matches closed-form T^(-3) solution within 2 K");
    requireSimulationCondition(failures, fineCoolError < 0.6 * coarseCoolError,
                               "Halving radiative step size halves Backward Euler truncation error");

    // 2. Exact radiative equilibrium T_eq = (((1 - A) * F_solar) / (eps * sigma) + T_space^4)^(1/4).
    ThermalStepConfiguration equilibriumConfiguration = makeDefaultThermalStepConfiguration();
    equilibriumConfiguration.spaceTemperatureKelvin = cosmicMicrowaveBackgroundTemperatureKelvin;
    equilibriumConfiguration.orbitConfiguration.fixedSolarOrbit = astronomy::SolarOrbitElements{
        .eccentricity = 0.0,
        .axialObliquityRadians = 0.0,
        .perihelionLongitudeRadians = 0.0,
        .source = astronomy::SolarOrbitElements::Source::Prescribed,
    };
    equilibriumConfiguration.orbitConfiguration.presentSolarConstantWattsPerSquareMeter = 1361.0;
    equilibriumConfiguration.enableSolarInsolation = true;
    equilibriumConfiguration.enableSurfaceRadiation = true;
    equilibriumConfiguration.enableRadiogenicHeating = false;
    equilibriumConfiguration.enableTidalHeating = false;
    equilibriumConfiguration.enableThermalConduction = false;
    equilibriumConfiguration.maximumAdaptiveSubsteps = 1U;

    // Evaluate at present epoch t = 4.568 Gyr where Gough factor == 1.0 so S(t) == 1361 W/m^2.
    const time::ExactSeconds presentSeconds(static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds));
    const time::ExactSeconds hugeRelaxationSeconds(10'000'000'000'000'000LL);
    const time::PhysicalInterval equilibriumInterval{presentSeconds, hugeRelaxationSeconds};
    const auto midpointAstronomy = astronomy::evaluatePlanetaryAstronomy(
        equilibriumConfiguration.orbitConfiguration,
        (equilibriumInterval.beginSeconds + equilibriumInterval.durationSeconds / 2U).toSimulationClock());
    const double equatorialOrbitFlux = midpointAstronomy.referenceSolarIrradianceWattsPerSquareMeter /
                                       std::numbers::pi; // exact at phi=0, obliquity=0, e=0
    const double expectedEquilibriumTemperature =
        std::pow(((1.0 - forsteriteEquationOfState.surfaceBondAlbedo) * equatorialOrbitFlux) /
                         (forsteriteEquationOfState.surfaceThermalEmissivity *
                          material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) +
                     std::pow(equilibriumConfiguration.spaceTemperatureKelvin, 4.0),
                 0.25);

    auto hotStart =
        evolveThermalState(worldModel.fields, worldModel.states, equilibriumInterval, laws, equilibriumConfiguration);
    const auto coldModel = makeTwoCellWorld(ironLaw(), forsteriteLaw(), 900.0, 50.0);
    auto coldStart =
        evolveThermalState(coldModel.fields, coldModel.states, equilibriumInterval, laws, equilibriumConfiguration);
    requireSimulationCondition(failures, hotStart.has_value() && coldStart.has_value(),
                               "Radiative equilibrium solves succeed from hot and cold initial states");
    if (hotStart && coldStart) {
        requireSimulationNear(failures, "Radiative equilibrium from hot start", hotStart->states[1].temperatureKelvin,
                              expectedEquilibriumTemperature, 1.0e-3, "K");
        requireSimulationNear(failures, "Radiative equilibrium from cold start", coldStart->states[1].temperatureKelvin,
                              expectedEquilibriumTemperature, 1.0e-3, "K");
    }
}

void checkOrbitalAndDaytimeInsolation(int& failures) {
    const auto orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    const auto astronomyState =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, chronology::planetGenerationEnd);
    const double solarConstant = astronomyState.referenceSolarIrradianceWattsPerSquareMeter;
    const double expectedGlobalMean =
        0.25 * solarConstant /
        std::sqrt(1.0 - astronomyState.solarOrbit.eccentricity * astronomyState.solarOrbit.eccentricity);

    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, 6.371e6);
    double weightedFluxSum = 0.0;
    double totalSolidAngle = 0.0;
    double equatorialSum = 0.0;
    std::size_t equatorialCount = 0U;
    double polarSum = 0.0;
    std::size_t polarCount = 0U;

    for (std::uint32_t column = 0U; column < grid->totalCellCount; ++column) {
        const double latitude = std::asin(std::clamp(grid->cellDirections[column].coordinateY, -1.0, 1.0));
        const double flux =
            computeOrbitAveragedInsolationFluxWattsPerSquareMeter(latitude, solarConstant, astronomyState.solarOrbit);
        weightedFluxSum += flux * grid->cellSolidAnglesSteradians[column];
        totalSolidAngle += grid->cellSolidAnglesSteradians[column];
        if (std::abs(latitude) < 0.25) {
            equatorialSum += flux;
            ++equatorialCount;
        } else if (std::abs(latitude) > 1.2) {
            polarSum += flux;
            ++polarCount;
        }
    }
    const double actualGlobalMean = weightedFluxSum / totalSolidAngle;
    requireSimulationNear(failures, "Annual orbit-averaged global mean insolation", actualGlobalMean,
                          expectedGlobalMean, 5.0e-4 * expectedGlobalMean, "W/m^2");
    requireSimulationCondition(failures,
                               equatorialCount > 0U && polarCount > 0U &&
                                   (equatorialSum / static_cast<double>(equatorialCount)) >
                                       2.0 * (polarSum / static_cast<double>(polarCount)),
                               "Equatorial insolation exceeds polar insolation by >2x at Earth obliquity");

    // Short-step Day Time regime: verify exact pi*R^2*S*(a/r)^2 sphere cross-section and zero nightside flux.
    world::MaterialFields fields{};
    fields.grid = grid;
    fields.radialLayerCount = 1U;
    fields.coreInnerRadiusMeters = 1.0e6;
    const std::size_t totalCells = world::totalColumnCellCount(grid->totalCellCount, 1U);
    fields.volumeCubicMeters.assign(totalCells, 1.0);
    fields.outerRadiusMeters.assign(totalCells, 6.371e6);
    fields.innerRadiusMeters.assign(totalCells, 1.0e6);
    std::vector<CellThermalProperties> zeroAlbedoProperties(totalCells, {4.0, 1.0, 0.0});

    const time::PhysicalInterval daytimeInterval{
        time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        time::ExactSeconds{60}};
    const auto daytimePowers =
        computeSurfaceAbsorbedSolarPowersWatts(fields, zeroAlbedoProperties, daytimeInterval, orbitConfiguration);
    requireSimulationCondition(failures, daytimePowers.has_value(), "Day Time insolation evaluation succeeds");
    if (daytimePowers) {
        double totalDaytimeWatts = 0.0;
        std::size_t nightCellCount = 0U;
        std::size_t dayCellCount = 0U;
        for (std::uint32_t column = 0U; column < grid->totalCellCount; ++column) {
            const double power = (*daytimePowers)[world::surfaceCellIndex(column, 1U)];
            totalDaytimeWatts += power;
            if (power == 0.0) {
                ++nightCellCount;
            } else if (power > 0.0) {
                ++dayCellCount;
            }
        }
        const auto midpointState = astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration,
            (daytimeInterval.beginSeconds + daytimeInterval.durationSeconds / 2U).toSimulationClock());
        const double expectedTotalWatts =
            std::numbers::pi * 6.371e6 * 6.371e6 *
            astronomy::solarIrradianceAtDistance(midpointState.referenceSolarIrradianceWattsPerSquareMeter,
                                                 midpointState.sunDistanceMeters);
        requireSimulationCondition(failures, dayCellCount > 250U && nightCellCount > 250U,
                                   "Day Time step produces distinct lit dayside and zero-flux nightside");
        requireSimulationNear(failures, "Day Time total absorbed power equals exact pi*R^2*S", totalDaytimeWatts,
                              expectedTotalWatts, 1.0e-11 * expectedTotalWatts, "W");
    }
}

void checkDataDrivenCustomMaterialAndRejections(int& failures) {
    static constexpr MaterialEquationOfState customMaterialA{
        .component = 91U,
        .solidus = {.referenceTemperatureKelvin = 3000.0, .pressureScalePascals = 20.0e9, .exponent = 0.4},
        .liquidus = std::nullopt,
        .meltingBandKelvin = 50.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = 1000.0,
        .latentHeatOfFusionJoulesPerKilogram = 0.0,
        .referenceDensityKilogramsPerCubicMeter = 4000.0,
        .referenceBulkModulusPascals = 150.0e9,
        .bulkModulusPressureDerivative = 4.0,
        .thermalExpansionCoefficientPerKelvin = 2.0e-5,
        .meltingExpansionFraction = 0.0,
        .referenceTemperatureKelvin = 300.0,
        .maximumPressurePascals = 1.0e12,
        .maximumTemperatureKelvin = 20000.0,
        .thermalConductivityWattsPerMeterKelvin = 10.0,
        .surfaceThermalEmissivity = 0.5,
        .surfaceBondAlbedo = 0.25,
        .radiogenicReferenceAgeSeconds = 1.0e15,
        .radiogenicIsotopes = {{{1.0e-10, 1.0e16}, {}, {}, {}}},
    };
    static constexpr MaterialEquationOfState customMaterialB{
        .component = 92U,
        .solidus = {.referenceTemperatureKelvin = 3000.0, .pressureScalePascals = 20.0e9, .exponent = 0.4},
        .liquidus = std::nullopt,
        .meltingBandKelvin = 50.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = 1000.0,
        .latentHeatOfFusionJoulesPerKilogram = 0.0,
        .referenceDensityKilogramsPerCubicMeter = 4000.0,
        .referenceBulkModulusPascals = 150.0e9,
        .bulkModulusPressureDerivative = 4.0,
        .thermalExpansionCoefficientPerKelvin = 2.0e-5,
        .meltingExpansionFraction = 0.0,
        .referenceTemperatureKelvin = 300.0,
        .maximumPressurePascals = 1.0e12,
        .maximumTemperatureKelvin = 20000.0,
        .thermalConductivityWattsPerMeterKelvin = 10.0,
        .surfaceThermalEmissivity = 1.0,
        .surfaceBondAlbedo = 0.25,
        .radiogenicReferenceAgeSeconds = 1.0e15,
        .radiogenicIsotopes = {{{0.0, 0.0}, {}, {}, {}}},
    };
    const std::array customLaws{makeMaterialComponentLaw<customMaterialA>(),
                                makeMaterialComponentLaw<customMaterialB>()};
    const auto customWorld = makeTwoCellWorld(customLaws[0], customLaws[1], 1000.0, 1000.0);

    ThermalStepConfiguration configuration = makeDefaultThermalStepConfiguration();
    configuration.enableSolarInsolation = false;
    auto customResult =
        evolveThermalState(customWorld.fields, customWorld.states,
                           {time::ExactSeconds{0}, time::ExactSeconds{static_cast<std::int64_t>(1'000'000'000)}},
                           customLaws, configuration);
    requireSimulationCondition(failures, customResult.has_value(),
                               "100% data-driven custom material keys (91, 92) evolve cleanly");
    if (customResult) {
        requireSimulationCondition(failures,
                                   customResult->ledger.radiogenicEnergyInputJoules > 0.0 &&
                                       customResult->ledger.radiatedEnergyOutputJoules > 0.0 &&
                                       customResult->states[1].temperatureKelvin < 1000.0,
                                   "Custom material radiogenic & radiative properties drive real thermal evolution");
    }

    // Rejection checks: cancellation, non-positive duration, invalid space temperature.
    std::stop_source stopSource;
    stopSource.request_stop();
    requireSimulationCondition(failures,
                               !evolveThermalState(customWorld.fields, customWorld.states,
                                                   {time::ExactSeconds{0}, time::ExactSeconds{10}}, customLaws,
                                                   configuration, stopSource.get_token())
                                    .has_value(),
                               "Reject cancelled thermal evolution step");
    requireSimulationCondition(failures,
                               !evolveThermalState(customWorld.fields, customWorld.states,
                                                   {time::ExactSeconds{0}, time::ExactSeconds{0}}, customLaws,
                                                   configuration)
                                    .has_value(),
                               "Reject zero-duration thermal evolution step");
    ThermalStepConfiguration invalidConfiguration = configuration;
    invalidConfiguration.spaceTemperatureKelvin = -5.0;
    requireSimulationCondition(failures,
                               !evolveThermalState(customWorld.fields, customWorld.states,
                                                   {time::ExactSeconds{0}, time::ExactSeconds{10}}, customLaws,
                                                   invalidConfiguration)
                                    .has_value(),
                               "Reject negative space temperature");
}

void checkSurfaceConductiveLidBalance(int& failures) {
    constexpr double surfaceArea = 1.0e12;
    constexpr double halfCellThicknessMeters = 47'800.0;
    constexpr double radiationCoefficient = forsteriteEquationOfState.surfaceThermalEmissivity *
                                            material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                            surfaceArea;
    constexpr double areaConductivity = surfaceArea * forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin;
    constexpr double lockupTemperature = forsteriteEquationOfState.solidus.referenceTemperatureKelvin +
                                         forsteriteEquationOfState.meltPercolationThreshold *
                                             (forsteriteEquationOfState.liquidus->referenceTemperatureKelvin -
                                              forsteriteEquationOfState.solidus.referenceTemperatureKelvin);
    constexpr double spaceFourth = fourthPower(cosmicMicrowaveBackgroundTemperatureKelvin);
    constexpr double solarPowerWatts = 240.0 * surfaceArea;

    SurfaceLidModel model{};
    model.radiationCoefficientsWattsPerKelvinFourth = {radiationCoefficient};
    model.areaConductivitiesWattsMetersPerKelvin = {areaConductivity};
    model.halfCellThicknessMeters = {halfCellThicknessMeters};
    model.moltenSkinThicknessMeters = {defaultMoltenConvectiveSkinMeters};
    model.lockupTemperaturesKelvin = {lockupTemperature};
    model.specificHeatCapacitiesJoulesPerKilogramKelvin = {
        forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin};
    model.latentHeatsOfFusionJoulesPerKilogram = {forsteriteEquationOfState.latentHeatOfFusionJoulesPerKilogram};
    model.meltPercolationThresholds = {forsteriteEquationOfState.meltPercolationThreshold};

    const auto evaluateAtTemperature = [&](double temperatureKelvin) {
        const double liquidFraction = thermodynamics::liquidMassFraction(
            temperatureKelvin, forsteriteEquationOfState.solidus.referenceTemperatureKelvin,
            forsteriteEquationOfState.liquidus->referenceTemperatureKelvin);
        const double liquidSlope = (temperatureKelvin > forsteriteEquationOfState.solidus.referenceTemperatureKelvin &&
                                    temperatureKelvin < forsteriteEquationOfState.liquidus->referenceTemperatureKelvin)
                                       ? (1.0 / (forsteriteEquationOfState.liquidus->referenceTemperatureKelvin -
                                                 forsteriteEquationOfState.solidus.referenceTemperatureKelvin))
                                       : 0.0;
        return evaluateSurfaceLidBalance(model, 0U, temperatureKelvin, liquidFraction, liquidSlope, solarPowerWatts,
                                         spaceFourth);
    };

    for (const double probeTemperature : {260.0, 900.0, 1250.0, 1550.0, 1620.0, 1750.0, 2040.0}) {
        const auto balance = evaluateAtTemperature(probeTemperature);
        const double conductiveHeatPower =
            balance.effectiveLidConductanceWattsPerKelvin * (probeTemperature - balance.skinTemperatureKelvin);
        const double balanceResidual = (conductiveHeatPower + solarPowerWatts) - balance.emittedPowerWatts;
        const double powerScale = std::max({std::abs(balance.emittedPowerWatts), std::abs(solarPowerWatts), 1.0});
        requireSimulationCondition(failures, std::abs(balanceResidual) <= 1.0e-13 * powerScale,
                                   "Surface lid skin balance satisfies exact conductive-radiative energy identity");

        const double deltaKelvin = 1.0e-4;
        const auto plusBalance = evaluateAtTemperature(probeTemperature + deltaKelvin);
        const auto minusBalance = evaluateAtTemperature(probeTemperature - deltaKelvin);
        const double plusConductive = plusBalance.effectiveLidConductanceWattsPerKelvin *
                                      ((probeTemperature + deltaKelvin) - plusBalance.skinTemperatureKelvin);
        const double minusConductive = minusBalance.effectiveLidConductanceWattsPerKelvin *
                                       ((probeTemperature - deltaKelvin) - minusBalance.skinTemperatureKelvin);
        const double finiteDifferenceSlope = (plusConductive - minusConductive) / (2.0 * deltaKelvin);
        const double derivativeError = std::abs(balance.emittedPowerDerivativeWattsPerKelvin - finiteDifferenceSlope);
        requireSimulationCondition(failures, derivativeError <= 1.0e-6 * std::max(std::abs(finiteDifferenceSlope), 1.0),
                                   "Surface lid analytic derivative matches centered finite difference");
    }

    const auto matureSolidState = evaluateAtTemperature(900.0);
    const auto moltenState = evaluateAtTemperature(2040.0);
    requireSimulationCondition(failures,
                               matureSolidState.conductiveLidThicknessMeters > 10'000.0 &&
                                   matureSolidState.conductiveLidThicknessMeters <= halfCellThicknessMeters + 1.0e-6,
                               "Mature solid crust conductive lid thickens toward half-cell scale (no 30 m cap)");
    const double matureHeatFlux = matureSolidState.effectiveLidConductanceWattsPerKelvin *
                                  (900.0 - matureSolidState.skinTemperatureKelvin) / surfaceArea;
    requireSimulationCondition(failures, matureHeatFlux > 0.03 && matureHeatFlux < 0.25,
                               "Mature cool crust geothermal heat flux lies in realistic rocky-planet range");
    requireSimulationCondition(failures,
                               moltenState.effectiveLidConductanceWattsPerKelvin >
                                   10'000.0 * matureSolidState.effectiveLidConductanceWattsPerKelvin,
                               "Molten convective lid conductance greatly exceeds mature solid crust conductance");
    requireSimulationCondition(failures, moltenState.skinTemperatureKelvin >= 1'400.0,
                               "Turbulent 10 mm magma-ocean skin radiates incandescently (>= 1,400 K at 2,040 K bulk)");

    const double equilibriumTemperature = std::pow(solarPowerWatts / radiationCoefficient + spaceFourth, 0.25);
    const auto equilibriumBalance = evaluateAtTemperature(equilibriumTemperature);
    requireSimulationNear(failures, "Conductive lid exact radiative equilibrium skin temperature",
                          equilibriumBalance.skinTemperatureKelvin, equilibriumTemperature, 1.0e-9, "K");
    requireSimulationNear(failures, "Conductive lid exact radiative equilibrium emitted power",
                          equilibriumBalance.emittedPowerWatts, solarPowerWatts, 1.0e-9 * solarPowerWatts, "W");
}

void checkContinentalThermalBlanketingConservationAndWarming(int& failures) {
    requireSimulationCondition(
        failures,
        computeContinentalBlanketingResistanceMeters(0.0) == 0.0 &&
            computeContinentalBlanketingResistanceMeters(4500.0) == 0.0 &&
            computeContinentalBlanketingResistanceMeters(35000.0) > 50000.0 &&
            computeContinentalBlanketingResistanceMeters(35000.0) <= 75000.0,
        "Continental blanketing ramp vanishes on thin oceanic crust and saturates at craton keel");

    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 19U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Continental blanketing test planet initializes");
    if (!initialized) {
        return;
    }

    const world::MaterialFields pureFields = *initialized->matter->fields;
    const auto& grid = *pureFields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = pureFields.radialLayerCount;
    const auto laws = defaultComponentLaws();

    world::MaterialFields cooledPureFields = pureFields;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        cooledPureFields.internalEnergyJoules[world::surfaceCellIndex(columnIndex, layerCount)] *= 0.45;
    }
    const auto pureStates = recoverMaterialStates(cooledPureFields, laws);
    requireSimulationCondition(failures, pureStates.has_value(), "Pure oceanic thermal test fixture recovers EOS");
    if (!pureStates) {
        return;
    }

    world::MaterialFields blanketedFields = cooledPureFields;
    const std::uint32_t targetSurfaceCell = world::surfaceCellIndex(0U, layerCount);
    const double surfaceArea = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[0],
                                                                 blanketedFields.outerRadiusMeters[targetSurfaceCell]);
    const double targetFelsicMass = 35000.0 * surfaceArea * 2680.0;
    const double equalVolumeForsteriteMass = targetFelsicMass * (3227.0 / 2680.0);
    std::vector<world::ComponentMass> rebuiltComponents;
    std::vector<std::size_t> rebuiltOffsets(world::cellCount(blanketedFields) + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < world::cellCount(blanketedFields); ++cellIndex) {
        rebuiltOffsets[cellIndex] = rebuiltComponents.size();
        for (const auto& entry : world::componentsAt(blanketedFields, cellIndex)) {
            if (cellIndex == targetSurfaceCell && entry.component == forsteriteComponent &&
                entry.kilograms > equalVolumeForsteriteMass) {
                rebuiltComponents.push_back({forsteriteComponent, entry.kilograms - equalVolumeForsteriteMass});
                rebuiltComponents.push_back({felsicComponent, targetFelsicMass});
            } else {
                rebuiltComponents.push_back(entry);
            }
        }
    }
    rebuiltOffsets.back() = rebuiltComponents.size();
    blanketedFields.components = std::move(rebuiltComponents);
    blanketedFields.componentOffsets = std::move(rebuiltOffsets);
    const auto matchedSurfaceState = evaluateAtPressureAndTemperature(
        world::componentsAt(blanketedFields, targetSurfaceCell), laws, (*pureStates)[targetSurfaceCell].pressurePascals,
        (*pureStates)[targetSurfaceCell].temperatureKelvin);
    requireSimulationCondition(failures, matchedSurfaceState.has_value(),
                               "Equal-temperature blanketed surface cell evaluates cleanly");
    if (!matchedSurfaceState) {
        return;
    }
    blanketedFields.internalEnergyJoules[targetSurfaceCell] = matchedSurfaceState->internalEnergyJoules;

    const auto pureBlanketing = computeColumnContinentalBlanketingThicknessMeters(cooledPureFields, laws);
    const auto cratonBlanketing = computeColumnContinentalBlanketingThicknessMeters(blanketedFields, laws);
    requireSimulationCondition(
        failures,
        pureBlanketing.size() == columnCount && pureBlanketing[0] == 0.0 && cratonBlanketing[0] > 50000.0 &&
            cratonBlanketing[1] == 0.0,
        "EOS continental blanketing vanishes on forsterite and activates strictly on buoyant felsic columns");

    const auto blanketedStates = recoverMaterialStates(blanketedFields, laws);
    requireSimulationCondition(failures, blanketedStates.has_value(),
                               "Continental blanketing thermal test fixture recovers EOS");
    if (!blanketedStates) {
        return;
    }

    ThermalStepConfiguration configuration = makeDefaultThermalStepConfiguration();
    configuration.enableRadiogenicHeating = false;
    configuration.enableTidalHeating = false;
    configuration.enableSolarInsolation = false;
    configuration.enableSurfaceRadiation = true;
    configuration.enableThermalConduction = true;
    const time::PhysicalInterval interval{time::ExactSeconds{0}, time::ExactSeconds{static_cast<std::int64_t>(
                                                                     50.0e6 * chronology::secondsPerJulianYear)}};
    const auto pureResult = evolveThermalState(cooledPureFields, *pureStates, interval, laws, configuration);
    const auto blanketedResult = evolveThermalState(blanketedFields, *blanketedStates, interval, laws, configuration);
    requireSimulationCondition(failures, pureResult.has_value() && blanketedResult.has_value(),
                               "Continental blanketing conduction evolution succeeds");
    if (pureResult && blanketedResult) {
        const std::uint32_t subContinentalMantleCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
        const double blanketedMantleTemperature = blanketedResult->states[subContinentalMantleCell].temperatureKelvin;
        const double oceanicMantleTemperature = pureResult->states[subContinentalMantleCell].temperatureKelvin;
        requireSimulationCondition(failures, blanketedMantleTemperature > oceanicMantleTemperature + 1.0,
                                   "Continental tectosphere blanketing traps heat in sub-continental upper mantle "
                                   "(Gurnis 1988; Coltice 2007)");
        const double relativeResidual =
            std::abs(blanketedResult->ledger.balanceResidualJoules) /
            std::max(std::abs(blanketedResult->ledger.initialTotalInternalEnergyJoules), 1.0);
        requireSimulationCondition(
            failures, relativeResidual < 1.0e-13,
            "Continental tectosphere blanketing preserves exact thermal energy conservation (< 1e-13)");
    }
}

void checkRadiogenicConservationTidalHeatingAndSeasons(int& failures) {
    const auto laws = defaultComponentLaws();
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2200.0;
    initializationConfiguration.mixingAmplitude = 0.05;
    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L=2 planet initializes for radiogenic/tidal/seasonal checks");
    if (!initialized) {
        return;
    }

    const auto sumVector = [](std::span<const double> values) noexcept {
        world::CompensatedSum total{};
        for (double value : values) {
            world::accumulate(total, value);
        }
        return world::combined(total);
    };

    // 1. Exact radiogenic heat-inventory conservation (< 1e-13) across petrologic differentiation AND 2D->3D sync.
    {
        world::MaterialFields workingFields = *initialized->matter->fields;
        const auto initialReferencePowers = computeCellReferenceRadiogenicPowersWatts(workingFields, laws);
        requireSimulationCondition(failures, initialReferencePowers.has_value(),
                                   "Initial reference radiogenic powers compute");
        if (initialReferencePowers) {
            const double initialTotalPower = sumVector(*initialReferencePowers);
            const auto reactions = crustalTectonics::applyPetrologicReactions(
                workingFields, initialized->material, laws, 5.0e6 * chronology::secondsPerJulianYear);
            requireSimulationCondition(failures, reactions.has_value(), "Petrologic differentiation succeeds");
            const auto afterPetrologyPowers = computeCellReferenceRadiogenicPowersWatts(workingFields, laws);
            requireSimulationCondition(failures, afterPetrologyPowers.has_value(),
                                       "Post-petrology reference radiogenic powers compute");
            if (afterPetrologyPowers) {
                const double afterPetrologyTotal = sumVector(*afterPetrologyPowers);
                requireSimulationNear(failures, "Radiogenic inventory invariant after petrologic differentiation",
                                      afterPetrologyTotal, initialTotalPower, 1.0e-13 * initialTotalPower, "W");
            }

            // Build a 2D crustal surface with thick felsic continents on half the planet and sync into 3D fields.
            const auto initialSkins = computeColumnRadiatingSurfaceTemperaturesKelvin(
                workingFields, initialized->material, laws, time::ExactSeconds{0},
                makeDefaultThermalStepConfiguration());
            auto crustalSurface =
                crustalSurface::initializeCrustalSurface(workingFields, initialized->material, laws, initialSkins);
            requireSimulationCondition(failures, crustalSurface.has_value(),
                                       "2D crustal surface initializes for radiogenic sync conservation check");
            if (crustalSurface) {
                for (std::uint32_t cell = 0U; cell < crustalSurface->cellCount; cell += 2U) {
                    crustalSurface->layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 32'000.0F;
                    crustalSurface->layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] =
                        static_cast<std::uint8_t>(felsicComponent);
                }
                const auto synced =
                    crustalTectonics::synchronizeSurfaceShellContinentalCrust(workingFields, laws, *crustalSurface);
                requireSimulationCondition(failures, synced.has_value() && *synced,
                                           "2D->3D continental sync mutates 3D felsic mass");
                const auto afterSyncPowers = computeCellReferenceRadiogenicPowersWatts(workingFields, laws);
                requireSimulationCondition(failures, afterSyncPowers.has_value(),
                                           "Post-sync reference radiogenic powers compute");
                if (afterSyncPowers) {
                    const double afterSyncTotal = sumVector(*afterSyncPowers);
                    requireSimulationNear(failures, "Radiogenic inventory invariant after 2D->3D continental sync",
                                          afterSyncTotal, initialTotalPower, 1.0e-13 * initialTotalPower, "W");
                }
            }
        }
    }

    // 2. Real Earth-Moon tidal dissipation wired into evolveThermalState matches exact spin-orbit loss (< 1e-12).
    {
        ThermalStepConfiguration tidalOnly = makeDefaultThermalStepConfiguration();
        tidalOnly.enableSolarInsolation = false;
        tidalOnly.enableSurfaceRadiation = false;
        tidalOnly.enableRadiogenicHeating = false;
        tidalOnly.enableThermalConduction = false;
        tidalOnly.enableTidalHeating = true;
        const time::PhysicalInterval oneMegayear{
            time::ExactSeconds{0},
            time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)}};
        const auto tidalResult =
            evolveThermalState(*initialized->matter->fields, initialized->material, oneMegayear, laws, tidalOnly);
        requireSimulationCondition(failures, tidalResult.has_value(), "Tidal-only thermal step succeeds");
        if (tidalResult) {
            const auto expectedTidal = astronomy::evaluateTidalDissipation(tidalOnly.orbitConfiguration, 0.0,
                                                                           oneMegayear.durationSeconds.toDouble());
            requireSimulationNear(failures, "Thermal tidal energy matches exact Earth-Moon mechanical dissipation",
                                  tidalResult->ledger.tidalEnergyInputJoules, expectedTidal.dissipatedEnergyJoules,
                                  1.0e-12 * expectedTidal.dissipatedEnergyJoules, "J");
            requireSimulationNear(failures, "Tidal-only net energy change equals tidal dissipation",
                                  tidalResult->ledger.netInternalEnergyChangeJoules,
                                  expectedTidal.dissipatedEnergyJoules, 1.0e-12 * expectedTidal.dissipatedEnergyJoules,
                                  "J");
        }
    }

    // 3. Multi-day seasonal insolation quadrature (solarDay < dt < orbitalPeriod) preserves hemispheric solstice
    // asymmetry rather than collapsing immediately to symmetric annual average.
    {
        const auto orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
        const auto cellProperties = computeCellThermalProperties(*initialized->matter->fields, laws).value();
        const time::ExactSeconds decemberSolsticeEpoch{
            static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)};
        const time::PhysicalInterval thirtyDays{decemberSolsticeEpoch, time::ExactSeconds{static_cast<std::int64_t>(
                                                                           30.0 * chronology::secondsPerJulianDay)}};
        const auto seasonalPowers = computeSurfaceAbsorbedSolarPowersWatts(*initialized->matter->fields, cellProperties,
                                                                           thirtyDays, orbitConfiguration);
        requireSimulationCondition(failures, seasonalPowers.has_value(), "30-day seasonal insolation evaluates");
        if (seasonalPowers) {
            const auto& grid = *initialized->matter->fields->grid;
            const std::uint32_t layerCount = initialized->matter->fields->radialLayerCount;
            double northPolarFluxSum = 0.0;
            double southPolarFluxSum = 0.0;
            std::size_t northPolarCount = 0U;
            std::size_t southPolarCount = 0U;
            for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
                const double latitude = std::asin(std::clamp(grid.cellDirections[column].coordinateY, -1.0, 1.0));
                const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
                const double area =
                    world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[column],
                                                      initialized->matter->fields->outerRadiusMeters[surfaceCell]);
                const double flux = (*seasonalPowers)[surfaceCell] / std::max(area, 1.0);
                if (latitude > 1.2) {
                    northPolarFluxSum += flux;
                    ++northPolarCount;
                } else if (latitude < -1.2) {
                    southPolarFluxSum += flux;
                    ++southPolarCount;
                }
            }
            const double northMean = northPolarCount > 0U ? (northPolarFluxSum / northPolarCount) : -1.0;
            const double southMean = southPolarCount > 0U ? (southPolarFluxSum / southPolarCount) : -1.0;
            requireSimulationCondition(
                failures, northPolarCount > 0U && southPolarCount > 0U && southMean > 250.0 && northMean < 5.0,
                "30-day December solstice step shows Antarctic summer (>250 W/m^2) vs Arctic "
                "polar night (<5 W/m^2)");
        }
    }
}

void checkStefanFactorTwoRadialRefinementAndStratifiedSurfaceOpticalProperties(int& failures) {
    // 1. CEB-08 & CEB-09: Exact factor-of-2 whole-cell Stefan lid thickness AND K=8 vs K=16 radial refinement
    //    invariance (both at solidification onset and at fixed areal enthalpy deficit / 5 km solidified crust).
    {
        constexpr double surfaceArea = 1.0e12;
        constexpr double radiationCoefficient = forsteriteEquationOfState.surfaceThermalEmissivity *
                                                material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                                surfaceArea;
        constexpr double areaConductivity =
            surfaceArea * forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin;
        constexpr double specificHeat = forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
        constexpr double latentHeat = forsteriteEquationOfState.latentHeatOfFusionJoulesPerKilogram;
        constexpr double percolation = forsteriteEquationOfState.meltPercolationThreshold;
        constexpr double solidus = forsteriteEquationOfState.solidus.referenceTemperatureKelvin;
        constexpr double liquidus = forsteriteEquationOfState.liquidus->referenceTemperatureKelvin;
        constexpr double lockupTemperature = solidus + percolation * (liquidus - solidus);
        constexpr double spaceFourth = fourthPower(cosmicMicrowaveBackgroundTemperatureKelvin);
        constexpr double solarPowerWatts = 240.0 * surfaceArea;
        const double equilibriumTemperature = std::pow(solarPowerWatts / radiationCoefficient + spaceFourth, 0.25);
        const double stefanEnthalpyScale =
            0.5 * specificHeat * (lockupTemperature - equilibriumTemperature) + latentHeat * percolation;
        const double lockupEnthalpy = specificHeat * lockupTemperature + latentHeat * percolation;

        auto buildModelForHalfThickness = [&](double halfThicknessMeters) {
            SurfaceLidModel model{};
            model.radiationCoefficientsWattsPerKelvinFourth = {radiationCoefficient};
            model.areaConductivitiesWattsMetersPerKelvin = {areaConductivity};
            model.halfCellThicknessMeters = {halfThicknessMeters};
            model.moltenSkinThicknessMeters = {defaultMoltenConvectiveSkinMeters};
            model.lockupTemperaturesKelvin = {lockupTemperature};
            model.specificHeatCapacitiesJoulesPerKilogramKelvin = {specificHeat};
            model.latentHeatsOfFusionJoulesPerKilogram = {latentHeat};
            model.meltPercolationThresholds = {percolation};
            return model;
        };

        // K = 8 (~95.6 km top cell, halfThickness = 47.8 km) vs K = 16 (~47.8 km top cell, halfThickness = 23.9 km).
        const SurfaceLidModel coarseModel = buildModelForHalfThickness(47'800.0);
        const SurfaceLidModel refinedModel = buildModelForHalfThickness(23'900.0);

        // At lockup onset (enthalpy deficit == 0), chill-crust floor is strictly independent of radial cell thickness.
        const auto coarseOnset = evaluateSurfaceLidBalance(coarseModel, 0U, lockupTemperature, percolation, 0.0,
                                                           solarPowerWatts, spaceFourth);
        const auto refinedOnset = evaluateSurfaceLidBalance(refinedModel, 0U, lockupTemperature, percolation, 0.0,
                                                            solarPowerWatts, spaceFourth);
        requireSimulationNear(failures, "CEB-09 K=8 vs K=16 onset conductive lid thickness matches",
                              coarseOnset.conductiveLidThicknessMeters, refinedOnset.conductiveLidThicknessMeters,
                              1.0e-12 * std::max(coarseOnset.conductiveLidThicknessMeters, 1.0), "m");
        requireSimulationNear(failures, "CEB-09 K=8 vs K=16 onset skin temperature matches",
                              coarseOnset.skinTemperatureKelvin, refinedOnset.skinTemperatureKelvin, 1.0e-11, "K");

        // CEB-08 exact factor-of-2 check on forsterite just below solidus (100% solid, fluidMobility == 0):
        const double subSolidusTemperature = solidus - 5.0;
        const double subSolidusDeficit = lockupEnthalpy - specificHeat * subSolidusTemperature;
        const double expectedFactorTwoThickness = (2.0 * 47'800.0) * (subSolidusDeficit / stefanEnthalpyScale);
        const double expectedLidMeters =
            std::sqrt(defaultMinimumSolidChillCrustMeters * defaultMinimumSolidChillCrustMeters +
                      expectedFactorTwoThickness * expectedFactorTwoThickness);
        const auto forsteriteSubSolidus =
            evaluateSurfaceLidBalance(coarseModel, 0U, subSolidusTemperature, 0.0, 0.0, solarPowerWatts, spaceFourth);
        requireSimulationNear(failures, "CEB-08 exact factor-of-2 Stefan conductive lid thickness on forsterite",
                              forsteriteSubSolidus.conductiveLidThicknessMeters, expectedLidMeters, 1.0e-6, "m");

        // CEB-09 K=8 (H = 95.6 km) vs K=16 (H = 47.8 km) radial refinement invariance at equal solidified areal
        // enthalpy (20 km solid crust using narrow-band solid so both K=8 and K=16 are strictly solid with phi == 0):
        constexpr double narrowSpecificHeat = ironEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
        constexpr double narrowLatentHeat = ironEquationOfState.latentHeatOfFusionJoulesPerKilogram;
        constexpr double narrowPercolation = ironEquationOfState.meltPercolationThreshold;
        constexpr double narrowSolidus = ironEquationOfState.solidus.referenceTemperatureKelvin;
        constexpr double narrowLockup = narrowSolidus + narrowPercolation * ironEquationOfState.meltingBandKelvin;
        const double narrowStefanScale =
            0.5 * narrowSpecificHeat * (narrowLockup - equilibriumTemperature) + narrowLatentHeat * narrowPercolation;
        const double narrowLockupEnthalpy = narrowSpecificHeat * narrowLockup + narrowLatentHeat * narrowPercolation;
        auto buildNarrowModel = [&](double halfThicknessMeters) {
            SurfaceLidModel model = buildModelForHalfThickness(halfThicknessMeters);
            model.lockupTemperaturesKelvin = {narrowLockup};
            model.specificHeatCapacitiesJoulesPerKilogramKelvin = {narrowSpecificHeat};
            model.latentHeatsOfFusionJoulesPerKilogram = {narrowLatentHeat};
            model.meltPercolationThresholds = {narrowPercolation};
            return model;
        };
        constexpr double targetSolidCrustMeters = 20'000.0;
        const double coarseSolidTemperatureKelvin =
            (narrowLockupEnthalpy - narrowStefanScale * (targetSolidCrustMeters / (2.0 * 47'800.0))) /
            narrowSpecificHeat;
        const double refinedSolidTemperatureKelvin =
            (narrowLockupEnthalpy - narrowStefanScale * (targetSolidCrustMeters / (2.0 * 23'900.0))) /
            narrowSpecificHeat;
        const auto coarseTwentyKilometerBalance = evaluateSurfaceLidBalance(
            buildNarrowModel(47'800.0), 0U, coarseSolidTemperatureKelvin, 0.0, 0.0, solarPowerWatts, spaceFourth);
        const auto refinedTwentyKilometerBalance = evaluateSurfaceLidBalance(
            buildNarrowModel(23'900.0), 0U, refinedSolidTemperatureKelvin, 0.0, 0.0, solarPowerWatts, spaceFourth);
        const double expectedTwentyKilometerLid =
            std::sqrt(defaultMinimumSolidChillCrustMeters * defaultMinimumSolidChillCrustMeters +
                      targetSolidCrustMeters * targetSolidCrustMeters);
        requireSimulationNear(failures, "CEB-08/CEB-09 K=8 20 km solid Stefan lid matches exact 2*halfThickness*f",
                              coarseTwentyKilometerBalance.conductiveLidThicknessMeters, expectedTwentyKilometerLid,
                              1.0e-6, "m");
        requireSimulationNear(failures, "CEB-09 K=8 vs K=16 solid Stefan lid invariance at 20 km crust",
                              coarseTwentyKilometerBalance.conductiveLidThicknessMeters,
                              refinedTwentyKilometerBalance.conductiveLidThicknessMeters, 1.0e-6, "m");
    }

    // 2. CEB-10: Outermost gravity-stratified crustal material controls surface Bond albedo and IR emissivity,
    //    NOT diluted across ~95 km of underlying mantle peridotite, while bulk thermal conductivity stays volumetric.
    {
        const auto laws = defaultComponentLaws();
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 29U;
        planetConfiguration.subdivisionLevel = 1U;
        planetConfiguration.radialLayerCount = 8U;
        planetConfiguration.mixingAmplitude = 0.0;
        const auto initialized = planetInitialization::initializePlanet(planetConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "CEB-10 planet initializes");
        if (initialized) {
            world::MaterialFields fields = *initialized->matter->fields;
            const auto& grid = *fields.grid;
            const std::uint32_t layerCount = fields.radialLayerCount;
            const std::uint32_t basaltColumnSurfaceCell = world::surfaceCellIndex(0U, layerCount);
            const std::uint32_t felsicColumnSurfaceCell = world::surfaceCellIndex(1U, layerCount);
            const double basaltArea = world::radialFaceAreaSquareMeters(
                grid.cellSolidAnglesSteradians[0], fields.outerRadiusMeters[basaltColumnSurfaceCell]);
            const double felsicArea = world::radialFaceAreaSquareMeters(
                grid.cellSolidAnglesSteradians[1], fields.outerRadiusMeters[felsicColumnSurfaceCell]);
            const double sevenKilometerBasaltMass =
                7'000.0 * basaltArea * basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
            const double thirtyFiveKilometerFelsicMass =
                35'000.0 * felsicArea * felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;

            std::vector<world::ComponentMass> rebuiltComponents;
            std::vector<std::size_t> rebuiltOffsets(world::cellCount(fields) + 1U, 0U);
            for (std::size_t cellIndex = 0U; cellIndex < world::cellCount(fields); ++cellIndex) {
                rebuiltOffsets[cellIndex] = rebuiltComponents.size();
                for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                    if (cellIndex == basaltColumnSurfaceCell && entry.component == forsteriteComponent &&
                        entry.kilograms > sevenKilometerBasaltMass) {
                        rebuiltComponents.push_back({forsteriteComponent, entry.kilograms - sevenKilometerBasaltMass});
                        rebuiltComponents.push_back({basaltComponent, sevenKilometerBasaltMass});
                    } else if (cellIndex == felsicColumnSurfaceCell && entry.component == forsteriteComponent &&
                               entry.kilograms > thirtyFiveKilometerFelsicMass) {
                        rebuiltComponents.push_back(
                            {forsteriteComponent, entry.kilograms - thirtyFiveKilometerFelsicMass});
                        rebuiltComponents.push_back({felsicComponent, thirtyFiveKilometerFelsicMass});
                    } else {
                        rebuiltComponents.push_back(entry);
                    }
                }
            }
            rebuiltOffsets.back() = rebuiltComponents.size();
            fields.components = std::move(rebuiltComponents);
            fields.componentOffsets = std::move(rebuiltOffsets);

            const auto properties = computeCellThermalProperties(fields, laws);
            requireSimulationCondition(failures, properties.has_value(),
                                       "CEB-10 stratified thermal properties evaluate");
            if (properties) {
                const auto& basaltProperties = (*properties)[basaltColumnSurfaceCell];
                const auto& felsicProperties = (*properties)[felsicColumnSurfaceCell];
                requireSimulationNear(failures, "CEB-10 7 km basalt crust controls surface Bond albedo",
                                      basaltProperties.surfaceBondAlbedo, basaltEquationOfState.surfaceBondAlbedo,
                                      1.0e-6, "albedo");
                requireSimulationNear(failures, "CEB-10 7 km basalt crust controls surface thermal emissivity",
                                      basaltProperties.surfaceThermalEmissivity,
                                      basaltEquationOfState.surfaceThermalEmissivity, 1.0e-6, "emissivity");
                requireSimulationNear(failures, "CEB-10 35 km felsic continent controls surface Bond albedo",
                                      felsicProperties.surfaceBondAlbedo, felsicEquationOfState.surfaceBondAlbedo,
                                      1.0e-6, "albedo");
                requireSimulationNear(failures, "CEB-10 35 km felsic continent controls surface thermal emissivity",
                                      felsicProperties.surfaceThermalEmissivity,
                                      felsicEquationOfState.surfaceThermalEmissivity, 1.0e-6, "emissivity");
                double expectedBasaltCellVolumeSum = 0.0;
                double expectedBasaltCellConductivitySum = 0.0;
                for (const auto& entry : world::componentsAt(fields, basaltColumnSurfaceCell)) {
                    const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
                    if (equation != nullptr && entry.kilograms > 0.0) {
                        const double volume = entry.kilograms / equation->referenceDensityKilogramsPerCubicMeter;
                        expectedBasaltCellVolumeSum += volume;
                        expectedBasaltCellConductivitySum += volume * equation->thermalConductivityWattsPerMeterKelvin;
                    }
                }
                const double expectedVolumeWeightedConductivity =
                    expectedBasaltCellConductivitySum / expectedBasaltCellVolumeSum;
                requireSimulationNear(failures, "CEB-10 bulk thermal conductivity remains volume-weighted across K-1",
                                      basaltProperties.thermalConductivityWattsPerMeterKelvin,
                                      expectedVolumeWeightedConductivity, 1.0e-12, "W/(m*K)");
                requireSimulationCondition(failures,
                                           basaltProperties.thermalConductivityWattsPerMeterKelvin >
                                               basaltEquationOfState.thermalConductivityWattsPerMeterKelvin + 0.5,
                                           "CEB-10 bulk thermal conductivity reflects deep mantle K-1 rather than "
                                           "overwriting with thin basalt crust");
            }
        }
    }
}

void checkMagmaOceanTurbulentConvectiveCoolingAndConservation(int& failures) {
    // 1. Direct interface kernel checks: exact 0 W on solid mantle (phi < 0.25) and sub-adiabatic molten pairs,
    //    positive Solomatov (2000) Eq. 11 flux and centered-difference derivative match on super-adiabatic melt.
    const MagmaOceanRadialInterface probeInterface{
        .lowerCellIndex = 1U,
        .upperCellIndex = 2U,
        .lowerToUpperEntryIndex = 0U,
        .upperToLowerEntryIndex = 0U,
        .adiabaticTemperatureRatio = 0.90,
        .turbulentConvectiveCoefficientWattsPerKelvinFourThirds = 1.0e14,
        .percolationThreshold = 0.40,
        .logSolidToLiquidViscosityContrast = 45.0,
        .valid = true,
    };
    const auto zeroMeltFlux = evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0, 0.0, 0.0, 1800.0);
    const auto solidFlux = evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0, 0.15, 0.0, 1800.0);
    const auto subAdiabaticFlux = evaluateMagmaOceanInterfaceFlux(probeInterface, 2200.0, 0.95, 0.0, 2000.0);
    const auto superAdiabaticFlux = evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0, 0.95, 0.0, 2100.0);
    const double perturbationKelvin = 1.0e-3;
    const auto plusLower =
        evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0 + perturbationKelvin, 0.95, 0.0, 2100.0);
    const auto minusLower =
        evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0 - perturbationKelvin, 0.95, 0.0, 2100.0);
    const double finiteDiffLowerSlope =
        (plusLower.upwardPowerWatts - minusLower.upwardPowerWatts) / (2.0 * perturbationKelvin);
    const auto plusUpper =
        evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0, 0.95, 0.0, 2100.0 + perturbationKelvin);
    const auto minusUpper =
        evaluateMagmaOceanInterfaceFlux(probeInterface, 2600.0, 0.95, 0.0, 2100.0 - perturbationKelvin);
    const double finiteDiffUpperSlope =
        -(plusUpper.upwardPowerWatts - minusUpper.upwardPowerWatts) / (2.0 * perturbationKelvin);
    requireSimulationCondition(
        failures,
        zeroMeltFlux.upwardPowerWatts == 0.0 &&
            solidFlux.upwardPowerWatts <= 1.0e-8 * superAdiabaticFlux.upwardPowerWatts &&
            subAdiabaticFlux.upwardPowerWatts == 0.0 && superAdiabaticFlux.upwardPowerWatts > 1.0e16 &&
            std::abs(superAdiabaticFlux.lowerTemperatureSlopeWattsPerKelvin - finiteDiffLowerSlope) <=
                1.0e-6 * finiteDiffLowerSlope &&
            std::abs(superAdiabaticFlux.upperTemperatureSlopeWattsPerKelvin - finiteDiffUpperSlope) <=
                1.0e-6 * finiteDiffUpperSlope,
        "Solomatov (2000) magma-ocean flux vanishes on solid/sub-adiabatic cells and matches analytic slopes");

    // 2. Coupled L=1 Hadean magma ocean cools below rheological lock-up within 1 Myr with < 1e-13 energy residual
    //    and exact 1T == 4T bitwise determinism, while conductive-only mode keeps L6 trapped > 2400 K.
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2400.0;
    initializationConfiguration.mixingAmplitude = 0.02;
    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Magma-ocean test planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = defaultComponentLaws();
    const auto& initialFields = *initialized->matter->fields;
    const time::PhysicalInterval oneMegayearInterval{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    ThermalStepConfiguration magmaOceanConfig = makeDefaultThermalStepConfiguration();
    magmaOceanConfig.enableMagmaOceanConvectiveTransport = true;
    ThermalStepConfiguration conductiveOnlyConfig = magmaOceanConfig;
    conductiveOnlyConfig.enableMagmaOceanConvectiveTransport = false;

    core::WorkQueue fourQueue(4U);
    const auto magmaOceanSingle =
        evolveThermalState(initialFields, initialized->material, oneMegayearInterval, laws, magmaOceanConfig);
    const auto magmaOceanParallel = evolveThermalState(initialFields, initialized->material, oneMegayearInterval, laws,
                                                       magmaOceanConfig, {}, &fourQueue);
    const auto conductiveOnly =
        evolveThermalState(initialFields, initialized->material, oneMegayearInterval, laws, conductiveOnlyConfig);
    requireSimulationCondition(
        failures, magmaOceanSingle.has_value() && magmaOceanParallel.has_value() && conductiveOnly.has_value(),
        "Magma-ocean and conductive-only 1 Myr evolutions succeed");
    if (!magmaOceanSingle || !magmaOceanParallel || !conductiveOnly) {
        return;
    }

    const std::uint32_t layerCount = initialFields.radialLayerCount;
    const std::uint32_t upperMantleCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
    const double magmaOceanUpperMantleTemperature = magmaOceanSingle->states[upperMantleCell].temperatureKelvin;
    const double conductiveUpperMantleTemperature = conductiveOnly->states[upperMantleCell].temperatureKelvin;
    const double relativeEnergyResidual =
        std::abs(magmaOceanSingle->ledger.balanceResidualJoules) /
        std::max(std::abs(magmaOceanSingle->ledger.initialTotalInternalEnergyJoules), 1.0);
    const bool bitwiseDeterministic =
        magmaOceanSingle->fields.internalEnergyJoules == magmaOceanParallel->fields.internalEnergyJoules;
    requireSimulationCondition(
        failures,
        magmaOceanUpperMantleTemperature < conductiveUpperMantleTemperature - 400.0 &&
            magmaOceanUpperMantleTemperature < 2150.0 && relativeEnergyResidual < 1.0e-13 && bitwiseDeterministic,
        "Solomatov magma-ocean transport cools upper mantle to solid lock-up (<2150 K) with <1e-13 energy conservation "
        "and exact 1T == 4T bitwise parity");
}

} // namespace

int runThermalEvolutionCoreTests() {
    int failures = 0;
    checkAnalyticRadiogenicHeating(failures);
    checkTwoCellAnalyticConduction(failures);
    checkOneCellRadiativeCoolingAndEquilibrium(failures);
    checkOrbitalAndDaytimeInsolation(failures);
    checkDataDrivenCustomMaterialAndRejections(failures);
    checkSurfaceConductiveLidBalance(failures);
    checkContinentalThermalBlanketingConservationAndWarming(failures);
    checkRadiogenicConservationTidalHeatingAndSeasons(failures);
    checkStefanFactorTwoRadialRefinementAndStratifiedSurfaceOpticalProperties(failures);
    checkMagmaOceanTurbulentConvectiveCoolingAndConservation(failures);
    return failures;
}

} // namespace derivean::simulation::test
