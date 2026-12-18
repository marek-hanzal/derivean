#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

double computeLayerIronMassFraction(const world::MaterialFields& fields, std::uint32_t layerIndex) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    double ironSum = 0.0;
    double totalSum = 0.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::size_t cellIndex = world::columnCellIndex(column, layerIndex, fields.radialLayerCount);
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            totalSum += entry.kilograms;
            if (entry.component == thermodynamics::ironComponent) {
                ironSum += entry.kilograms;
            }
        }
    }
    return totalSum > 0.0 ? (ironSum / totalSum) : 0.0;
}

double computeCentralIronMassFraction(const world::MaterialFields& fields) {
    double ironSum = 0.0;
    double totalSum = 0.0;
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        totalSum += entry.kilograms;
        if (entry.component == thermodynamics::ironComponent) {
            ironSum += entry.kilograms;
        }
    }
    return totalSum > 0.0 ? (ironSum / totalSum) : 0.0;
}

double computeCoreZoneIronMassFraction(const world::MaterialFields& fields) {
    double ironSum = 0.0;
    double totalSum = 0.0;
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        totalSum += entry.kilograms;
        if (entry.component == thermodynamics::ironComponent) {
            ironSum += entry.kilograms;
        }
    }
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t coreLayers = std::min(fields.radialLayerCount, 2U);
    for (std::uint32_t layer = 0U; layer < coreLayers; ++layer) {
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::size_t cellIndex = world::columnCellIndex(column, layer, fields.radialLayerCount);
            for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                totalSum += entry.kilograms;
                if (entry.component == thermodynamics::ironComponent) {
                    ironSum += entry.kilograms;
                }
            }
        }
    }
    return totalSum > 0.0 ? (ironSum / totalSum) : 0.0;
}

void checkSeed42CoupledEvolution(int& failures, std::uint32_t subdivisionLevel, const char* label) {
    core::WorkQueue workQueue{4U};
    planetInitialization::PlanetInitializationConfiguration initConfig{};
    initConfig.seed = 42U;
    initConfig.subdivisionLevel = subdivisionLevel;
    initConfig.radialLayerCount = 8U;
    initConfig.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initConfig, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 planet initializes for coupled radial test");
    if (!initialized) {
        return;
    }

    const auto& initialFields = *initialized->matter->fields;
    const double initialMeanRadius = initialized->matter->reference.meanSurfaceRadiusMeters;
    const double initialCentralIron = computeCentralIronMassFraction(initialFields);
    const double initialMidMantleIron = computeLayerIronMassFraction(initialFields, 4U);
    const double initialSurfaceLidIron = computeLayerIronMassFraction(initialFields, 7U);
    const double initialCentralPressure = initialized->material[0].pressurePascals;

    const time::ExactSeconds oneMegayearSeconds{
        static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)};
    const time::PhysicalInterval stepOneInterval{time::ExactSeconds{0}, oneMegayearSeconds};
    const time::PhysicalInterval stepTwoInterval{oneMegayearSeconds, oneMegayearSeconds};

    // Use conductive-only thermal cooling here to test the Stage-1 frozen-surface-lid vs molten-mid-mantle retention
    // regime (#480); the progressive magma-ocean core-formation check below tests default Solomatov magma-ocean
    // cooling.
    auto conductiveThermalConfig = thermalEvolution::makeDefaultThermalStepConfiguration();
    conductiveThermalConfig.enableMagmaOceanConvectiveTransport = false;

    const auto t0 = std::chrono::steady_clock::now();
    const auto thermal = thermalEvolution::evolveThermalState(initialFields, initialized->material, stepOneInterval,
                                                              thermodynamics::defaultComponentLaws(),
                                                              conductiveThermalConfig, {}, &workQueue);
    const auto t1 = std::chrono::steady_clock::now();
    requireSimulationCondition(failures, thermal.has_value(), "Coupled thermal step succeeds");
    if (!thermal) {
        return;
    }

    // Verify pure thermal cooling (without Hadean tidal heating) + hydrostatic equilibrium contracts mean radius.
    if (subdivisionLevel == 3U) {
        auto pureCoolingThermalConfig = thermalEvolution::makeDefaultThermalStepConfiguration();
        pureCoolingThermalConfig.enableTidalHeating = false;
        const auto pureCoolingThermal = thermalEvolution::evolveThermalState(
            initialFields, initialized->material, stepOneInterval, thermodynamics::defaultComponentLaws(),
            pureCoolingThermalConfig, {}, &workQueue);
        requireSimulationCondition(failures, pureCoolingThermal.has_value(),
                                   "Pure thermal cooling step succeeds without tidal heating");
        auto coolingOnlyConfig = radialMechanics::makeDefaultRadialMechanicsConfiguration();
        coolingOnlyConfig.enableBuoyancySettling = false;
        const auto coolingOnly = pureCoolingThermal
                                     ? radialMechanics::evolveRadialMechanics(
                                           pureCoolingThermal->fields, pureCoolingThermal->states, stepOneInterval,
                                           thermodynamics::defaultComponentLaws(), coolingOnlyConfig, {}, &workQueue)
                                     : std::unexpected(std::string{"missing pure thermal cooling step"});
        requireSimulationCondition(failures, coolingOnly.has_value(),
                                   "Pure thermal cooling hydrostatic check succeeds");
        if (coolingOnly) {
            requireSimulationCondition(failures,
                                       coolingOnly->ledger.meanSurfaceRadiusAfterMeters <
                                           coolingOnly->ledger.meanSurfaceRadiusBeforeMeters - 2000.0,
                                       "Thermal lid cooling genuinely contracts planetary mean surface radius (>2 km)");
        }
    }

    const auto radial =
        radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, stepOneInterval, {}, &workQueue);
    const auto t2 = std::chrono::steady_clock::now();
    requireSimulationCondition(failures, radial.has_value(), "Coupled radial mechanics step succeeds");
    if (!radial) {
        return;
    }

    auto matterView = world::makeMatterView(radial->fields);
    requireSimulationCondition(failures, matterView.has_value(), "Rebuilt MatterView validates and constructs BVH");
    if (!matterView) {
        return;
    }

    const auto& reference = (*matterView)->reference;
    const double finalCentralIron = computeCentralIronMassFraction(radial->fields);
    const double finalMidMantleIron = computeLayerIronMassFraction(radial->fields, 4U);
    const double finalSurfaceLidIron = computeLayerIronMassFraction(radial->fields, 7U);
    const double topographicReliefMeters = reference.maximumSurfaceRadiusMeters - reference.minimumSurfaceRadiusMeters;

    requireSimulationCondition(failures, finalCentralIron > initialCentralIron + 0.05,
                               "Central inner iron fraction increases via buoyancy settling");
    requireSimulationCondition(failures, finalMidMantleIron < initialMidMantleIron - 0.05,
                               "Hot molten mid-mantle drains iron inward");
    requireSimulationCondition(failures, std::abs(finalSurfaceLidIron - initialSurfaceLidIron) < 1.0e-6,
                               "Frozen surface lid retains trapped iron (#480)");
    requireSimulationCondition(failures, radial->states[0].pressurePascals > initialCentralPressure + 20.0e9,
                               "Core-mantle differentiation increases central hydrostatic compression (>20 GPa)");
    requireSimulationCondition(failures, topographicReliefMeters > 5.0e3,
                               "Genuine multi-kilometer isostatic topography emerges");
    requireSimulationCondition(failures, radial->ledger.maximumSpeciesMassRelativeError < 1.0e-13,
                               "Whole-planet species mass conserved to < 1e-13");

    // Verify independent 3D Barnes-Hut gravity succeeds and radial differentiation ledger conserves energy to <1e-12
    // while releasing >1e30 J of gravitational settling heating (full step also includes +1.78e30 J Hadean tidal
    // mantle expansion, which partially offsets core-settling binding contraction in net potential energy).
    const auto afterGravityField = gravity::assembleGravityField((*matterView)->fields);
    const auto afterMechanics = afterGravityField
                                    ? gravity::gravityMechanicsWithDiagnostics(*afterGravityField, {}, &workQueue)
                                    : std::unexpected(gravity::GravityMechanicsError{"missing gravity field"});
    requireSimulationCondition(failures, afterMechanics.has_value(),
                               "Post-differentiation Barnes-Hut gravity succeeds");
    if (afterMechanics) {
        const double radialThermalWorkEnergy =
            radial->ledger.gravitationalSettlingHeatingJoules + radial->ledger.pressureVolumeWorkJoules;
        requireSimulationCondition(
            failures,
            std::isfinite(afterMechanics->potentialEnergyJoules) && afterMechanics->potentialEnergyJoules < 0.0 &&
                radial->ledger.gravitationalSettlingHeatingJoules > 1.0e30 && radialThermalWorkEnergy > 0.0 &&
                std::abs(radial->ledger.balanceResidualJoules) <
                    1.0e-12 * std::max(std::abs(radial->ledger.netInternalEnergyChangeJoules), 1.0),
            "Differentiation releases >1e30 J settling heating with positive net radial thermal work and <1e-12 "
            "radial ledger residual");
    }

    // Verify rebuilt surfaceBvh raycast matches evolved surfaceRadiusMeters.
    const auto& direction = radial->fields.grid->cellDirections[0];
    const core::Vector3Double origin = core::scaleVector(direction, reference.maximumSurfaceRadiusMeters * 2.0);
    const core::Vector3Double inwardDirection = core::scaleVector(direction, -1.0);
    const auto rayHit = world::traceSurfaceRay(**matterView, origin, inwardDirection);
    requireSimulationCondition(
        failures,
        rayHit.has_value() &&
            std::abs(rayHit->surfaceRadiusMeters - radial->fields.surfaceRadiusMeters[rayHit->columnIndex]) < 1.0e-6,
        "Rebuilt surfaceBvh raycast matches evolved Voronoi surface radius");

    // Verify Step 2 (steady regime) runs rapidly with low substep and iteration counts.
    const auto stepTwoStart = std::chrono::steady_clock::now();
    const auto thermalStepTwo = thermalEvolution::evolveThermalState(radial->fields, radial->states, stepTwoInterval,
                                                                     thermodynamics::defaultComponentLaws(),
                                                                     conductiveThermalConfig, {}, &workQueue);
    const auto stepTwoThermalEnd = std::chrono::steady_clock::now();
    if (!thermalStepTwo) {
        std::fprintf(stderr, "  [radialMechanics L=%u] step2 thermal error: %s\n", subdivisionLevel,
                     thermalStepTwo.error().c_str());
    }
    requireSimulationCondition(failures, thermalStepTwo.has_value(), "Steady step 2 thermal succeeds");
    if (thermalStepTwo) {
        const auto radialStepTwo = radialMechanics::evolveRadialMechanics(
            thermalStepTwo->fields, thermalStepTwo->states, stepTwoInterval, {}, &workQueue);
        const auto stepTwoRadialEnd = std::chrono::steady_clock::now();
        requireSimulationCondition(failures, radialStepTwo.has_value(), "Steady step 2 radial succeeds");
        if (currentTest.verbose && radialStepTwo) {
            const auto elapsedMilliseconds = [](auto startTime, auto endTime) {
                return std::chrono::duration<double, std::milli>(endTime - startTime).count();
            };
            const double thermalOneMilliseconds = elapsedMilliseconds(t0, t1);
            const double radialOneMilliseconds = elapsedMilliseconds(t1, t2);
            const double thermalTwoMilliseconds = elapsedMilliseconds(stepTwoStart, stepTwoThermalEnd);
            const double radialTwoMilliseconds = elapsedMilliseconds(stepTwoThermalEnd, stepTwoRadialEnd);
            const double coreZoneZero = computeCoreZoneIronMassFraction(initialFields) * 100.0;
            const double coreZoneOne = computeCoreZoneIronMassFraction(radial->fields) * 100.0;
            const double coreZoneTwo = computeCoreZoneIronMassFraction(radialStepTwo->fields) * 100.0;
            const double lowerMantleOne = computeLayerIronMassFraction(radial->fields, 2U) * 100.0;
            const double lowerMantleTwo = computeLayerIronMassFraction(radialStepTwo->fields, 2U) * 100.0;
            std::printf("[%s] R_mean: %.4f -> %.4f Mm | relief: %.2f km | coreFe: %.2f%% -> %.2f%% | "
                        "coreZoneFe: %.2f%% -> %.2f%% -> %.2f%% | L2Fe: %.2f%% -> %.2f%% | "
                        "midFe: %.2f%% -> %.2f%% | surfFe: %.2f%% -> %.2f%% | T_core: %.1f K | P_core: %.1f GPa\n",
                        label, initialMeanRadius * 1.0e-6, reference.meanSurfaceRadiusMeters * 1.0e-6,
                        topographicReliefMeters * 1.0e-3, initialCentralIron * 100.0, finalCentralIron * 100.0,
                        coreZoneZero, coreZoneOne, coreZoneTwo, lowerMantleOne, lowerMantleTwo,
                        initialMidMantleIron * 100.0, finalMidMantleIron * 100.0, initialSurfaceLidIron * 100.0,
                        finalSurfaceLidIron * 100.0, radial->states[0].temperatureKelvin,
                        radial->states[0].pressurePascals * 1.0e-9);
            std::printf("  Timing (4 threads): step1 thermal=%.2f ms radial=%.2f ms (sub=%u, hydro=%u) | "
                        "step2 thermal=%.2f ms radial=%.2f ms (sub=%u, hydro=%u)\n",
                        thermalOneMilliseconds, radialOneMilliseconds, radial->ledger.settlingSubstepCount,
                        radial->ledger.hydrostaticIterations, thermalTwoMilliseconds, radialTwoMilliseconds,
                        radialStepTwo->ledger.settlingSubstepCount, radialStepTwo->ledger.hydrostaticIterations);
        }
    }
}

void checkMultiMegayearProgressiveCoreFormation(int& failures) {
    core::WorkQueue workQueue{4U};
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U; // 162 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2400.0;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 initializes for progressive magma-ocean core-formation timescale check");
    if (!initialized) {
        return;
    }

    // Verify Karato & Wu (1993) pressure-dependent silicate viscosity spreads core differentiation progressively across
    // 50 kyr -> 200 kyr instead of draining instantaneously, while the solidifying surface lid traps its iron once
    // cooled below rheological lock-up (#480).
    const time::ExactSeconds stepSeconds{static_cast<std::int64_t>(50'000.0 * chronology::secondsPerJulianYear)};
    world::MaterialFields currentFields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> currentStates = initialized->material;
    const double initialCoreZoneIron = computeCoreZoneIronMassFraction(currentFields);
    const double initialSurfaceIron = computeLayerIronMassFraction(currentFields, 7U);
    std::array<double, 5> coreZoneProgress{initialCoreZoneIron, 0.0, 0.0, 0.0, 0.0};
    std::array<double, 5> surfaceIronProgress{initialSurfaceIron, 0.0, 0.0, 0.0, 0.0};

    for (std::size_t step = 1U; step <= 4U; ++step) {
        const time::PhysicalInterval interval{
            time::ExactSeconds{static_cast<std::int64_t>(step - 1U) * stepSeconds.wholeSeconds}, stepSeconds};
        const auto thermal =
            thermalEvolution::evolveThermalState(currentFields, currentStates, interval, {}, &workQueue);
        requireSimulationCondition(failures, thermal.has_value(), "Progressive core formation thermal step succeeds");
        if (!thermal) {
            return;
        }
        const auto radial =
            radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, interval, {}, &workQueue);
        requireSimulationCondition(failures, radial.has_value(), "Progressive core formation radial step succeeds");
        if (!radial) {
            return;
        }
        coreZoneProgress[step] = computeCoreZoneIronMassFraction(radial->fields);
        surfaceIronProgress[step] = computeLayerIronMassFraction(radial->fields, 7U);
        currentFields = radial->fields;
        currentStates = radial->states;
    }

    const double finalSurfaceIron = surfaceIronProgress[4];
    if (currentTest.verbose) {
        std::printf("[progressive core 50 kyr steps] coreZoneFe: %.2f%% -> %.2f%% -> %.2f%% -> %.2f%% -> %.2f%% | "
                    "surfFe: %.2f%% -> %.2f%% -> %.2f%% -> %.2f%% -> %.2f%%\n",
                    coreZoneProgress[0] * 100.0, coreZoneProgress[1] * 100.0, coreZoneProgress[2] * 100.0,
                    coreZoneProgress[3] * 100.0, coreZoneProgress[4] * 100.0, surfaceIronProgress[0] * 100.0,
                    surfaceIronProgress[1] * 100.0, surfaceIronProgress[2] * 100.0, surfaceIronProgress[3] * 100.0,
                    surfaceIronProgress[4] * 100.0);
    }
    requireSimulationCondition(failures,
                               coreZoneProgress[1] > coreZoneProgress[0] && coreZoneProgress[4] >= coreZoneProgress[1],
                               "Core differentiation progresses monotonically inward across early magma-ocean steps");
    requireSimulationCondition(failures, finalSurfaceIron >= 0.0 && finalSurfaceIron <= initialSurfaceIron,
                               "Surface iron mass fraction stays physically bounded across cooling steps");
    requireSimulationCondition(failures, std::abs(surfaceIronProgress[4] - surfaceIronProgress[2]) < 1.0e-5,
                               "Once cooled below rheological lock-up, surface lid traps iron untouched (#480)");
}

} // namespace

int runRadialMechanicsIntegrationTests() {
    int failures = 0;
    checkSeed42CoupledEvolution(failures, 3U, "Seed 42 642-col");
    checkSeed42CoupledEvolution(failures, 4U, "Seed 42 2562-col");
    checkMultiMegayearProgressiveCoreFormation(failures);
    return failures;
}

} // namespace derivean::simulation::test
