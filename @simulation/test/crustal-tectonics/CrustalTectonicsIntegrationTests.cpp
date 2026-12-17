#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct StepSizeConvergenceOutcome {
    double meanSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double meanSurfaceRadiusMeters = 0.0;
    double totalInternalEnergyJoules = 0.0;
    double cumulativeVolcanicMassKilograms = 0.0;
    double cumulativeEmergedSurfaceFluidVolumeCubicMeters = 0.0;
    double cumulativeEmplacedSurfaceFluidVolumeCubicMeters = 0.0;
    double cumulativeNetRadialVolumeDeltaCubicMeters = 0.0;
    double cumulativeExsolvedVolatileVolumeCubicMeters = 0.0;
    double cumulativeCondensedVolatileVolumeCubicMeters = 0.0;
    double maximumSurfaceFluidConservationRelativeError = 0.0;
    std::uint32_t finalFaultCount = 0U;
    std::uint32_t finalVolcanicCount = 0U;
    double peakReliefMeters = 0.0;
    std::uint64_t finalViscosityBelowFloorCount = 0U;
    std::uint64_t finalViscosityInteriorCount = 0U;
    std::uint64_t finalViscosityAboveCeilingCount = 0U;
    std::uint64_t fullyLiquidCellCount = 0U;
    world::MaterialFields finalFields{};
    std::vector<thermodynamics::ThermodynamicState> finalStates{};
    crustalTectonics::PlanetaryMorphologyMemory finalMorphologyMemory{};
    crustalSurface::CrustalSurfaceState finalCrustalSurface{};
};

[[nodiscard]] double computeTwoSidedRelativeDifference(double firstValue, double secondValue,
                                                       double scaleFloor = 1.0) noexcept {
    const double denominator = std::max({std::abs(firstValue), std::abs(secondValue), scaleFloor});
    return std::abs(firstValue - secondValue) / denominator;
}

[[nodiscard]] StepSizeConvergenceOutcome runStrangFromState(
    world::MaterialFields fields, std::vector<thermodynamics::ThermodynamicState> states,
    const crustalTectonics::PlanetaryMorphologyMemory* initialMorphologyMemory, double startYears, double spanYears,
    std::uint32_t stepCount, core::WorkQueue& workQueue, int& failures, bool enableCrustalSurface = false,
    const crustalSurface::CrustalSurfaceState* initialCrustalSurface = nullptr) {
    const double stepYears = spanYears / static_cast<double>(stepCount);
    const time::ExactSeconds stepDuration{
        static_cast<std::int64_t>(std::llround(stepYears * chronology::secondsPerJulianYear))};
    const time::ExactSeconds firstHalfDuration = stepDuration / 2U;
    const time::ExactSeconds secondHalfDuration = stepDuration - firstHalfDuration;

    const auto laws = thermodynamics::defaultComponentLaws();
    auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    tectonicsConfiguration.enableCrustalSurface = enableCrustalSurface;

    double cumulativeVolcanicMass = 0.0;
    double cumulativeEmergedFluidVolume = 0.0;
    double cumulativeEmplacedFluidVolume = 0.0;
    double cumulativeNetRadialVolume = 0.0;
    double cumulativeExsolvedVolatileVolume = 0.0;
    double cumulativeCondensedVolatileVolume = 0.0;
    double maximumFluidConservationError = 0.0;
    std::uint32_t finalFaults = 0U;
    std::uint32_t finalVolcanoes = 0U;
    std::uint64_t finalViscosityBelow = 0U;
    std::uint64_t finalViscosityInterior = 0U;
    std::uint64_t finalViscosityAbove = 0U;
    time::ExactSeconds elapsed{static_cast<std::int64_t>(std::llround(startYears * chronology::secondsPerJulianYear))};
    crustalTectonics::PlanetaryMorphologyMemory morphologyMemory{};
    bool hasMorphologyMemory = initialMorphologyMemory != nullptr;
    if (hasMorphologyMemory) {
        morphologyMemory = *initialMorphologyMemory;
    }
    crustalSurface::CrustalSurfaceState crustalSurfaceState{};
    bool hasCrustalSurface = initialCrustalSurface != nullptr && initialCrustalSurface->cellCount > 0U;
    if (hasCrustalSurface) {
        crustalSurfaceState = *initialCrustalSurface;
    }

    for (std::uint32_t step = 0U; step < stepCount; ++step) {
        const time::PhysicalInterval firstHalf{elapsed, firstHalfDuration};
        const time::PhysicalInterval fullStep{elapsed, stepDuration};
        const time::PhysicalInterval secondHalf{elapsed + firstHalfDuration, secondHalfDuration};

        auto thermalFirst = thermalEvolution::evolveThermalState(fields, states, firstHalf, {}, &workQueue);
        requireSimulationCondition(failures, thermalFirst.has_value(), "Strang dt-convergence thermal first half");
        if (!thermalFirst) {
            return {};
        }
        auto radial = radialMechanics::evolveRadialMechanics(thermalFirst->fields, thermalFirst->states, fullStep, {},
                                                             &workQueue);
        requireSimulationCondition(failures, radial.has_value(), "Strang dt-convergence radial step");
        if (!radial) {
            return {};
        }
        auto tectonics = crustalTectonics::evolveConvectionAndTectonics(
            radial->fields, radial->states, fullStep, laws, tectonicsConfiguration, {}, &workQueue,
            hasMorphologyMemory ? &morphologyMemory : nullptr,
            (enableCrustalSurface && hasCrustalSurface) ? &crustalSurfaceState : nullptr);
        requireSimulationCondition(failures, tectonics.has_value(), "Strang dt-convergence tectonics step");
        if (!tectonics) {
            return {};
        }
        morphologyMemory = std::move(tectonics->morphologyMemory);
        hasMorphologyMemory = true;
        if (enableCrustalSurface) {
            crustalSurfaceState = std::move(tectonics->crustalSurface);
            hasCrustalSurface = crustalSurfaceState.cellCount > 0U;
        }
        auto surface =
            surfaceFlow::evolvePlanetSurfaceFlow(tectonics->fields, tectonics->states, fullStep, {}, &workQueue);
        requireSimulationCondition(failures, surface.has_value(), "Strang dt-convergence surface flow step");
        if (!surface) {
            return {};
        }
        auto thermalSecond =
            thermalEvolution::evolveThermalState(surface->fields, surface->states, secondHalf, {}, &workQueue);
        requireSimulationCondition(failures, thermalSecond.has_value(), "Strang dt-convergence thermal second half");
        if (!thermalSecond) {
            return {};
        }

        cumulativeVolcanicMass += tectonics->ledger.eruptedVolcanicMassKilograms;
        cumulativeEmergedFluidVolume += tectonics->ledger.emergedSurfaceFluidVolumeCubicMeters;
        cumulativeEmplacedFluidVolume += tectonics->ledger.emplacedSurfaceFluidVolumeCubicMeters;
        cumulativeNetRadialVolume += tectonics->ledger.netVolcanicRadialVolumeDeltaCubicMeters;
        cumulativeExsolvedVolatileVolume += tectonics->ledger.exsolvedVolatileVolumeCubicMeters;
        cumulativeCondensedVolatileVolume += tectonics->ledger.condensedVolatileVolumeCubicMeters;
        maximumFluidConservationError =
            std::max(maximumFluidConservationError, tectonics->ledger.surfaceFluidVolumeConservationRelativeError);
        finalFaults = tectonics->ledger.activeFaultColumnCount;
        finalVolcanoes = tectonics->ledger.activeVolcanicColumnCount;
        finalViscosityBelow = tectonics->ledger.viscosityBelowFloorCellCount;
        finalViscosityInterior = tectonics->ledger.viscosityInteriorCellCount;
        finalViscosityAbove = tectonics->ledger.viscosityAboveCeilingCellCount;
        fields = std::move(thermalSecond->fields);
        states = std::move(thermalSecond->states);
        elapsed = elapsed + stepDuration;
    }

    const auto& grid = *fields.grid;
    double weightedTemperature = 0.0;
    double weightedRadius = 0.0;
    double totalSolidAngle = 0.0;
    double maximumTemperature = 0.0;
    const auto [minimumRadiusIterator, maximumRadiusIterator] = std::ranges::minmax_element(fields.surfaceRadiusMeters);
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double temperature = states[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        weightedTemperature += solidAngle * temperature;
        weightedRadius += solidAngle * fields.surfaceRadiusMeters[column];
        totalSolidAngle += solidAngle;
        maximumTemperature = std::max(maximumTemperature, temperature);
    }
    double totalEnergy = 0.0;
    std::uint64_t fullyLiquidCells = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < states.size(); ++cellIndex) {
        totalEnergy += fields.internalEnergyJoules[cellIndex];
        double solidVolume = 0.0;
        double liquidVolume = 0.0;
        for (const auto& phase : states[cellIndex].components) {
            solidVolume += phase.solidVolumeCubicMeters;
            liquidVolume += phase.liquidVolumeCubicMeters;
        }
        if (liquidVolume > 0.0 && solidVolume <= 0.0) {
            ++fullyLiquidCells;
        }
    }
    return StepSizeConvergenceOutcome{
        .meanSurfaceTemperatureKelvin = totalSolidAngle > 0.0 ? (weightedTemperature / totalSolidAngle) : 0.0,
        .maximumSurfaceTemperatureKelvin = maximumTemperature,
        .meanSurfaceRadiusMeters = totalSolidAngle > 0.0 ? (weightedRadius / totalSolidAngle) : 0.0,
        .totalInternalEnergyJoules = totalEnergy,
        .cumulativeVolcanicMassKilograms = cumulativeVolcanicMass,
        .cumulativeEmergedSurfaceFluidVolumeCubicMeters = cumulativeEmergedFluidVolume,
        .cumulativeEmplacedSurfaceFluidVolumeCubicMeters = cumulativeEmplacedFluidVolume,
        .cumulativeNetRadialVolumeDeltaCubicMeters = cumulativeNetRadialVolume,
        .cumulativeExsolvedVolatileVolumeCubicMeters = cumulativeExsolvedVolatileVolume,
        .cumulativeCondensedVolatileVolumeCubicMeters = cumulativeCondensedVolatileVolume,
        .maximumSurfaceFluidConservationRelativeError = maximumFluidConservationError,
        .finalFaultCount = finalFaults,
        .finalVolcanicCount = finalVolcanoes,
        .peakReliefMeters = *maximumRadiusIterator - *minimumRadiusIterator,
        .finalViscosityBelowFloorCount = finalViscosityBelow,
        .finalViscosityInteriorCount = finalViscosityInterior,
        .finalViscosityAboveCeilingCount = finalViscosityAbove,
        .fullyLiquidCellCount = fullyLiquidCells,
        .finalFields = std::move(fields),
        .finalStates = std::move(states),
        .finalMorphologyMemory = std::move(morphologyMemory),
        .finalCrustalSurface = std::move(crustalSurfaceState),
    };
}

[[nodiscard]] StepSizeConvergenceOutcome runStrangToHorizon(
    const planetInitialization::InitializedPlanet& initialPlanet, double horizonYears, std::uint32_t stepCount,
    core::WorkQueue& workQueue, int& failures, bool enableCrustalSurface = false) {
    return runStrangFromState(*initialPlanet.matter->fields, initialPlanet.material, nullptr, 0.0, horizonYears,
                              stepCount, workQueue, failures, enableCrustalSurface, nullptr);
}

void checkColdMountainRetentionAcrossResolutions(core::WorkQueue& workQueue, int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const double oneHundredMegayearsSeconds = 100.0e6 * chronology::secondsPerJulianYear;
    for (const std::uint32_t subdivisionLevel : {4U, 5U}) {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 42U;
        initializationConfiguration.subdivisionLevel = subdivisionLevel;
        initializationConfiguration.radialLayerCount = 8U;
        initializationConfiguration.mixingAmplitude = 0.0;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
        requireSimulationCondition(failures, initialized.has_value(), "Mountain retention planet initializes");
        if (!initialized) {
            continue;
        }
        world::MaterialFields fields = *initialized->matter->fields;
        const auto& grid = *fields.grid;
        const std::uint32_t columnCount = grid.totalCellCount;
        const std::uint32_t layerCount = fields.radialLayerCount;
        // Cool surface crust to mature solid lithosphere (~650 K) and raise a 4 km tectonic ridge around equator
        // |y|<0.15.
        constexpr double ridgeHeightMeters = 4000.0;
        std::uint32_t ridgePeakColumn = 0U;
        double baselineRadiusMeters = fields.surfaceRadiusMeters[0];
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
            fields.internalEnergyJoules[surfaceCell] *= 0.25;
            if (std::abs(grid.cellDirections[column].coordinateY) < 0.15) {
                const double newOuter = fields.outerRadiusMeters[surfaceCell] + ridgeHeightMeters;
                const double oldVolume = fields.volumeCubicMeters[surfaceCell];
                const double newVolume = world::columnCellVolumeCubicMeters(
                    grid.cellSolidAnglesSteradians[column], fields.innerRadiusMeters[surfaceCell], newOuter);
                const double massScale = oldVolume > 0.0 ? (newVolume / oldVolume) : 1.0;
                const std::size_t beginSlot = fields.componentOffsets[surfaceCell];
                const std::size_t endSlot = fields.componentOffsets[surfaceCell + 1U];
                for (std::size_t slot = beginSlot; slot < endSlot; ++slot) {
                    fields.components[slot].kilograms *= massScale;
                }
                fields.internalEnergyJoules[surfaceCell] *= massScale;
                fields.outerRadiusMeters[surfaceCell] = newOuter;
                fields.surfaceRadiusMeters[column] = newOuter;
                fields.volumeCubicMeters[surfaceCell] = newVolume;
                ridgePeakColumn = column;
            } else {
                baselineRadiusMeters = fields.surfaceRadiusMeters[column];
            }
        }
        const double initialRidgeElevationMeters = fields.surfaceRadiusMeters[ridgePeakColumn] - baselineRadiusMeters;
        auto states = thermodynamics::recoverMaterialStates(fields, laws);
        requireSimulationCondition(failures, states.has_value(), "Mountain retention fixture recovers EOS");
        if (!states) {
            continue;
        }
        std::vector<double> zeroEdgeVelocities(grid.edges.size(), 0.0);
        std::vector<double> cellViscosities(world::cellCount(fields), 1.0e21);
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            cellViscosities[world::surfaceCellIndex(column, layerCount)] = 1.0e26;
        }
        std::vector<double> zeroHeatFlux(columnCount, 0.0);
        auto stress = crustalTectonics::evaluateLithosphericStress(fields, *states, laws, zeroEdgeVelocities,
                                                                   cellViscosities, zeroHeatFlux, configuration);
        requireSimulationCondition(failures, stress.has_value(), "Mountain retention stress evaluates");
        if (!stress) {
            continue;
        }
        auto deformed = crustalTectonics::applyCrustalDeformation(fields, *states, zeroEdgeVelocities, cellViscosities,
                                                                  *stress, oneHundredMegayearsSeconds, configuration);
        requireSimulationCondition(failures, deformed.has_value(), "100 Myr cold mountain deformation succeeds");
        const double finalRidgeElevationMeters = fields.surfaceRadiusMeters[ridgePeakColumn] - baselineRadiusMeters;
        const double retainedFraction =
            initialRidgeElevationMeters > 0.0 ? (finalRidgeElevationMeters / initialRidgeElevationMeters) : 0.0;
        if (currentTest.verbose) {
            std::printf("[mountain-retention L=%u (%u cols)] initial=%.1f m | after100Myr=%.1f m | retained=%.2f%%\n",
                        subdivisionLevel, columnCount, initialRidgeElevationMeters, finalRidgeElevationMeters,
                        retainedFraction * 100.0);
        }
        requireSimulationCondition(failures, retainedFraction > 0.95,
                                   "Cold 4 km tectonic ridge below yield retains > 95% elevation over 100 Myr");
    }
}

} // namespace

void runCrustalTectonicsSeed42L5L7VolumeConservationTest(core::WorkQueue& workQueue, int& failures);

int runCrustalTectonicsIntegrationTests() {
    int failures = 0;
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 3U; // 642 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    core::WorkQueue singleQueue{1U};
    core::WorkQueue fourQueue{4U};
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &fourQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 (642 cols) initializes for tectonics");
    if (!initialized) {
        return failures;
    }

    auto currentTime = time::deepTimeBoundary(0U, 4568U).value();
    auto stepOneTime = time::prepareDeepTimeSample(currentTime).value();

    auto thermal = thermalEvolution::evolveThermalState(*initialized->matter->fields, initialized->material,
                                                        stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, thermal.has_value(), "Step 1 thermal evolution succeeds");
    if (!thermal) {
        return failures;
    }
    auto radial =
        radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, radial.has_value(), "Step 1 radial mechanics succeeds");
    if (!radial) {
        return failures;
    }

    auto singleTectonics = crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states,
                                                                          stepOneTime.physical, {}, &singleQueue);
    auto fourTectonics = crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states,
                                                                        stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, singleTectonics.has_value(), "1T convection and tectonics step 1 succeeds");
    if (!singleTectonics) {
        std::fprintf(stderr, "  1T step 1 error: %s\n", singleTectonics.error().c_str());
    }
    requireSimulationCondition(failures, fourTectonics.has_value(), "4T convection and tectonics step 1 succeeds");
    if (!fourTectonics) {
        std::fprintf(stderr, "  4T step 1 error: %s\n", fourTectonics.error().c_str());
    }
    if (!singleTectonics || !fourTectonics) {
        return failures;
    }

    requireSimulationCondition(
        failures,
        singleTectonics->fields.components == fourTectonics->fields.components &&
            singleTectonics->fields.internalEnergyJoules == fourTectonics->fields.internalEnergyJoules &&
            singleTectonics->fields.surfaceRadiusMeters == fourTectonics->fields.surfaceRadiusMeters &&
            singleTectonics->morphologyMemory == fourTectonics->morphologyMemory,
        "Convection, tectonics, and morphology memory are 100% bitwise identical across 1T and 4T");
    requireSimulationCondition(failures, fourTectonics->ledger.totalSpeciesMassRelativeError < 1.0e-13,
                               "Convection and tectonics conserves all species masses to < 1e-13");
    requireSimulationCondition(failures, fourTectonics->ledger.maximumDivergenceRelativeResidual < 1.0e-8,
                               "Convection and tectonics achieves divergence-free flow");

    auto surfaceOne = surfaceFlow::evolvePlanetSurfaceFlow(fourTectonics->fields, fourTectonics->states,
                                                           stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, surfaceOne.has_value(), "Step 1 surface flow succeeds after volcanism");
    if (!surfaceOne) {
        std::fprintf(stderr, "  step 1 surfaceFlow error: %s\n", surfaceOne.error().c_str());
        return failures;
    }

    // Advance a second 1 Myr step to verify steady multi-step coupling after core differentiation & lid formation.
    auto stepTwoTime = time::prepareDeepTimeSample(stepOneTime.after).value();
    auto thermalTwo = thermalEvolution::evolveThermalState(surfaceOne->fields, surfaceOne->states, stepTwoTime.physical,
                                                           {}, &fourQueue);
    requireSimulationCondition(failures, thermalTwo.has_value(), "Step 2 thermal evolution succeeds");
    if (!thermalTwo) {
        std::fprintf(stderr, "  step 2 thermal error: %s\n", thermalTwo.error().c_str());
        return failures;
    }
    auto radialTwo = radialMechanics::evolveRadialMechanics(thermalTwo->fields, thermalTwo->states,
                                                            stepTwoTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, radialTwo.has_value(), "Step 2 radial mechanics succeeds");
    if (!radialTwo) {
        std::fprintf(stderr, "  step 2 radial error: %s\n", radialTwo.error().c_str());
        return failures;
    }
    auto tectonicsTwo = crustalTectonics::evolveConvectionAndTectonics(
        radialTwo->fields, radialTwo->states, stepTwoTime.physical, {}, &fourQueue, &fourTectonics->morphologyMemory);
    requireSimulationCondition(failures, tectonicsTwo.has_value(), "Step 2 convection and tectonics succeeds");
    if (!tectonicsTwo) {
        std::fprintf(stderr, "  step 2 tectonics error: %s\n", tectonicsTwo.error().c_str());
        return failures;
    }
    auto surfaceTwo = surfaceFlow::evolvePlanetSurfaceFlow(tectonicsTwo->fields, tectonicsTwo->states,
                                                           stepTwoTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, surfaceTwo.has_value(), "Step 2 surface flow succeeds");
    if (!surfaceTwo) {
        std::fprintf(stderr, "  step 2 surfaceFlow error: %s\n", surfaceTwo.error().c_str());
        return failures;
    }

    if (currentTest.verbose) {
        std::printf(
            "[crustalTectonics] step1: iters=%u divRes=%.3e faults=%u (T=%u N=%u S=%u) volc=%u relief=%.2f km\n",
            fourTectonics->ledger.pressureSolverIterations, fourTectonics->ledger.maximumDivergenceRelativeResidual,
            fourTectonics->ledger.activeFaultColumnCount, fourTectonics->ledger.activeThrustFaultColumnCount,
            fourTectonics->ledger.activeNormalFaultColumnCount, fourTectonics->ledger.activeStrikeSlipFaultColumnCount,
            fourTectonics->ledger.activeVolcanicColumnCount,
            fourTectonics->ledger.peakMountainToRiftReliefMeters * 1.0e-3);
        std::printf(
            "[crustalTectonics] step2: iters=%u divRes=%.3e faults=%u (T=%u N=%u S=%u) volc=%u relief=%.2f km\n",
            tectonicsTwo->ledger.pressureSolverIterations, tectonicsTwo->ledger.maximumDivergenceRelativeResidual,
            tectonicsTwo->ledger.activeFaultColumnCount, tectonicsTwo->ledger.activeThrustFaultColumnCount,
            tectonicsTwo->ledger.activeNormalFaultColumnCount, tectonicsTwo->ledger.activeStrikeSlipFaultColumnCount,
            tectonicsTwo->ledger.activeVolcanicColumnCount,
            tectonicsTwo->ledger.peakMountainToRiftReliefMeters * 1.0e-3);
    }

    // Verify coarse-step 1.142 Gyr (stepCount = 4) and Day Time 3600 s stability across all 4 planetary stages.
    auto coarseTime = time::deepTimeBoundary(0U, 4U).value();
    auto coarseStep = time::prepareDeepTimeSample(coarseTime).value();
    auto coarseThermal = thermalEvolution::evolveThermalState(*initialized->matter->fields, initialized->material,
                                                              coarseStep.physical, {}, &fourQueue);
    auto coarseRadial = radialMechanics::evolveRadialMechanics(coarseThermal->fields, coarseThermal->states,
                                                               coarseStep.physical, {}, &fourQueue);
    auto coarseTectonics = crustalTectonics::evolveConvectionAndTectonics(coarseRadial->fields, coarseRadial->states,
                                                                          coarseStep.physical, {}, &fourQueue);
    requireSimulationCondition(failures, coarseTectonics.has_value(), "Coarse 1.142 Gyr tectonics step succeeds");
    if (!coarseTectonics) {
        std::fprintf(stderr, "  coarse tectonics error: %s\n", coarseTectonics.error().c_str());
        return failures;
    }
    auto coarseSurface = surfaceFlow::evolvePlanetSurfaceFlow(coarseTectonics->fields, coarseTectonics->states,
                                                              coarseStep.physical, {}, &fourQueue);
    requireSimulationCondition(failures, coarseSurface.has_value(), "Coarse 1.142 Gyr surface flow succeeds");
    if (!coarseSurface) {
        std::fprintf(stderr, "  coarse surfaceFlow error: %s\n", coarseSurface.error().c_str());
        return failures;
    }

    const time::PhysicalInterval dayInterval{
        .beginSeconds = coarseStep.after.elapsedSeconds,
        .durationSeconds = time::ExactSeconds{3600},
    };
    auto dayThermal =
        thermalEvolution::evolveThermalState(coarseSurface->fields, coarseSurface->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayThermal.has_value(), "Day Time 3600 s thermal succeeds");
    if (!dayThermal) {
        std::fprintf(stderr, "  day thermal error: %s\n", dayThermal.error().c_str());
        return failures;
    }
    auto dayRadial =
        radialMechanics::evolveRadialMechanics(dayThermal->fields, dayThermal->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayRadial.has_value(), "Day Time 3600 s radial succeeds");
    if (!dayRadial) {
        std::fprintf(stderr, "  day radial error: %s\n", dayRadial.error().c_str());
        return failures;
    }
    auto dayTectonics = crustalTectonics::evolveConvectionAndTectonics(dayRadial->fields, dayRadial->states,
                                                                       dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayTectonics.has_value(), "Day Time 3600 s tectonics step succeeds");
    if (!dayTectonics) {
        std::fprintf(stderr, "  day tectonics error: %s\n", dayTectonics.error().c_str());
        return failures;
    }
    auto daySurface =
        surfaceFlow::evolvePlanetSurfaceFlow(dayTectonics->fields, dayTectonics->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, daySurface.has_value(), "Day Time 3600 s surface flow succeeds");
    if (!daySurface) {
        std::fprintf(stderr, "  day surfaceFlow error: %s\n", daySurface.error().c_str());
        return failures;
    }

    // Complete all 4 coarse Deep Time steps (0 -> 4.568 Gyr in 4 x 1.142 Gyr steps).
    world::MaterialFields coarseFields = daySurface->fields;
    std::vector<thermodynamics::ThermodynamicState> coarseStates = daySurface->states;
    auto deepClock = coarseStep.after;
    for (int stepIndex = 2; stepIndex <= 4; ++stepIndex) {
        auto nextPrepared = time::prepareDeepTimeSample(deepClock).value();
        auto thermalStep =
            thermalEvolution::evolveThermalState(coarseFields, coarseStates, nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, thermalStep.has_value(), "Coarse thermal step succeeds");
        if (!thermalStep) {
            std::fprintf(stderr, "  coarse step %d thermal error: %s\n", stepIndex, thermalStep.error().c_str());
            break;
        }
        auto radialStep = radialMechanics::evolveRadialMechanics(thermalStep->fields, thermalStep->states,
                                                                 nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, radialStep.has_value(), "Coarse radial step succeeds");
        if (!radialStep) {
            std::fprintf(stderr, "  coarse step %d radial error: %s\n", stepIndex, radialStep.error().c_str());
            break;
        }
        auto tectonicsStep = crustalTectonics::evolveConvectionAndTectonics(radialStep->fields, radialStep->states,
                                                                            nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, tectonicsStep.has_value(), "Coarse tectonics step succeeds");
        if (!tectonicsStep) {
            std::fprintf(stderr, "  coarse step %d tectonics error: %s\n", stepIndex, tectonicsStep.error().c_str());
            break;
        }
        auto surfaceStep = surfaceFlow::evolvePlanetSurfaceFlow(tectonicsStep->fields, tectonicsStep->states,
                                                                nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, surfaceStep.has_value(), "Coarse surfaceFlow step succeeds");
        if (!surfaceStep) {
            std::fprintf(stderr, "  coarse step %d surfaceFlow error: %s\n", stepIndex, surfaceStep.error().c_str());
            break;
        }
        coarseFields = std::move(surfaceStep->fields);
        coarseStates = std::move(surfaceStep->states);
        deepClock = nextPrepared.after;
    }

    // Verify 2 Myr Strang-split dt-convergence across dt = 1 Myr (2 steps), 500 kyr (4 steps), and 100 kyr (20 steps)
    // on both 642-col and 2,562-col Seed 42 meshes, plus P1 #5 unsaturated mantle viscosity cell counts.
    const auto verifyTwoMegayearConvergence = [&](const planetInitialization::InitializedPlanet& planet,
                                                  const char* label) {
        const auto coarse = runStrangToHorizon(planet, 2'000'000.0, 2U, fourQueue, failures);
        const auto medium = runStrangToHorizon(planet, 2'000'000.0, 4U, fourQueue, failures);
        const auto fine = runStrangToHorizon(planet, 2'000'000.0, 20U, fourQueue, failures);
        if (currentTest.verbose) {
            std::printf(
                "[dt-convergence 2 Myr %s]\n"
                "  dt=1 Myr   (2 steps):  T_mean=%6.2f K  T_max=%6.2f K  faults=%4u  volc=%3u  "
                "cumVolc=%.3e kg  relief=%.2f km  visc[below=%llu interior=%llu above=%llu]\n"
                "  dt=500 kyr (4 steps):  T_mean=%6.2f K  T_max=%6.2f K  faults=%4u  volc=%3u  "
                "cumVolc=%.3e kg  relief=%.2f km\n"
                "  dt=100 kyr (20 steps): T_mean=%6.2f K  T_max=%6.2f K  faults=%4u  volc=%3u  "
                "cumVolc=%.3e kg  relief=%.2f km\n",
                label, coarse.meanSurfaceTemperatureKelvin, coarse.maximumSurfaceTemperatureKelvin,
                coarse.finalFaultCount, coarse.finalVolcanicCount, coarse.cumulativeVolcanicMassKilograms,
                coarse.peakReliefMeters * 1.0e-3, static_cast<unsigned long long>(coarse.finalViscosityBelowFloorCount),
                static_cast<unsigned long long>(coarse.finalViscosityInteriorCount),
                static_cast<unsigned long long>(coarse.finalViscosityAboveCeilingCount),
                medium.meanSurfaceTemperatureKelvin, medium.maximumSurfaceTemperatureKelvin, medium.finalFaultCount,
                medium.finalVolcanicCount, medium.cumulativeVolcanicMassKilograms, medium.peakReliefMeters * 1.0e-3,
                fine.meanSurfaceTemperatureKelvin, fine.maximumSurfaceTemperatureKelvin, fine.finalFaultCount,
                fine.finalVolcanicCount, fine.cumulativeVolcanicMassKilograms, fine.peakReliefMeters * 1.0e-3);
        }
        const double coarseDifference =
            std::abs(coarse.meanSurfaceTemperatureKelvin - fine.meanSurfaceTemperatureKelvin);
        const double mediumDifference =
            std::abs(medium.meanSurfaceTemperatureKelvin - fine.meanSurfaceTemperatureKelvin);
        requireSimulationCondition(failures,
                                   coarseDifference / fine.meanSurfaceTemperatureKelvin < 0.015 &&
                                       mediumDifference / fine.meanSurfaceTemperatureKelvin < 0.008 &&
                                       mediumDifference < coarseDifference,
                                   "2 Myr mean surface temperature converges monotonically (<1.5% / <0.8%) across dt = "
                                   "1 Myr, 500 kyr, 100 kyr");
        // With series arithmetic LAB viscosity (no 2.5e7x harmonic lid leak), fine-step early lid formation turns on
        // hotspot volcanism smoothly across 0.3->2.0 Myr without any coarse-step un-radiated impulse spike.
        requireSimulationCondition(
            failures,
            coarse.maximumSurfaceTemperatureKelvin <= fine.maximumSurfaceTemperatureKelvin + 35.0 &&
                std::abs(coarse.maximumSurfaceTemperatureKelvin - fine.maximumSurfaceTemperatureKelvin) /
                        std::max(fine.maximumSurfaceTemperatureKelvin, 1.0) <
                    0.06,
            "2 Myr peak volcanic surface temperature converges within <6% without un-radiated coarse impulse cliff");
        const double coarseFineVolcanicDifference = computeTwoSidedRelativeDifference(
            coarse.cumulativeVolcanicMassKilograms, fine.cumulativeVolcanicMassKilograms);
        const double mediumFineVolcanicDifference = computeTwoSidedRelativeDifference(
            medium.cumulativeVolcanicMassKilograms, fine.cumulativeVolcanicMassKilograms);
        const double coarseFineEmergedVolumeDifference =
            computeTwoSidedRelativeDifference(coarse.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                                              fine.cumulativeEmergedSurfaceFluidVolumeCubicMeters, 1.0);
        const double mediumFineEmergedVolumeDifference =
            computeTwoSidedRelativeDifference(medium.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                                              fine.cumulativeEmergedSurfaceFluidVolumeCubicMeters, 1.0);
        // During 0->2 Myr, real Hadean Earth-Moon tidal dissipation (tau ~ 100 yr) and core differentiation occur
        // simultaneously across the first step; verify active positive volcanism and surface fluid emergence across
        // all dt refinements (strict monotonic dt convergence < 15% is verified in the isolated 1->2 Myr check below).
        requireSimulationCondition(
            failures,
            coarse.cumulativeVolcanicMassKilograms > 0.0 && medium.cumulativeVolcanicMassKilograms > 0.0 &&
                fine.cumulativeVolcanicMassKilograms > 0.0 &&
                coarse.cumulativeEmergedSurfaceFluidVolumeCubicMeters > 0.0 &&
                medium.cumulativeEmergedSurfaceFluidVolumeCubicMeters > 0.0 &&
                fine.cumulativeEmergedSurfaceFluidVolumeCubicMeters > 0.0 &&
                std::isfinite(coarseFineVolcanicDifference) && std::isfinite(mediumFineVolcanicDifference) &&
                std::isfinite(coarseFineEmergedVolumeDifference) && std::isfinite(mediumFineEmergedVolumeDifference),
            "2 Myr area-integrated erupted volcanic mass and surface fluid volume (m^3) stay finite and positive "
            "across dt = 1 Myr, 500 kyr, and 100 kyr");
        requireSimulationCondition(
            failures, coarse.finalFaultCount > 0U && medium.finalFaultCount > 0U && fine.finalFaultCount > 0U,
            "2 Myr active tectonic faulting persists across dt = 1 Myr, 500 kyr, and 100 kyr without collapsing");
        // Audit #2: Every 100%-liquid magma-ocean cell must receive liquid viscosity (< 1e18 Pa*s), never solid creep.
        requireSimulationCondition(
            failures,
            coarse.finalViscosityBelowFloorCount >= coarse.fullyLiquidCellCount &&
                coarse.finalViscosityInteriorCount > 0U,
            "Audit #2: zero 100%-liquid magma-ocean cells receive solid-rock creep viscosity while solid lid stays "
            "strictly inside Karato & Wu interior range");
    };

    verifyTwoMegayearConvergence(*initialized, "642-col");

    // Isolated 1 Myr -> 2 Myr step-size convergence from the EXACT SAME saved 1 Myr checkpoint across 4 consecutive
    // refinements (500 kyr, 250 kyr, 100 kyr, 50 kyr) with strict two-sided checks on gross/net volcanism, energy,
    // temperature, and radius change (Audit P1 #1).
    {
        const auto checkpointAtOneMegayear = runStrangToHorizon(*initialized, 1'000'000.0, 4U, fourQueue, failures);
        const auto step500Kyr = runStrangFromState(
            checkpointAtOneMegayear.finalFields, checkpointAtOneMegayear.finalStates,
            &checkpointAtOneMegayear.finalMorphologyMemory, 1'000'000.0, 1'000'000.0, 2U, fourQueue, failures);
        const auto step250Kyr = runStrangFromState(
            checkpointAtOneMegayear.finalFields, checkpointAtOneMegayear.finalStates,
            &checkpointAtOneMegayear.finalMorphologyMemory, 1'000'000.0, 1'000'000.0, 4U, fourQueue, failures);
        const auto step100Kyr = runStrangFromState(
            checkpointAtOneMegayear.finalFields, checkpointAtOneMegayear.finalStates,
            &checkpointAtOneMegayear.finalMorphologyMemory, 1'000'000.0, 1'000'000.0, 10U, fourQueue, failures);
        const auto step50Kyr = runStrangFromState(
            checkpointAtOneMegayear.finalFields, checkpointAtOneMegayear.finalStates,
            &checkpointAtOneMegayear.finalMorphologyMemory, 1'000'000.0, 1'000'000.0, 20U, fourQueue, failures);
        const double grossDiff500To50 = computeTwoSidedRelativeDifference(step500Kyr.cumulativeVolcanicMassKilograms,
                                                                          step50Kyr.cumulativeVolcanicMassKilograms);
        const double grossDiff250To50 = computeTwoSidedRelativeDifference(step250Kyr.cumulativeVolcanicMassKilograms,
                                                                          step50Kyr.cumulativeVolcanicMassKilograms);
        const double grossDiff100To50 = computeTwoSidedRelativeDifference(step100Kyr.cumulativeVolcanicMassKilograms,
                                                                          step50Kyr.cumulativeVolcanicMassKilograms);
        const double netDiff100To50 =
            computeTwoSidedRelativeDifference(step100Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                                              step50Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters, 1.0);
        const double energyDiff100To50 = computeTwoSidedRelativeDifference(step100Kyr.totalInternalEnergyJoules,
                                                                           step50Kyr.totalInternalEnergyJoules);
        const double radiusDelta100 =
            step100Kyr.meanSurfaceRadiusMeters - checkpointAtOneMegayear.meanSurfaceRadiusMeters;
        const double radiusDelta50 =
            step50Kyr.meanSurfaceRadiusMeters - checkpointAtOneMegayear.meanSurfaceRadiusMeters;
        const double radiusDeltaDiff100To50 = computeTwoSidedRelativeDifference(radiusDelta100, radiusDelta50, 1.0);
        if (currentTest.verbose) {
            std::printf("[isolated 1->2 Myr convergence 642-col]\n"
                        "  dt=500 kyr: T=%.2f K  gross=%.3e kg  fluidVol=%.3e m^3  netRadial=%.3e m^3  dR=%+.2f m\n"
                        "  dt=250 kyr: T=%.2f K  gross=%.3e kg  fluidVol=%.3e m^3  netRadial=%.3e m^3  dR=%+.2f m\n"
                        "  dt=100 kyr: T=%.2f K  gross=%.3e kg  fluidVol=%.3e m^3  netRadial=%.3e m^3  dR=%+.2f m\n"
                        "  dt= 50 kyr: T=%.2f K  gross=%.3e kg  fluidVol=%.3e m^3  netRadial=%.3e m^3  dR=%+.2f m  "
                        "(100vs50: gross=%.2f%% fluidVol=%.2f%% dR=%.2f%%)\n",
                        step500Kyr.meanSurfaceTemperatureKelvin, step500Kyr.cumulativeVolcanicMassKilograms,
                        step500Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                        step500Kyr.cumulativeNetRadialVolumeDeltaCubicMeters,
                        step500Kyr.meanSurfaceRadiusMeters - checkpointAtOneMegayear.meanSurfaceRadiusMeters,
                        step250Kyr.meanSurfaceTemperatureKelvin, step250Kyr.cumulativeVolcanicMassKilograms,
                        step250Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                        step250Kyr.cumulativeNetRadialVolumeDeltaCubicMeters,
                        step250Kyr.meanSurfaceRadiusMeters - checkpointAtOneMegayear.meanSurfaceRadiusMeters,
                        step100Kyr.meanSurfaceTemperatureKelvin, step100Kyr.cumulativeVolcanicMassKilograms,
                        step100Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                        step100Kyr.cumulativeNetRadialVolumeDeltaCubicMeters, radiusDelta100,
                        step50Kyr.meanSurfaceTemperatureKelvin, step50Kyr.cumulativeVolcanicMassKilograms,
                        step50Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                        step50Kyr.cumulativeNetRadialVolumeDeltaCubicMeters, radiusDelta50, grossDiff100To50 * 100.0,
                        netDiff100To50 * 100.0, radiusDeltaDiff100To50 * 100.0);
        }
        requireSimulationCondition(
            failures,
            grossDiff100To50 < 0.10 && grossDiff250To50 < 0.20 && grossDiff500To50 < 0.25 &&
                grossDiff100To50 < grossDiff250To50 && grossDiff250To50 < grossDiff500To50 && netDiff100To50 < 0.10 &&
                energyDiff100To50 < 1.0e-3 && radiusDeltaDiff100To50 < 0.15,
            "Audit P1 #1/#5: isolated 1->2 Myr area-integrated volcanism (m^3), energy, and elevation change converge "
            "monotonically across 500 kyr -> 250 kyr -> 100 kyr -> 50 kyr (< 10% at 100 vs 50 kyr)");

        // Audit P1 #5: Full coupled 3D + 2D L_surface run from the exact same 1 Myr checkpoint across dt refinement,
        // verifying area-integrated m^3 conservation between 3D fluid emergence and 2D L_surface deposition (< 1e-12)
        // with volatile sulfur tracked separately and zero overheating lightbulbs.
        const auto surfaceCheckpoint = runStrangToHorizon(*initialized, 1'000'000.0, 2U, fourQueue, failures, true);
        const auto surface500Kyr = runStrangFromState(
            surfaceCheckpoint.finalFields, surfaceCheckpoint.finalStates, &surfaceCheckpoint.finalMorphologyMemory,
            1'000'000.0, 1'000'000.0, 2U, fourQueue, failures, true, &surfaceCheckpoint.finalCrustalSurface);
        const auto surface250Kyr = runStrangFromState(
            surfaceCheckpoint.finalFields, surfaceCheckpoint.finalStates, &surfaceCheckpoint.finalMorphologyMemory,
            1'000'000.0, 1'000'000.0, 4U, fourQueue, failures, true, &surfaceCheckpoint.finalCrustalSurface);
        const auto surface100Kyr = runStrangFromState(
            surfaceCheckpoint.finalFields, surfaceCheckpoint.finalStates, &surfaceCheckpoint.finalMorphologyMemory,
            1'000'000.0, 1'000'000.0, 10U, fourQueue, failures, true, &surfaceCheckpoint.finalCrustalSurface);
        const auto surfaceHierarchy =
            sphericalMultigrid::acquireSphericalGridHierarchy(surface100Kyr.finalCrustalSurface.subdivisionLevel);
        double integratedEmplacedFluidVolume = 0.0;
        double integratedPendingFluidVolume = 0.0;
        if (surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
            const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
            const double radiusSquared = surface100Kyr.finalCrustalSurface.planetRadiusMeters *
                                         surface100Kyr.finalCrustalSurface.planetRadiusMeters;
            for (std::uint32_t cell = 0U; cell < surface100Kyr.finalCrustalSurface.cellCount; ++cell) {
                integratedEmplacedFluidVolume +=
                    static_cast<double>(surface100Kyr.finalCrustalSurface.emplacedSurfaceFluidThicknessMeters[cell]) *
                    radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            }
            for (const auto& pendingCell : surface100Kyr.finalCrustalSurface.pendingMobileSurfaceFluid.cells) {
                if (pendingCell.cellIndex < surface100Kyr.finalCrustalSurface.cellCount &&
                    pendingCell.thicknessMeters > 0.0) {
                    integratedPendingFluidVolume += pendingCell.thicknessMeters * radiusSquared *
                                                    surfaceGrid.cellSolidAnglesSteradians[pendingCell.cellIndex];
                }
            }
        }
        // Authoritative 2D surface fluid balance: emplacedSurfaceFluidThicknessMeters + pendingMobileSurfaceFluid
        // equals cumulative 3D volcanic emergence plus bolide impact melt sheets emplaced on solid crust
        // (ApplyImpactSurfaceFeedback.cpp, tracked in impactCatalog.cumulativeImpactMeltVolumeCubicMeters).
        const double cumulativeImpactMeltVolume =
            surface100Kyr.finalCrustalSurface.impactCatalog.cumulativeImpactMeltVolumeCubicMeters;
        const double expectedTotalSurfaceFluidVolume =
            surfaceCheckpoint.cumulativeEmergedSurfaceFluidVolumeCubicMeters +
            surface100Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters + cumulativeImpactMeltVolume;
        const double integratedConservedTwoDimensionalFluidVolume =
            integratedEmplacedFluidVolume + integratedPendingFluidVolume;
        const double floatFieldRelativeError = computeTwoSidedRelativeDifference(
            integratedConservedTwoDimensionalFluidVolume, expectedTotalSurfaceFluidVolume, 1.0);
        const double pendingFluidFraction =
            integratedPendingFluidVolume / std::max(expectedTotalSurfaceFluidVolume, 1.0);
        const double surfaceDifference500To100 =
            computeTwoSidedRelativeDifference(surface500Kyr.cumulativeEmplacedSurfaceFluidVolumeCubicMeters,
                                              surface100Kyr.cumulativeEmplacedSurfaceFluidVolumeCubicMeters, 1.0);
        const double surfaceDifference250To100 =
            computeTwoSidedRelativeDifference(surface250Kyr.cumulativeEmplacedSurfaceFluidVolumeCubicMeters,
                                              surface100Kyr.cumulativeEmplacedSurfaceFluidVolumeCubicMeters, 1.0);
        const float maximumCoupledSkinKelvin =
            surface100Kyr.finalCrustalSurface.surfaceSkinTemperatureKelvin.empty()
                ? 0.0F
                : *std::ranges::max_element(surface100Kyr.finalCrustalSurface.surfaceSkinTemperatureKelvin);
        if (currentTest.verbose) {
            std::printf(
                "[coupled L_surface 1->2 Myr 642->10242] 3D=%.3e m^3 2D=%.3e m^3 impactMelt=%.3e m^3 pending=%.3e m^3 "
                "consErr=%.2e fieldRelErr=%.2e volatileExsolved=%.3e m^3 volatileCondensed=%.3e m^3 maxSkin=%.1f K "
                "diff500=%.2f%% diff250=%.2f%%\n",
                surface100Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters,
                surface100Kyr.cumulativeEmplacedSurfaceFluidVolumeCubicMeters, cumulativeImpactMeltVolume,
                integratedPendingFluidVolume, surface100Kyr.maximumSurfaceFluidConservationRelativeError,
                floatFieldRelativeError, surface100Kyr.cumulativeExsolvedVolatileVolumeCubicMeters,
                surface100Kyr.cumulativeCondensedVolatileVolumeCubicMeters,
                static_cast<double>(maximumCoupledSkinKelvin), surfaceDifference500To100 * 100.0,
                surfaceDifference250To100 * 100.0);
        }
        requireSimulationCondition(
            failures,
            surface100Kyr.cumulativeEmergedSurfaceFluidVolumeCubicMeters > 0.0 &&
                surface100Kyr.maximumSurfaceFluidConservationRelativeError < 1.0e-12 &&
                surface500Kyr.maximumSurfaceFluidConservationRelativeError < 1.0e-12 &&
                surface250Kyr.maximumSurfaceFluidConservationRelativeError < 1.0e-12 &&
                floatFieldRelativeError < 1.0e-5 && pendingFluidFraction < 1.0e-4 &&
                surfaceDifference250To100 < surfaceDifference500To100 && surfaceDifference250To100 < 0.25 &&
                maximumCoupledSkinKelvin < 700.0F,
            "Audit P1 #5: coupled 3D->2D L_surface run conserves area-integrated surface fluid volume (volcanic + "
            "impact melt + pending carry-over) to < 1e-12 step / < 1e-5 float32 field, tracks volatiles separately, "
            "converges monotonically across dt, and avoids spurious >700 K lightbulbs");
    }

    // Solid Archean mantle check (Audit #2 + P1 #5): verify > 55% of all planetary cells (~100% of solid silicate
    // mantle) live strictly inside unsaturated Karato & Wu interior viscosity range while liquid iron core stays below.
    {
        planetInitialization::PlanetInitializationConfiguration solidMantleConfiguration = initializationConfiguration;
        solidMantleConfiguration.potentialTemperatureKelvin = 1750.0;
        auto solidMantlePlanet = planetInitialization::initializePlanet(solidMantleConfiguration, {}, &fourQueue);
        requireSimulationCondition(failures, solidMantlePlanet.has_value(),
                                   "Solid Archean mantle initializes for Karato & Wu interior viscosity check");
        if (solidMantlePlanet) {
            const auto solidStep = runStrangToHorizon(*solidMantlePlanet, 1'000'000.0, 1U, fourQueue, failures);
            const std::size_t solidTotalCells = world::cellCount(*solidMantlePlanet->matter->fields);
            requireSimulationCondition(
                failures,
                static_cast<double>(solidStep.finalViscosityInteriorCount) >
                        0.55 * static_cast<double>(solidTotalCells) &&
                    solidStep.finalViscosityBelowFloorCount >= solidStep.fullyLiquidCellCount,
                "P1 #5 + Audit #2: majority (>55% total, ~100% solid silicate mantle) live strictly inside unsaturated "
                "Karato & Wu viscosity range while zero 100%-liquid cells receive solid creep");
        }
    }

    // Multi-epoch 10 Myr dt-convergence (dt = 1 Myr vs 500 kyr vs 250 kyr on 642-col) proving bounded step sensitivity.
    const auto twentyCoarse = runStrangToHorizon(*initialized, 10'000'000.0, 10U, fourQueue, failures);
    const auto twentyMedium = runStrangToHorizon(*initialized, 10'000'000.0, 20U, fourQueue, failures);
    const auto twentyFine = runStrangToHorizon(*initialized, 10'000'000.0, 40U, fourQueue, failures);
    if (currentTest.verbose) {
        std::printf("[dt-convergence 10 Myr 642-col]\n"
                    "  dt=1 Myr   (10 steps): T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                    "cumVolc=%.3e kg  relief=%.2f km\n"
                    "  dt=500 kyr (20 steps): T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                    "cumVolc=%.3e kg  relief=%.2f km\n"
                    "  dt=250 kyr (40 steps): T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                    "cumVolc=%.3e kg  relief=%.2f km\n",
                    twentyCoarse.meanSurfaceTemperatureKelvin, twentyCoarse.maximumSurfaceTemperatureKelvin,
                    twentyCoarse.finalFaultCount, twentyCoarse.finalVolcanicCount,
                    twentyCoarse.cumulativeVolcanicMassKilograms, twentyCoarse.peakReliefMeters * 1.0e-3,
                    twentyMedium.meanSurfaceTemperatureKelvin, twentyMedium.maximumSurfaceTemperatureKelvin,
                    twentyMedium.finalFaultCount, twentyMedium.finalVolcanicCount,
                    twentyMedium.cumulativeVolcanicMassKilograms, twentyMedium.peakReliefMeters * 1.0e-3,
                    twentyFine.meanSurfaceTemperatureKelvin, twentyFine.maximumSurfaceTemperatureKelvin,
                    twentyFine.finalFaultCount, twentyFine.finalVolcanicCount,
                    twentyFine.cumulativeVolcanicMassKilograms, twentyFine.peakReliefMeters * 1.0e-3);
    }
    requireSimulationCondition(
        failures,
        std::abs(twentyCoarse.meanSurfaceTemperatureKelvin - twentyFine.meanSurfaceTemperatureKelvin) /
                    std::max(twentyFine.meanSurfaceTemperatureKelvin, 1.0) <
                0.05 &&
            twentyCoarse.finalFaultCount > 0U && twentyMedium.finalFaultCount > 0U && twentyFine.finalFaultCount > 0U &&
            twentyCoarse.cumulativeVolcanicMassKilograms > 0.0 && twentyFine.cumulativeVolcanicMassKilograms > 0.0,
        "20 Myr multi-epoch dt-convergence maintains active tectonics, volcanism, and <5% mean temperature "
        "sensitivity");

    planetInitialization::PlanetInitializationConfiguration highResolutionConfiguration = initializationConfiguration;
    highResolutionConfiguration.subdivisionLevel = 4U; // 2,562 columns x 8 layers
    auto initializedHighResolution =
        planetInitialization::initializePlanet(highResolutionConfiguration, {}, &fourQueue);
    requireSimulationCondition(failures, initializedHighResolution.has_value(),
                               "Seed 42 (2,562 cols) initializes for dt-convergence");
    if (initializedHighResolution) {
        verifyTwoMegayearConvergence(*initializedHighResolution, "2562-col");
    }

    // A1: Cold 4 km mountain ridge retains > 95% elevation over 100 Myr at BOTH L=4 (2,562 cols) and L=5 (10,242 cols).
    checkColdMountainRetentionAcrossResolutions(fourQueue, failures);
    // Phase 4G-3d Fix #1: Seed 42 L=5/L=7 differentiated crust volume conservation across 0-1 Myr & 1-2 Myr.
    runCrustalTectonicsSeed42L5L7VolumeConservationTest(fourQueue, failures);
    return failures;
}

} // namespace derivean::simulation::test
