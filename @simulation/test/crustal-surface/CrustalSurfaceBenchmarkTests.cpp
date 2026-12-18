#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

namespace derivean::simulation::test {
namespace {

[[nodiscard]] double readPeakResidentMemoryMegabytes() noexcept {
#if defined(__APPLE__)
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
    }
#elif defined(__linux__)
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        return static_cast<double>(usage.ru_maxrss) / 1024.0;
    }
#endif
    return 0.0;
}

[[nodiscard]] double computeElapsedMilliseconds(std::chrono::steady_clock::time_point started) noexcept {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void benchmarkPlanetaryResolution(std::uint32_t subdivisionLevel, std::uint32_t stepCount, std::uint32_t workerThreads,
                                  double potentialTemperatureKelvin, bool verifySingleThreadDeterminism,
                                  int& failures) {
    core::WorkQueue queue(workerThreads);
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto surfaceFlowConfiguration = surfaceFlow::makeDefaultPlanetSurfaceFlowConfiguration();

    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = subdivisionLevel;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = potentialTemperatureKelvin;
    initializationConfiguration.mixingAmplitude = 0.08;

    const auto initializationStarted = std::chrono::steady_clock::now();
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &queue);
    const double initializationMilliseconds = computeElapsedMilliseconds(initializationStarted);
    requireSimulationCondition(failures, initialized.has_value(), "Benchmark planet initializes");
    if (!initialized) {
        return;
    }

    auto fields = *initialized->matter->fields;
    auto states = initialized->material;
    const double residentAfterInitialization = readPeakResidentMemoryMegabytes();
    const auto initialSkin = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, states, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkin);
    const double residentAfterSurface = readPeakResidentMemoryMegabytes();
    requireSimulationCondition(failures, surfaceInitialized.has_value(), "Benchmark crustal surface initializes");
    if (!surfaceInitialized) {
        return;
    }
    crustalSurface::CrustalSurfaceState crustalState = std::move(*surfaceInitialized);
    crustalTectonics::PlanetaryMorphologyMemory morphologyMemory{};
    bool hasMorphology = false;

    const std::int64_t stepSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const std::int64_t halfStepSeconds = stepSeconds / 2;

    std::printf("\n[Benchmark L=%u (%u 3D cols x 8 = %zu cells, L_surface=%u = %u 2D cells, %u threads, T0=%.0f K)] "
                "init=%.1f ms (RSS init=%.1f MiB, after L_surface=%.1f MiB)\n",
                subdivisionLevel, fields.grid->totalCellCount, world::cellCount(fields), crustalState.subdivisionLevel,
                crustalState.cellCount, workerThreads, potentialTemperatureKelvin, initializationMilliseconds,
                residentAfterInitialization, residentAfterSurface);

    double steadyTotalMilliseconds = 0.0;
    std::uint32_t steadyStepSamples = 0U;

    for (std::uint32_t step = 0U; step < stepCount; ++step) {
        const std::int64_t beginSeconds = static_cast<std::int64_t>(step) * stepSeconds;
        const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds}, time::ExactSeconds{halfStepSeconds}};
        const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds}, time::ExactSeconds{stepSeconds}};
        const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfStepSeconds},
                                                time::ExactSeconds{stepSeconds - halfStepSeconds}};

        const auto stepStarted = std::chrono::steady_clock::now();

        auto stageStarted = std::chrono::steady_clock::now();
        auto radial =
            radialMechanics::evolveRadialMechanics(fields, states, fullInterval, laws, radialConfiguration, {}, &queue);
        const double radialMilliseconds = computeElapsedMilliseconds(stageStarted);
        if (!radial) {
            ++failures;
            return;
        }
        fields = std::move(radial->fields);
        states = std::move(radial->states);

        stageStarted = std::chrono::steady_clock::now();
        auto thermalOne =
            thermalEvolution::evolveThermalState(fields, states, firstHalf, laws, thermalConfiguration, {}, &queue);
        const double thermalOneMilliseconds = computeElapsedMilliseconds(stageStarted);
        if (!thermalOne) {
            ++failures;
            return;
        }
        fields = std::move(thermalOne->fields);
        states = std::move(thermalOne->states);

        stageStarted = std::chrono::steady_clock::now();
        auto tectonics = crustalTectonics::evolveConvectionAndTectonics(
            fields, states, fullInterval, laws, tectonicsConfiguration, {}, &queue,
            hasMorphology ? &morphologyMemory : nullptr, &crustalState);
        const double tectonicsMilliseconds = computeElapsedMilliseconds(stageStarted);
        if (!tectonics) {
            ++failures;
            return;
        }
        const auto priorFieldsForDeterminism =
            (verifySingleThreadDeterminism && step + 1U == stepCount) ? fields : world::MaterialFields{};
        const auto priorStatesForDeterminism = (verifySingleThreadDeterminism && step + 1U == stepCount)
                                                   ? states
                                                   : std::vector<thermodynamics::ThermodynamicState>{};
        const auto priorMorphologyForDeterminism = (verifySingleThreadDeterminism && step + 1U == stepCount)
                                                       ? morphologyMemory
                                                       : crustalTectonics::PlanetaryMorphologyMemory{};
        const auto priorCrustalForDeterminism = (verifySingleThreadDeterminism && step + 1U == stepCount)
                                                    ? crustalState
                                                    : crustalSurface::CrustalSurfaceState{};
        const bool hadMorphologyForDeterminism = hasMorphology;
        fields = std::move(tectonics->fields);
        states = std::move(tectonics->states);
        morphologyMemory = std::move(tectonics->morphologyMemory);
        hasMorphology = true;
        crustalState = std::move(tectonics->crustalSurface);

        stageStarted = std::chrono::steady_clock::now();
        auto flow = surfaceFlow::evolvePlanetSurfaceFlow(fields, states, fullInterval, laws, surfaceFlowConfiguration,
                                                         {}, &queue);
        const double surfaceFlowMilliseconds = computeElapsedMilliseconds(stageStarted);
        if (!flow) {
            ++failures;
            return;
        }
        fields = std::move(flow->fields);
        states = std::move(flow->states);

        stageStarted = std::chrono::steady_clock::now();
        auto thermalTwo =
            thermalEvolution::evolveThermalState(fields, states, secondHalf, laws, thermalConfiguration, {}, &queue);
        const double thermalTwoMilliseconds = computeElapsedMilliseconds(stageStarted);
        if (!thermalTwo) {
            ++failures;
            return;
        }
        fields = std::move(thermalTwo->fields);
        states = std::move(thermalTwo->states);

        const double totalStepMilliseconds = computeElapsedMilliseconds(stepStarted);
        if (verifySingleThreadDeterminism && step + 1U == stepCount) {
            auto singleThreadTectonics = crustalTectonics::evolveConvectionAndTectonics(
                priorFieldsForDeterminism, priorStatesForDeterminism, fullInterval, laws, tectonicsConfiguration, {},
                nullptr, hadMorphologyForDeterminism ? &priorMorphologyForDeterminism : nullptr,
                &priorCrustalForDeterminism);
            requireSimulationCondition(
                failures, singleThreadTectonics.has_value() && singleThreadTectonics->crustalSurface == crustalState,
                "Benchmark resolution is bitwise identical between 1T and multi-thread");
        }
        if (step >= 2U) {
            steadyTotalMilliseconds += totalStepMilliseconds;
            ++steadyStepSamples;
        }

        const auto [minimumSkin, maximumSkin] = std::ranges::minmax_element(crustalState.surfaceSkinTemperatureKelvin);
        const double maximumLowerKilometers =
            static_cast<double>(*std::ranges::max_element(crustalState.layerThicknessMeters[1])) * 1.0e-3;
        const double maximumUpperKilometers =
            static_cast<double>(*std::ranges::max_element(crustalState.layerThicknessMeters[2])) * 1.0e-3;
        double maximumPlateSpeedMetersPerSecond = 0.0;
        for (std::uint32_t surfaceCell = 0U; surfaceCell < crustalState.cellCount; ++surfaceCell) {
            const double east = static_cast<double>(crustalState.plateVelocityEastMetersPerSecond[surfaceCell]);
            const double north = static_cast<double>(crustalState.plateVelocityNorthMetersPerSecond[surfaceCell]);
            maximumPlateSpeedMetersPerSecond = std::max(maximumPlateSpeedMetersPerSecond, std::hypot(east, north));
        }
        const double plateMaximumCentimetersPerYear =
            maximumPlateSpeedMetersPerSecond * chronology::secondsPerJulianYear * 100.0;

        std::printf("  step %2u: total=%6.1f ms [rad=%5.1f t1=%5.1f(%u/%u/%u) tect=%6.1f flow=%4.1f "
                    "t2=%5.1f(%u/%u/%u)] | pIt=%u plateMax=%.2f cm/yr plateness=%.2f rigid=%.2f | "
                    "lowerMax=%.1f km upperMax=%.1f km | skin=%.0f..%.0f K\n",
                    step + 1U, totalStepMilliseconds, radialMilliseconds, thermalOneMilliseconds,
                    thermalOne->ledger.substepCount, thermalOne->ledger.totalNewtonIterations,
                    thermalOne->ledger.totalLinearIterations, tectonicsMilliseconds, surfaceFlowMilliseconds,
                    thermalTwoMilliseconds, thermalTwo->ledger.substepCount, thermalTwo->ledger.totalNewtonIterations,
                    thermalTwo->ledger.totalLinearIterations, tectonics->ledger.pressureSolverIterations,
                    plateMaximumCentimetersPerYear, tectonics->ledger.crustalPlatenessMetric,
                    tectonics->ledger.crustalRigidInteriorAreaFraction, maximumLowerKilometers, maximumUpperKilometers,
                    static_cast<double>(*minimumSkin), static_cast<double>(*maximumSkin));
        std::fflush(stdout);
    }

    if (steadyStepSamples > 0U) {
        const double steadyMeanMilliseconds = steadyTotalMilliseconds / static_cast<double>(steadyStepSamples);
        std::printf("  => Steady mean (steps 3..%u): %.1f ms/step | 4568-step projection: %.1f s | peak RSS: %.1f "
                    "MiB\n",
                    stepCount, steadyMeanMilliseconds, steadyMeanMilliseconds * 4.568,
                    readPeakResidentMemoryMegabytes());
    }
}

} // namespace

int runCrustalSurfaceBenchmarkTests() {
    int failures = 0;
    benchmarkPlanetaryResolution(4U, 6U, 6U, 1750.0, true, failures);
    benchmarkPlanetaryResolution(5U, 5U, 6U, 1750.0, false, failures);
    return failures;
}

} // namespace derivean::simulation::test
