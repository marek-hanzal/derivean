// Cohesive real-planet Seed 42 tectonic evolution harness (~286 lines): runs full coupled thermal, radial, convection,
// thin-shell plate, stratigraphy, and surface-flow stepping to verify spherical harmonic planform, rigidity, relief,
// Step-1 pentagon monotonicity, conservation, and 1T == 8T bitwise determinism.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/SphericalHarmonicDiagnostics.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <queue>
#include <span>
#include <vector>

namespace derivean::simulation::test {

struct RealPlanetEvolutionMetrics {
    double meanMillisecondsPerStep = 0.0;
    double platenessMetric = 0.0;
    double rigidInteriorAreaFraction = 0.0;
    double maximumPlateSpeedCentimetersPerYear = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double elevationSpanMeters = 0.0;
    double longToShortHarmonicPowerRatio = 0.0;
    double felsicContinentAreaFraction = 0.0;
    double maximumSpeciesMassRelativeError = 0.0;
    double maximumEnergyBalanceRelativeError = 0.0;
    double stepOnePentagonRingJumpMeters = 0.0;
    bool singleMatchesEightThreadBitwise = false;
};

[[nodiscard]] inline double measurePentagonRingJumpMeters(const world::MaterialFields& fields) {
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t columnCount = mantleGrid.totalCellCount;
    std::vector<int> ringDistance(columnCount, -1);
    std::queue<std::uint32_t> queue;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (mantleGrid.cellPolygonVertexCounts[column] == 5U) {
            ringDistance[column] = 0;
            queue.push(column);
        }
    }
    while (!queue.empty()) {
        const std::uint32_t column = queue.front();
        queue.pop();
        if (ringDistance[column] >= 2) {
            continue;
        }
        const std::uint8_t neighborCount = mantleGrid.cellPolygonVertexCounts[column];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = mantleGrid.edges[mantleGrid.cellIncidentEdgeIndices[column][slot]];
            const std::uint32_t neighbor = (edge.firstCellIndex == column) ? edge.secondCellIndex : edge.firstCellIndex;
            if (ringDistance[neighbor] < 0) {
                ringDistance[neighbor] = ringDistance[column] + 1;
                queue.push(neighbor);
            }
        }
    }
    double ringOneSum = 0.0;
    double ringTwoSum = 0.0;
    std::size_t ringOneCount = 0U;
    std::size_t ringTwoCount = 0U;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (ringDistance[column] == 1) {
            ringOneSum += fields.surfaceRadiusMeters[column];
            ++ringOneCount;
        } else if (ringDistance[column] == 2) {
            ringTwoSum += fields.surfaceRadiusMeters[column];
            ++ringTwoCount;
        }
    }
    if (ringOneCount == 0U || ringTwoCount == 0U) {
        return 0.0;
    }
    return std::abs((ringOneSum / static_cast<double>(ringOneCount)) -
                    (ringTwoSum / static_cast<double>(ringTwoCount)));
}

[[nodiscard]] inline std::optional<RealPlanetEvolutionMetrics> evolveSeed42RealPlanet(
    std::uint32_t mantleSubdivisionLevel, std::uint32_t totalMillionYearSteps, bool verifyEightThreadParity,
    bool printMilestones, core::WorkQueue& workQueue, int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = mantleSubdivisionLevel;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 real planet initializes");
    if (!initialized) {
        return std::nullopt;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto surfaceFlowConfiguration = surfaceFlow::makeDefaultPlanetSurfaceFlowConfiguration();

    auto fields = *initialized->matter->fields;
    auto states = initialized->material;
    const auto initialSkinTemperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, states, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkinTemperatures);
    requireSimulationCondition(failures, surfaceInitialized.has_value(), "Seed 42 crustal surface initializes");
    if (!surfaceInitialized) {
        return std::nullopt;
    }

    crustalSurface::CrustalSurfaceState surfaceState = std::move(*surfaceInitialized);
    std::optional<crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
    const std::int64_t stepDurationSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const std::int64_t halfDurationSeconds = stepDurationSeconds / 2;

    RealPlanetEvolutionMetrics metrics{};
    double totalElapsedMilliseconds = 0.0;
    for (std::uint32_t step = 1U; step <= totalMillionYearSteps; ++step) {
        const std::int64_t beginSeconds = static_cast<std::int64_t>(step - 1U) * stepDurationSeconds;
        const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                               time::ExactSeconds{halfDurationSeconds}};
        const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                  time::ExactSeconds{stepDurationSeconds}};
        const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

        const auto stepStart = std::chrono::steady_clock::now();
        auto thermalFirst =
            thermalEvolution::evolveThermalState(fields, states, firstHalf, laws, thermalConfiguration, {}, &workQueue);
        if (!thermalFirst) {
            ++failures;
            return std::nullopt;
        }
        auto radialResult = radialMechanics::evolveRadialMechanics(
            thermalFirst->fields, thermalFirst->states, fullInterval, laws, radialConfiguration, {}, &workQueue);
        if (!radialResult) {
            ++failures;
            return std::nullopt;
        }
        auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
            radialResult->fields, radialResult->states, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
            morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
        if (!tectonicsResult) {
            ++failures;
            return std::nullopt;
        }
        if (step == 1U) {
            metrics.stepOnePentagonRingJumpMeters = measurePentagonRingJumpMeters(tectonicsResult->fields);
            if (verifyEightThreadParity) {
                auto singleThreadTectonics = crustalTectonics::evolveConvectionAndTectonics(
                    radialResult->fields, radialResult->states, fullInterval, laws, tectonicsConfiguration, {}, nullptr,
                    morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
                metrics.singleMatchesEightThreadBitwise =
                    singleThreadTectonics.has_value() &&
                    singleThreadTectonics->crustalSurface == tectonicsResult->crustalSurface &&
                    singleThreadTectonics->fields.internalEnergyJoules ==
                        tectonicsResult->fields.internalEnergyJoules &&
                    singleThreadTectonics->fields.surfaceRadiusMeters == tectonicsResult->fields.surfaceRadiusMeters;
            }
        }
        auto flowResult =
            surfaceFlow::evolvePlanetSurfaceFlow(tectonicsResult->fields, tectonicsResult->states, fullInterval, laws,
                                                 surfaceFlowConfiguration, {}, &workQueue);
        if (!flowResult) {
            ++failures;
            return std::nullopt;
        }
        auto thermalSecond = thermalEvolution::evolveThermalState(flowResult->fields, flowResult->states, secondHalf,
                                                                  laws, thermalConfiguration, {}, &workQueue);
        if (!thermalSecond) {
            ++failures;
            return std::nullopt;
        }
        totalElapsedMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();

        fields = std::move(thermalSecond->fields);
        states = std::move(thermalSecond->states);
        surfaceState = std::move(tectonicsResult->crustalSurface);
        morphologyMemory = std::move(tectonicsResult->morphologyMemory);

        metrics.maximumSpeciesMassRelativeError =
            std::max(metrics.maximumSpeciesMassRelativeError, tectonicsResult->ledger.totalSpeciesMassRelativeError);
        const double energyScale = std::max(1.0, std::abs(tectonicsResult->ledger.netInternalEnergyChangeJoules) +
                                                     std::abs(tectonicsResult->ledger.viscousDissipationEnergyJoules) +
                                                     std::abs(tectonicsResult->ledger.pressureVolumeWorkJoules));
        metrics.maximumEnergyBalanceRelativeError =
            std::max(metrics.maximumEnergyBalanceRelativeError,
                     std::abs(tectonicsResult->ledger.balanceResidualJoules) / energyScale);

        if (step == 10U || step == 30U || step == totalMillionYearSteps) {
            const auto surfaceHierarchy =
                sphericalMultigrid::acquireSphericalGridHierarchy(surfaceState.subdivisionLevel);
            const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
            const auto [minimumIterator, maximumIterator] =
                std::ranges::minmax_element(surfaceState.surfaceElevationMeters);
            metrics.minimumElevationMeters = static_cast<double>(*minimumIterator);
            metrics.maximumElevationMeters = static_cast<double>(*maximumIterator);
            metrics.elevationSpanMeters = metrics.maximumElevationMeters - metrics.minimumElevationMeters;

            std::vector<double> elevationValues(surfaceState.cellCount, 0.0);
            double maximumSpeedMetersPerSecond = 0.0;
            std::size_t felsicContinentCellCount = 0U;
            for (std::uint32_t cellIndex = 0U; cellIndex < surfaceState.cellCount; ++cellIndex) {
                elevationValues[cellIndex] = static_cast<double>(surfaceState.surfaceElevationMeters[cellIndex]);
                maximumSpeedMetersPerSecond = std::max(
                    maximumSpeedMetersPerSecond,
                    std::hypot(static_cast<double>(surfaceState.plateVelocityEastMetersPerSecond[cellIndex]),
                               static_cast<double>(surfaceState.plateVelocityNorthMetersPerSecond[cellIndex])));
                if (surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] > 5000.0F) {
                    ++felsicContinentCellCount;
                }
            }
            const auto spectrum =
                computeSphericalHarmonicPowerSpectrum(surfaceGrid, std::span<const double>(elevationValues));
            metrics.meanMillisecondsPerStep = totalElapsedMilliseconds / static_cast<double>(step);
            metrics.platenessMetric = tectonicsResult->ledger.crustalPlatenessMetric;
            metrics.rigidInteriorAreaFraction = tectonicsResult->ledger.crustalRigidInteriorAreaFraction;
            metrics.maximumPlateSpeedCentimetersPerYear =
                maximumSpeedMetersPerSecond * chronology::secondsPerJulianYear * 100.0;
            metrics.longToShortHarmonicPowerRatio = spectrum.longToShortPowerRatio;
            metrics.felsicContinentAreaFraction =
                static_cast<double>(felsicContinentCellCount) / static_cast<double>(surfaceState.cellCount);

            if (printMilestones || currentTest.verbose) {
                std::printf("[Seed 42 L=%u/L=%u @ %2u Myr] ms/step=%.1f | plateness=%.3f rigid=%.3f maxSpeed=%.2f "
                            "cm/yr | elev=%+.0f..%+.0f m (span=%.0f m) | SH ratio=%.2f (P1=%.1e P2=%.1e P3=%.1e "
                            "P4=%.1e | S6-10=%.1e) | felsic>5km=%.1f%% | massErr=%.1e energyErr=%.1e\n",
                            mantleSubdivisionLevel, mantleSubdivisionLevel + 2U, step, metrics.meanMillisecondsPerStep,
                            metrics.platenessMetric, metrics.rigidInteriorAreaFraction,
                            metrics.maximumPlateSpeedCentimetersPerYear, metrics.minimumElevationMeters,
                            metrics.maximumElevationMeters, metrics.elevationSpanMeters,
                            metrics.longToShortHarmonicPowerRatio, spectrum.powerByDegree[1], spectrum.powerByDegree[2],
                            spectrum.powerByDegree[3], spectrum.powerByDegree[4], spectrum.shortWavelengthPowerSixToTen,
                            100.0 * metrics.felsicContinentAreaFraction, metrics.maximumSpeciesMassRelativeError,
                            metrics.maximumEnergyBalanceRelativeError);
                std::fflush(stdout);
            }
        }
    }
    return metrics;
}

inline void checkRealPlanetLongWavelengthPlatesAndRelief(int& failures) {
    core::WorkQueue eightThreadQueue{8U};
    const auto metrics = evolveSeed42RealPlanet(3U, 50U, true, false, eightThreadQueue, failures);
    requireSimulationCondition(failures, metrics.has_value(), "Seed 42 L=3/L=5 50 Myr real planet evolution completes");
    if (!metrics) {
        return;
    }
    requireSimulationCondition(
        failures, metrics->longToShortHarmonicPowerRatio > 2.5,
        "Seed 42 evolved elevation is long-wavelength dominated (l=1..4 power > 2.5x l=6..10, zero giraffe spots)");
    requireSimulationCondition(
        failures,
        metrics->platenessMetric >= 0.65 && metrics->rigidInteriorAreaFraction >= 0.45 &&
            metrics->maximumPlateSpeedCentimetersPerYear >= 1.0 && metrics->maximumPlateSpeedCentimetersPerYear <= 15.0,
        "Seed 42 forms rigid tectonic plates (plateness >= 0.65, rigidArea >= 0.45, speed in 1-15 cm/yr)");
    requireSimulationCondition(
        failures,
        metrics->elevationSpanMeters >= 3000.0 && metrics->maximumElevationMeters >= 2000.0 &&
            metrics->felsicContinentAreaFraction > 0.05 && metrics->felsicContinentAreaFraction < 0.80,
        "Seed 42 builds differentiated felsic continental rafts and mountain relief without global granite blanket");
    requireSimulationCondition(
        failures,
        metrics->maximumSpeciesMassRelativeError < 1.0e-13 && metrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            metrics->stepOnePentagonRingJumpMeters < 2000.0 && metrics->singleMatchesEightThreadBitwise,
        "Seed 42 preserves <1e-13 mass conservation, <1e-10 energy balance, monotone Step-1 pentagon radii, and "
        "1T == 8T bitwise determinism");
}

} // namespace derivean::simulation::test
