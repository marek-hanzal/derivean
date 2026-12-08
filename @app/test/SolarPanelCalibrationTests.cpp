// Production GPU solar panel calibration and analytic polar dose checks share a single configured world,
// absorbed-dose ledger, dispatch path, and probe set (405 lines).
#include "SolarPanelCalibrationTests.hpp"

#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "math/type/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

namespace astronomy = simulation::astronomy;
namespace material = simulation::material;
using simulation::math::Vector3Double;
using engine::gpu::GpuPlanetCellState;

constexpr double fullTurnRadians = 2.0 * std::numbers::pi;
constexpr double radiansPerDegree = std::numbers::pi / 180.0;
constexpr double intervalSeconds = 360.0;
constexpr double completeDaysSweepRadians = 64.0 * fullTurnRadians + 0.0001;

struct SolarPanelCase {
    const char* name;
    double obliquityDegrees;
    double startLongitudeRadians;
    double longitudeSpanRadians;
    double startHourAngleRadians;
    double hourAngleSweepRadians;
    double normalizedDoseTolerance;
};

double midpointFraction(int sampleIndex, int sampleCount) {
    return (static_cast<double>(sampleIndex) + 0.5) / static_cast<double>(sampleCount);
}

double projectedRightAscensionOffset(double longitudeRadians, double cosineObliquity) {
    const double sineLongitude = std::sin(longitudeRadians);
    const double cosineLongitude = std::cos(longitudeRadians);
    const double rightAscension = std::atan2(cosineObliquity * sineLongitude, cosineLongitude);
    return std::remainder(rightAscension - longitudeRadians, fullTurnRadians);
}

double integrateReferenceMean(
    const SolarPanelCase& testCase,
    const Vector3Double& direction,
    int sampleCount,
    bool exactHourAngle
) {
    const double latitudeCosine = std::hypot(direction.coordinateX, direction.coordinateZ);
    const double cellWestLongitude = std::atan2(direction.coordinateZ, direction.coordinateX);
    const double sineObliquity = std::sin(testCase.obliquityDegrees * radiansPerDegree);
    const double cosineObliquity = std::cos(testCase.obliquityDegrees * radiansPerDegree);
    const double initialRightAscensionOffset =
        projectedRightAscensionOffset(testCase.startLongitudeRadians, cosineObliquity);
    const double endRightAscensionOffset = projectedRightAscensionOffset(
        testCase.startLongitudeRadians + testCase.longitudeSpanRadians, cosineObliquity
    );
    const bool averageCompleteDays = std::abs(testCase.hourAngleSweepRadians) >= fullTurnRadians;
    // Independently sample the instantaneous NOAA zenith projection. The seasonal branch averages
    // over all hour angles at each longitude. No production panels, roots or daily means are used.
    std::vector<double> dailyCosines;
    if (averageCompleteDays) {
        dailyCosines.resize(static_cast<std::size_t>(2 * sampleCount));
        for (int hourSample = 0; hourSample < 2 * sampleCount; ++hourSample) {
            dailyCosines[hourSample] = std::cos(fullTurnRadians * midpointFraction(hourSample, 2 * sampleCount));
        }
    }

    double accumulatedProjection = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double fraction = midpointFraction(sampleIndex, sampleCount);
        const double longitude = testCase.startLongitudeRadians + testCase.longitudeSpanRadians * fraction;
        const double sineDeclination = sineObliquity * std::sin(longitude);
        const double verticalProjection = direction.coordinateY * sineDeclination;
        const double horizontalProjection = latitudeCosine * std::sqrt(1.0 - sineDeclination * sineDeclination);
        if (averageCompleteDays) {
            double dailyIntegral = 0.0;
            for (double hourAngleCosine : dailyCosines) {
                dailyIntegral += std::max(0.0, verticalProjection + horizontalProjection * hourAngleCosine);
            }
            accumulatedProjection += dailyIntegral / static_cast<double>(dailyCosines.size());
        } else {
            double hourAngle = testCase.startHourAngleRadians - cellWestLongitude + testCase.hourAngleSweepRadians * fraction;
            if (exactHourAngle) {
                // In the circular orbit, spin and ecliptic longitude are linear in time, but right ascension is not.
                hourAngle += std::lerp(initialRightAscensionOffset, endRightAscensionOffset, fraction) -
                    projectedRightAscensionOffset(longitude, cosineObliquity);
            }
            accumulatedProjection += std::max(0.0, verticalProjection + horizontalProjection * std::cos(hourAngle));
        }
    }
    return accumulatedProjection / static_cast<double>(sampleCount);
}

double readAbsorbedDepthEnthalpy(const GpuPlanetCellState& cell) {
    return static_cast<double>(cell.cumulativeAbsorbedSolarDepthTemperature) +
        cell.cumulativeAbsorbedSolarDepthTemperatureLow;
}

void configureInterval(
    astronomy::PlanetaryOrbitConfiguration& orbit,
    const SolarPanelCase& testCase,
    double elapsedSeconds,
    double durationSeconds
) {
    orbit.axialObliquityRadians = testCase.obliquityDegrees * radiansPerDegree;
    const double cosineObliquity = std::cos(orbit.axialObliquityRadians);
    const double startRightAscensionOffset =
        projectedRightAscensionOffset(testCase.startLongitudeRadians, cosineObliquity);
    const double endRightAscensionOffset = projectedRightAscensionOffset(
        testCase.startLongitudeRadians + testCase.longitudeSpanRadians, cosineObliquity
    );
    const double orbitRate = testCase.longitudeSpanRadians / durationSeconds;
    orbit.orbitalPeriodSeconds = fullTurnRadians / orbitRate;
    orbit.presentSiderealAngularVelocityRadiansPerSecond =
        orbitRate + (testCase.hourAngleSweepRadians + endRightAscensionOffset - startRightAscensionOffset) /
        durationSeconds;
    orbit.initialOrbitalLongitudeRadians = testCase.startLongitudeRadians - orbitRate * elapsedSeconds;
    orbit.initialSpinPhaseRadians = testCase.startHourAngleRadians + testCase.startLongitudeRadians +
        startRightAscensionOffset - orbit.presentSiderealAngularVelocityRadiansPerSecond * elapsedSeconds;
}

} // namespace

bool verifySolarPanelCalibration(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = engine::world::createInitialSimulationWorld(163ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = 100.0;
    configuration.initialMeanTemperatureKelvin = 290.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    auto& orbit = configuration.astronomyConfiguration;
    orbit.enableSolarInsolation = true;
    orbit.enableTidalSpinEvolution = false;
    orbit.enableCoriolisForce = false;

    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    render::simulation::GpuSimulationEngine simulationEngine;
    std::vector<GpuPlanetCellState> before;
    std::vector<GpuPlanetCellState> after;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantle;
    if (!simulationEngine.initialize(graphicsDevice, world) ||
        !simulationEngine.downloadActivePlanetAndMantleStates(before, mantle)) {
        return false;
    }

    const auto& directions = world.planetGrid.cellDirections;
    constexpr std::size_t northPolarProbeIndex = 4U;
    constexpr std::array latitudesDegrees{0.0, 45.0, 60.0, 66.5607, 79.0, -79.0, 89.0};
    std::array<std::size_t, latitudesDegrees.size()> probeIndices{};
    for (std::size_t probe = 0; probe < latitudesDegrees.size(); ++probe) {
        const double latitude = latitudesDegrees[probe] * radiansPerDegree;
        const Vector3Double target{std::cos(latitude), std::sin(latitude), 0.0};
        const auto iterator = std::max_element(directions.begin(), directions.end(),
            [&target](const Vector3Double& first, const Vector3Double& second) {
                return simulation::math::computeDotProduct(first, target) <
                    simulation::math::computeDotProduct(second, target);
            });
        probeIndices[probe] = static_cast<std::size_t>(iterator - directions.begin());
    }

    const double polarLatitudeCosine = std::hypot(
        directions[probeIndices[northPolarProbeIndex]].coordinateX, directions[probeIndices[northPolarProbeIndex]].coordinateZ
    );
    const double polarTransitionLongitude = std::asin(polarLatitudeCosine / std::sin(23.4393 * radiansPerDegree));
    constexpr double seasonalBoundary = std::numbers::pi / 3.0;
    constexpr double remainderBoundary = 0.05;
    // The offsets exceed FP32 geometry rounding and force opposite panel counts in the production shader.
    constexpr double boundaryOffset = 0.0001;
    constexpr double almostFullDaySweepRadians = fullTurnRadians - 1.0e-8; // Rounds to one turn on the GPU.
    // Allow backend arithmetic error in addition to the panel approximation. Normalize by
    // normal-incidence absorbed dose so dark and near-dark cells have meaningful absolute bounds.
    constexpr double seasonalDoseTolerance = 0.00005;
    constexpr double remainderDoseTolerance = 0.0015;
    const std::array testCases{
        SolarPanelCase{"season just below 60 degrees", 23.4393, 0.10, seasonalBoundary - boundaryOffset, 0.0,
                      completeDaysSweepRadians, seasonalDoseTolerance},
        SolarPanelCase{"season just above 60 degrees", 23.4393, 0.10, seasonalBoundary + boundaryOffset, 0.0,
                      completeDaysSweepRadians, seasonalDoseTolerance},
        SolarPanelCase{"season at polar circle and solstice", 30.0, 1.05, seasonalBoundary - boundaryOffset, 0.0,
                      completeDaysSweepRadians, seasonalDoseTolerance},
        SolarPanelCase{"season between 60 and 90 degrees", 30.0, 0.05, 1.54, 0.0,
                      completeDaysSweepRadians, seasonalDoseTolerance},
        // Near a high-tilt solstice, even the equatorial daily mean develops a narrow minimum.
        SolarPanelCase{"season near high-tilt solstice", 75.0, 0.5 * (std::numbers::pi - 1.54), 1.54, 0.0,
                      completeDaysSweepRadians, seasonalDoseTolerance},
        SolarPanelCase{"season over two orbits and a remainder", 23.4393, -0.40, 2.0 * fullTurnRadians + 0.65, 0.0,
                      720.0 * fullTurnRadians + 0.0001, seasonalDoseTolerance},
        SolarPanelCase{"partial day below polar panel boundary", 23.4393, polarTransitionLongitude - 0.025,
                      remainderBoundary - boundaryOffset, 1.7, 2.4, remainderDoseTolerance},
        SolarPanelCase{"partial day above polar panel boundary", 23.4393, polarTransitionLongitude - 0.025,
                      remainderBoundary + boundaryOffset, 1.7, 2.4, remainderDoseTolerance},
        SolarPanelCase{"partial day just below a 0.10 radian panel", 23.4393, polarTransitionLongitude - 0.05,
                      0.10 - boundaryOffset, 1.7, 2.4, remainderDoseTolerance},
        SolarPanelCase{"partial day with slower solar rotation", 30.0, 0.20, 0.31, 0.5, 2.6, remainderDoseTolerance},
        SolarPanelCase{"partial day near synchronous high tilt", 60.0, 0.14, 0.64, 1.0, -0.25, remainderDoseTolerance},
        SolarPanelCase{"short partial day at a large starting longitude", 75.0, 3.0, 1.1e-6,
                      0.0, 1.0e-4, remainderDoseTolerance},
        SolarPanelCase{"partial day just below one orbit", 75.0, -2.40, fullTurnRadians - boundaryOffset,
                      -2.8, almostFullDaySweepRadians, remainderDoseTolerance},
        SolarPanelCase{"partial day just above one orbit", 75.0, -2.40, fullTurnRadians + boundaryOffset,
                      -2.8, almostFullDaySweepRadians, remainderDoseTolerance},
        SolarPanelCase{"partial day over two orbits and a remainder", 75.0, 2.61, 2.25 * fullTurnRadians,
                      2.8, -5.9, remainderDoseTolerance},
        SolarPanelCase{"partial day crossing the second daylight window", 60.0, 0.39, 9.5 * fullTurnRadians,
                      2.4, 5.95, remainderDoseTolerance},
        SolarPanelCase{"partial day over 200 orbits and a remainder", 30.0, -1.32, 200.25 * fullTurnRadians,
                      0.7, 0.13, remainderDoseTolerance},
    };
    const auto water = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double waterAbsorptivity = 1.0 - material::computeSurfaceSolarAlbedo(water);
    const double volumetricHeatCapacity =
        water.referenceDensityKilogramsPerCubicMeter * water.specificHeatCapacityJoulesPerKilogramKelvin;

    const auto dispatchAndDownload = [&](double durationSeconds, double* dispatchMilliseconds = nullptr) {
        const auto previousSteps = world.completedSimulationSteps;
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.dispatchRadiativeTimeJump(commandBuffer, world, durationSeconds);
        const auto submissionTime = std::chrono::steady_clock::now();
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        bool fenceCompleted = fence != nullptr;
        if (dispatchMilliseconds != nullptr && fenceCompleted) {
            fenceCompleted = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            *dispatchMilliseconds = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - submissionTime
            ).count();
        }
        simulationEngine.trackSubmittedFence(fence, false, &world);
        return fenceCompleted && world.completedSimulationSteps == previousSteps + 1U &&
            simulationEngine.downloadActivePlanetAndMantleStates(after, mantle) &&
            after.size() == directions.size() && before.size() == after.size();
    };

    bool passed = true;
    for (const auto& testCase : testCases) {
        const auto startClock = engine::world::resolveWorldSimulationClock(world);
        configureInterval(orbit, testCase, simulation::time::toTotalSeconds(startClock), intervalSeconds);
        const auto arc = astronomy::computeSolarIntervalArcParameters(orbit, startClock, intervalSeconds);
        const double expectedFullDays = std::floor(std::abs(testCase.hourAngleSweepRadians) / fullTurnRadians);
        const bool seasonalCase = expectedFullDays > 0.0;
        const bool measureLongPartialDay = !seasonalCase && testCase.longitudeSpanRadians > fullTurnRadians;
        double dispatchMilliseconds = 0.0;
        if (!dispatchAndDownload(intervalSeconds, measureLongPartialDay ? &dispatchMilliseconds : nullptr)) {
            return false;
        }

        const double normalIncidenceDose = arc.solarConstantWattsPerSquareMeter * waterAbsorptivity * intervalSeconds;
        bool casePassed = std::abs(arc.deltaOrbitalLongitudeRadians - testCase.longitudeSpanRadians) < 1.0e-9 &&
            std::abs(arc.totalDeltaHourAngleRadians - testCase.hourAngleSweepRadians) < 1.0e-9 &&
            arc.fullSolarDayCount == expectedFullDays && normalIncidenceDose > 0.0;
        double maximumPanelError = 0.0;
        double maximumReferenceDifference = 0.0;
        double maximumTimingModelError = 0.0;
        double maximumInstantaneousReferenceError = 0.0;
        for (const auto cellIndex : probeIndices) {
            const auto& direction = directions[cellIndex];
            // Resolve every season in a multi-orbit reference to keep the fine and coarse grids free of aliasing.
            const int fineSampleCount = measureLongPartialDay
                ? 1024 * static_cast<int>(std::ceil(testCase.longitudeSpanRadians / fullTurnRadians))
                : 1024;
            const double expected = integrateReferenceMean(testCase, direction, fineSampleCount, false);
            const double coarse = integrateReferenceMean(testCase, direction, fineSampleCount / 2, false);
            double referenceDifference = std::abs(expected - coarse);
            const double observed = (readAbsorbedDepthEnthalpy(after[cellIndex]) -
                readAbsorbedDepthEnthalpy(before[cellIndex])) * volumetricHeatCapacity / normalIncidenceDose;
            const double reported = after[cellIndex].incomingShortwaveFluxWattsPerSquareMeter *
                intervalSeconds / normalIncidenceDose;
            const double panelError = std::abs(observed - expected);
            maximumPanelError = std::max(maximumPanelError, panelError);
            if (!seasonalCase) {
                const double exact = integrateReferenceMean(testCase, direction, fineSampleCount, true);
                const double coarseExact = integrateReferenceMean(testCase, direction, fineSampleCount / 2, true);
                referenceDifference = std::max(referenceDifference, std::abs(exact - coarseExact));
                maximumTimingModelError = std::max(maximumTimingModelError, std::abs(exact - expected));
                maximumInstantaneousReferenceError = std::max(maximumInstantaneousReferenceError, std::abs(observed - exact));
            }
            maximumReferenceDifference = std::max(maximumReferenceDifference, referenceDifference);
            casePassed = casePassed && panelError <= testCase.normalizedDoseTolerance &&
                referenceDifference < 0.00001 && std::abs(observed - reported) < 0.00001;
        }
        std::printf(
            "[test-gpu] #163 %s: normalized dose error %.7f / %.7f, reference delta %.7f",
            testCase.name, maximumPanelError, testCase.normalizedDoseTolerance, maximumReferenceDifference
        );
        if (!seasonalCase) {
            std::printf(
                ", linear hour angle model delta %.7f, time-resolved error %.7f",
                maximumTimingModelError, maximumInstantaneousReferenceError
            );
        }
        if (measureLongPartialDay) {
            std::printf(", dispatch fence %.2f ms", dispatchMilliseconds);
        }
        std::printf(" (%s)\n", casePassed ? "PASS" : "FAIL");
        passed &= casePassed;
        before.swap(after);
    }
    struct AnalyticPolarDoseCase {
        double orbitCount;
        double startLongitudeRadians;
        double meanPositiveSine;
        double durationSeconds = intervalSeconds;
        double hourAngleSweepRadians = 0.0;
    };
    constexpr double solsticeLongitudeRadians = std::numbers::pi / 2.0;
    constexpr double millenniumSeconds = 1000.0 * 365.25 * 86400.0;
    constexpr double deepEpochStartSeconds = 10.0 * millenniumSeconds;
    constexpr double longOrbitCount = 20'000'000.0;
    constexpr std::array analyticPolarDoseCases{
        AnalyticPolarDoseCase{0.25, solsticeLongitudeRadians, 1.0 / solsticeLongitudeRadians},
        AnalyticPolarDoseCase{0.25, -solsticeLongitudeRadians, 0.0},
        AnalyticPolarDoseCase{3.25, solsticeLongitudeRadians, 7.0 / (3.25 * fullTurnRadians)},
        AnalyticPolarDoseCase{3.25, -solsticeLongitudeRadians, 6.0 / (3.25 * fullTurnRadians)},
        AnalyticPolarDoseCase{256.0, solsticeLongitudeRadians, 1.0 / std::numbers::pi},
        AnalyticPolarDoseCase{256.0, -solsticeLongitudeRadians, 1.0 / std::numbers::pi},
        AnalyticPolarDoseCase{1000.0, solsticeLongitudeRadians, 1.0 / std::numbers::pi, millenniumSeconds},
        // Fit enough orbits into one deep-time quantum to exceed the old shader's INT32_MAX panel count.
        AnalyticPolarDoseCase{longOrbitCount, -solsticeLongitudeRadians, 1.0 / std::numbers::pi, millenniumSeconds},
        // The small nonzero sweeps exceed the fixed-hour-angle threshold. Since cos is 1-Lipschitz,
        // they perturb the analytic dose by at most latitudeCosine times the sweep (less than 2e-6 here).
        AnalyticPolarDoseCase{1000.0, solsticeLongitudeRadians, 1.0 / std::numbers::pi, millenniumSeconds, -1.0e-5},
        AnalyticPolarDoseCase{longOrbitCount, -solsticeLongitudeRadians, 1.0 / std::numbers::pi, millenniumSeconds, 1.0e-5},
    };
    const auto probeCell = probeIndices[northPolarProbeIndex];
    const auto& direction = directions[probeCell];
    // At H = pi/2 the horizontal projection vanishes. The analytic flux is proportional to max(sin(longitude), 0).
    const double subsolarWestRadians =
        std::atan2(direction.coordinateZ, direction.coordinateX) + solsticeLongitudeRadians;
    constexpr double obliquityDegrees = 23.4393;
    // The clipped sine over these spans has midpoint error below 0.0001 of the normal-incidence dose.
    constexpr double doseTolerance = 0.0001;
    const double referenceIrradiance = orbit.presentSolarConstantWattsPerSquareMeter;
    for (const auto& polarDoseCase : analyticPolarDoseCases) {
        const SolarPanelCase testCase{
            "analytic polar dose", obliquityDegrees, polarDoseCase.startLongitudeRadians,
            polarDoseCase.orbitCount * fullTurnRadians, subsolarWestRadians, polarDoseCase.hourAngleSweepRadians,
            doseTolerance
        };
        const double durationSeconds = polarDoseCase.durationSeconds;
        if (durationSeconds == millenniumSeconds &&
            simulation::time::toTotalSeconds(engine::world::resolveWorldSimulationClock(world)) < deepEpochStartSeconds) {
            engine::world::setWorldSimulationClockSeconds(world, deepEpochStartSeconds, 0.0);
        }
        // Hold normal-incidence dose in range even during the longest jump so material caps cannot mask errors.
        orbit.presentSolarConstantWattsPerSquareMeter = referenceIrradiance * intervalSeconds / durationSeconds;
        const auto startClock = engine::world::resolveWorldSimulationClock(world);
        configureInterval(orbit, testCase, simulation::time::toTotalSeconds(startClock), durationSeconds);
        const auto arc = astronomy::computeSolarIntervalArcParameters(orbit, startClock, durationSeconds);
        double dispatchMilliseconds = 0.0;
        if (!dispatchAndDownload(durationSeconds, &dispatchMilliseconds)) {
            return false;
        }

        const double normalIncidenceDose = arc.solarConstantWattsPerSquareMeter * waterAbsorptivity * durationSeconds;
        const double observed = (readAbsorbedDepthEnthalpy(after[probeCell]) -
            readAbsorbedDepthEnthalpy(before[probeCell])) * volumetricHeatCapacity / normalIncidenceDose;
        const double expected = direction.coordinateY * std::sin(obliquityDegrees * radiansPerDegree) *
            polarDoseCase.meanPositiveSine;
        const double reported = after[probeCell].incomingShortwaveFluxWattsPerSquareMeter * durationSeconds /
            normalIncidenceDose;
        const bool casePassed = std::abs(arc.totalDeltaHourAngleRadians - polarDoseCase.hourAngleSweepRadians) <= 1.0e-7 &&
            std::abs(arc.deltaOrbitalLongitudeRadians / testCase.longitudeSpanRadians - 1.0) < 1.0e-12 &&
            std::abs(observed - expected) <= doseTolerance && std::abs(observed - reported) < 0.00001;
        std::printf(
            "[test-gpu] #%d %.2f orbits from %+.6f rad: normalized dose %.7f / %.7f expected, "
            "hour angle sweep %.2e rad, dispatch fence %.2f ms (%s)\n",
            polarDoseCase.hourAngleSweepRadians == 0.0 ? 341 : 340,
            polarDoseCase.orbitCount, polarDoseCase.startLongitudeRadians, observed, expected,
            arc.totalDeltaHourAngleRadians, dispatchMilliseconds, casePassed ? "PASS" : "FAIL"
        );
        passed &= casePassed;
        before.swap(after);
    }
    return passed;
}

} // namespace derivean::application::test
