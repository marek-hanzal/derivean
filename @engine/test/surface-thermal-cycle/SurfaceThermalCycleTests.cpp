#include "surface-thermal-cycle/SurfaceThermalCycleTests.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-inspection/fn/BuildSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/BuildSurfaceThermalCycleContext.hpp"
#include "surface-session/fn/SampleSurfaceExplorerGroundReadings.hpp"
#include "surface-thermal-cycle/SurfaceThermalCycleHarmonicChecks.hpp"
#include "surface-thermal-cycle/SurfaceThermalCycleRegimeChecks.hpp"
#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycleFromRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceThermalCycle;

[[nodiscard]] bool doublesBitwiseEqual(double left, double right) noexcept {
    return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

[[nodiscard]] bool thermalCycleStatesBitwiseEqual(const SurfaceThermalCycleState& left,
                                                  const SurfaceThermalCycleState& right) noexcept {
    return doublesBitwiseEqual(left.annualMeanSurfaceTemperatureKelvin, right.annualMeanSurfaceTemperatureKelvin) &&
           doublesBitwiseEqual(left.seasonalTemperatureOffsetKelvin, right.seasonalTemperatureOffsetKelvin) &&
           doublesBitwiseEqual(left.diurnalTemperatureOffsetKelvin, right.diurnalTemperatureOffsetKelvin) &&
           doublesBitwiseEqual(left.eclipseTemperatureOffsetKelvin, right.eclipseTemperatureOffsetKelvin) &&
           doublesBitwiseEqual(left.dailyMeanSurfaceTemperatureKelvin, right.dailyMeanSurfaceTemperatureKelvin) &&
           doublesBitwiseEqual(left.instantaneousSurfaceTemperatureKelvin,
                               right.instantaneousSurfaceTemperatureKelvin) &&
           doublesBitwiseEqual(left.diurnalTemperatureRangeKelvin, right.diurnalTemperatureRangeKelvin) &&
           doublesBitwiseEqual(left.fluidSeasonalTemperatureOffsetKelvin, right.fluidSeasonalTemperatureOffsetKelvin) &&
           doublesBitwiseEqual(left.fluidDiurnalTemperatureOffsetKelvin, right.fluidDiurnalTemperatureOffsetKelvin) &&
           doublesBitwiseEqual(left.seasonalPhaseLagSeconds, right.seasonalPhaseLagSeconds) &&
           doublesBitwiseEqual(left.diurnalPhaseLagSeconds, right.diurnalPhaseLagSeconds) &&
           doublesBitwiseEqual(left.precipitationSolidFraction, right.precipitationSolidFraction) &&
           doublesBitwiseEqual(left.surfaceFrostPotential, right.surfaceFrostPotential) &&
           doublesBitwiseEqual(left.seasonalFreezingElevationShiftMeters, right.seasonalFreezingElevationShiftMeters) &&
           doublesBitwiseEqual(left.seasonalSurfaceFluidFreezeFraction, right.seasonalSurfaceFluidFreezeFraction) &&
           doublesBitwiseEqual(left.surfaceCryosphereMeltPotential, right.surfaceCryosphereMeltPotential);
}

[[nodiscard]] bool verifyBitwiseDeterminismAndLiveReliefIntegration() {
    core::WorkQueue workQueue{2U};
    planetRun::Configuration configuration{};
    configuration.seed = sandboxPlanet::defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = sandboxPlanet::defaultSandboxStepCount;
    configuration.targetStep = sandboxPlanet::defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = sandboxPlanet::defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = planetRun::PlanetInitializationMode::SandboxShowcase;

    auto initialized = planetRun::PlanetModel::initialize(configuration, 1U, {}, workQueue);
    if (!initialized) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: Sandbox planet init failed: %s\n",
                     initialized.error().c_str());
        return false;
    }
    const auto& snapshot = **initialized;
    auto relief = surfaceExplorer::prepareSurfaceRelief(snapshot, nullptr, &workQueue);
    if (!relief) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: prepareSurfaceRelief failed\n");
        return false;
    }

    // Pick the deterministic northern mid-latitude continental plateau island (26°N, 72°E) on the Sandbox relief.
    const auto siteCore = simulation::sphere::computeDirectionFromGeographicDegrees(26.0, 72.0);
    const glm::dvec3 siteDirection =
        glm::normalize(glm::dvec3{siteCore.coordinateX, siteCore.coordinateY, siteCore.coordinateZ});
    auto explorer = surfaceExplorer::placeSurfaceExplorer(siteDirection);
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    surfaceExplorer::settleSurfaceLanding(explorer, radiusMeters, *relief);

    const auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
    const auto sampleTime = snapshot.sample->time;
    // Find local solar noon and local midnight offsets near June solstice (+105 d from March equinox) and December
    // solstice (+288 d from March equinox) by scanning across one solar day.
    const auto findElapsedForExtremeSun = [&](double seasonalOffsetDays, bool findNoon) noexcept {
        const double baseOffsetSeconds = seasonalOffsetDays * earthReferenceSolarDaySeconds;
        double bestElapsed = baseOffsetSeconds;
        double bestDot = findNoon ? -2.0 : 2.0;
        for (int hour = 0; hour < 24; ++hour) {
            const double candidateElapsed = baseOffsetSeconds + static_cast<double>(hour) * 3'600.0;
            const auto context = surfaceSession::buildSurfaceThermalCycleContext(
                sampleTime, candidateElapsed, explorer, relief.get(), radiusMeters, configuration.seed, std::nullopt,
                std::nullopt, orbitConfiguration);
            const auto& sun = context.astronomy.sunDirectionUnit;
            const double dot = siteDirection.x * sun.coordinateX + siteDirection.y * sun.coordinateY +
                               siteDirection.z * sun.coordinateZ;
            if ((findNoon && dot > bestDot) || (!findNoon && dot < bestDot)) {
                bestDot = dot;
                bestElapsed = candidateElapsed;
            }
        }
        return bestElapsed;
    };

    const double summerNoonElapsed = findElapsedForExtremeSun(115.0, true);
    const double summerMidnightElapsed = findElapsedForExtremeSun(115.0, false);
    const double winterMidnightElapsed = findElapsedForExtremeSun(295.0, false);

    const auto summerNoonContext = surfaceSession::buildSurfaceThermalCycleContext(
        sampleTime, summerNoonElapsed, explorer, relief.get(), radiusMeters, configuration.seed, std::nullopt,
        std::nullopt, orbitConfiguration);
    const auto summerMidnightContext = surfaceSession::buildSurfaceThermalCycleContext(
        sampleTime, summerMidnightElapsed, explorer, relief.get(), radiusMeters, configuration.seed, std::nullopt,
        std::nullopt, orbitConfiguration);
    const auto winterMidnightContext = surfaceSession::buildSurfaceThermalCycleContext(
        sampleTime, winterMidnightElapsed, explorer, relief.get(), radiusMeters, configuration.seed, std::nullopt,
        std::nullopt, orbitConfiguration);

    const auto summerNoonReadings = surfaceSession::sampleSurfaceExplorerGroundReadings(
        relief.get(), explorer, radiusMeters, &snapshot, &summerNoonContext);
    const auto summerNoonReplay = surfaceSession::sampleSurfaceExplorerGroundReadings(
        relief.get(), explorer, radiusMeters, &snapshot, &summerNoonContext);
    const auto summerMidnightReadings = surfaceSession::sampleSurfaceExplorerGroundReadings(
        relief.get(), explorer, radiusMeters, &snapshot, &summerMidnightContext);
    const auto winterMidnightReadings = surfaceSession::sampleSurfaceExplorerGroundReadings(
        relief.get(), explorer, radiusMeters, &snapshot, &winterMidnightContext);

    if (!thermalCycleStatesBitwiseEqual(summerNoonReadings.thermalCycle, summerNoonReplay.thermalCycle)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: replay state is not bitwise identical\n");
        return false;
    }
    if (!summerNoonReadings.thermalCycleActive || !summerMidnightReadings.thermalCycleActive ||
        !winterMidnightReadings.thermalCycleActive) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: thermalCycleActive flag not set\n");
        return false;
    }
    if (!(summerNoonReadings.surfaceSkinTemperatureKelvin >
          summerMidnightReadings.surfaceSkinTemperatureKelvin + 2.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: noon=%.2f K not warmer than midnight=%.2f K\n",
                     summerNoonReadings.surfaceSkinTemperatureKelvin,
                     summerMidnightReadings.surfaceSkinTemperatureKelvin);
        return false;
    }
    if (!(summerMidnightReadings.thermalCycle.dailyMeanSurfaceTemperatureKelvin >
          winterMidnightReadings.thermalCycle.dailyMeanSurfaceTemperatureKelvin + 8.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: summer mean=%.2f K not warmer than winter mean=%.2f K\n",
                     summerMidnightReadings.thermalCycle.dailyMeanSurfaceTemperatureKelvin,
                     winterMidnightReadings.thermalCycle.dailyMeanSurfaceTemperatureKelvin);
        return false;
    }

    surfaceInspection::SurfacePointInspectionQuery inspectionQuery{};
    inspectionQuery.targetKind = surfaceInspection::SurfaceInspectionTargetKind::GeographicPoint;
    inspectionQuery.explorer = explorer;
    inspectionQuery.planetRadiusMeters = radiusMeters;
    inspectionQuery.latitudeDegrees = 26.0;
    inspectionQuery.longitudeDegrees = 72.0;
    inspectionQuery.thermalCycleContext = summerNoonContext;
    const auto summerReport = surfaceInspection::buildSurfacePointInspectionReport(inspectionQuery, relief.get());
    inspectionQuery.thermalCycleContext = winterMidnightContext;
    const auto winterReport = surfaceInspection::buildSurfacePointInspectionReport(inspectionQuery, relief.get());
    if (!summerReport.hit || !summerReport.material.thermalCycleActive || !winterReport.hit ||
        !winterReport.material.thermalCycleActive ||
        !(summerReport.material.temperatureKelvin > winterReport.material.temperatureKelvin + 10.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: inspection report summer=%.2f K winter=%.2f K\n",
                     summerReport.material.temperatureKelvin, winterReport.material.temperatureKelvin);
        return false;
    }
    const auto overlayContent = surfaceInspection::formatSurfacePointInspectionOverlayContent(summerReport);
    const std::string inspectionJson = surfaceInspection::formatSurfacePointInspectionJson(summerReport);
    if (overlayContent.materialAndStateMarkup.find("T / P") == std::string::npos ||
        overlayContent.materialAndStateMarkup.find('S') == std::string::npos ||
        overlayContent.materialAndStateMarkup.find('D') == std::string::npos ||
        inspectionJson.find("\"seasonalTemperatureOffsetKelvin\"") == std::string::npos ||
        inspectionJson.find("\"diurnalTemperatureOffsetKelvin\"") == std::string::npos) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: formatted inspection report missing thermal cycle fields\n");
        return false;
    }
    return true;
}

} // namespace

bool checkSurfaceThermalCycle() {
    if (!surfaceThermalCycleChecks::verifyZeroMeanHarmonicConservation()) {
        return false;
    }
    if (!surfaceThermalCycleChecks::verifyDiurnalThermalInertiaAndCloudBraking()) {
        return false;
    }
    if (!surfaceThermalCycleChecks::verifySeasonalAstronomyAndPhaseLag()) {
        return false;
    }
    if (!surfaceThermalCycleChecks::verifyCryosphereCouplingAndExtremeRegimes()) {
        return false;
    }
    if (!verifyBitwiseDeterminismAndLiveReliefIntegration()) {
        return false;
    }
    std::printf(
        "  [surface-thermal-cycle] zero-mean, diurnal DTR/cloud, seasonal lag, cryosphere, relief integration PASS\n");
    return true;
}

} // namespace derivean::engine::test
