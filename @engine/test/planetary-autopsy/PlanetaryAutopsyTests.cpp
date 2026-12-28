#include "planetary-autopsy/PlanetaryAutopsyTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"
#include "planetary-autopsy/PlanetaryAutopsyMaps.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <string_view>
#include <thread>

namespace derivean::engine::test {
namespace {

using namespace planetaryAutopsy;

[[nodiscard]] std::uint64_t readEnvironmentUnsignedInteger(const char* name, std::uint64_t defaultValue,
                                                           std::uint64_t minimumValue,
                                                           std::uint64_t maximumValue) noexcept {
    const char* rawValue = std::getenv(name);
    if (rawValue == nullptr || rawValue[0] == '\0') {
        return defaultValue;
    }
    const std::uint64_t parsed = std::strtoull(rawValue, nullptr, 10);
    return std::clamp(parsed, minimumValue, maximumValue);
}

[[nodiscard]] planetRun::Status waitUntilAutopsyTargetReached(planetRun::PlanetRun& run, std::uint64_t expectedStep,
                                                              int timeoutSeconds) {
    const auto started = std::chrono::steady_clock::now();
    const auto deadline = started + std::chrono::seconds(timeoutSeconds);
    auto lastLogTime = started;
    while (std::chrono::steady_clock::now() < deadline) {
        auto status = run.read();
        if (status.phase == planetRun::Phase::failed) {
            return status;
        }
        if (status.snapshot && status.phase == planetRun::Phase::paused && status.snapshot->sample &&
            status.snapshot->sample->time.step >= expectedStep) {
            return status;
        }
        const auto now = std::chrono::steady_clock::now();
        if (now - lastLogTime >= std::chrono::seconds(10)) {
            lastLogTime = now;
            const std::uint64_t currentStep =
                (status.snapshot && status.snapshot->sample) ? status.snapshot->sample->time.step : 0U;
            std::printf("  [planetary-autopsy] evolving step=%llu/%llu elapsed=%.1f s\n",
                        static_cast<unsigned long long>(currentStep), static_cast<unsigned long long>(expectedStep),
                        std::chrono::duration<double>(now - started).count());
            std::fflush(stdout);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    return run.read();
}

void printSeedAutopsyReport(const SeedAutopsyReport& report) {
    const auto& hypsometry = report.hypsometry;
    const auto& continents = report.continents;
    const auto& coherence = report.coherence;
    const auto& stamps = report.stampsAndSpikes;
    const auto& terrain = report.threeBandTerrain;
    std::printf("\n=== [planetary-autopsy] Seed %llu | L%u (%u cols) | age=%.1f Myr | evolve=%.2f s ===\n",
                static_cast<unsigned long long>(report.seed), report.subdivisionLevel, report.columnCount,
                report.planetaryAgeMillionYears, report.evolutionElapsedSeconds);
    std::printf("  [Hypsometry] seaLevel=%.1f m | land=%.1f%% shelf=%.1f%% ocean=%.1f%% | range=[%.0f, %.0f] m\n"
                "               oceanMode=%.0f+-%.0f m | landMode=%.0f+-%.0f m | sep=%.0f m | AshmanD=%.3f\n"
                "               slope=%.0f m/unit vs Gaussian=%.0f (ratio=%.2fx) | valleyToPeak=%.3f\n",
                hypsometry.referenceSeaLevelMeters, hypsometry.dryLandAreaFraction * 100.0,
                hypsometry.continentalShelfAreaFraction * 100.0, hypsometry.oceanicAreaFraction * 100.0,
                hypsometry.minimumElevationMeters, hypsometry.maximumElevationMeters, hypsometry.oceanModeMeanMeters,
                hypsometry.oceanModeStandardDeviationMeters, hypsometry.continentalModeMeanMeters,
                hypsometry.continentalModeStandardDeviationMeters, hypsometry.modalSeparationMeters,
                hypsometry.ashmanBimodalityIndex, hypsometry.continentalSlopeGradientMetersPerAreaUnit,
                hypsometry.unimodalGaussianSlopeMetersPerAreaUnit, hypsometry.slopeRatioOverGaussian,
                hypsometry.histogramValleyToPeakRatio);
    std::printf("  [Continents] (%s) connected=%u major=%u largest=%.1f%% | Q_areaWeighted=%.3f (range=[%.3f, %.3f])\n"
                "               coastlineFractalD=%.3f (R^2=%.3f across %.0f..%.0f km)\n"
                "               margins=(activeSubduction=%.1f%%, passive=%.1f%%) | domeRadiality=%.3f\n",
                continents.measuredOnFelsicPlatforms ? "felsicPlatforms" : "subaerialLand",
                continents.connectedLandmassCount, continents.majorContinentCount,
                continents.largestContinentAreaFraction * 100.0, continents.areaWeightedIsoperimetricQuotient,
                continents.minimumMajorIsoperimetricQuotient, continents.maximumMajorIsoperimetricQuotient,
                continents.coastlineFractalDimension, continents.coastlineFractalSquaredCorrelation,
                continents.minimumBoxScaleKilometers, continents.maximumBoxScaleKilometers,
                continents.activeSubductionMarginFraction * 100.0, continents.passiveMarginFraction * 100.0,
                continents.continentalDomeRadialityIndex);
    std::printf("  [Coherence]  mountainBelts=%.3f (med=%.3f, n=%u) | spreadingRidges=%.3f (med=%.3f, n=%u)\n"
                "               oceanicAgeStripes=%.3f (n=%u) | tectonicStrain=%.3f (n=%u) | isotropicNoise=%.3f\n",
                coherence.mountainBeltMeanCoherence, coherence.mountainBeltMedianCoherence,
                coherence.mountainBeltSampleCount, coherence.spreadingRidgeMeanCoherence,
                coherence.spreadingRidgeMedianCoherence, coherence.spreadingRidgeSampleCount,
                coherence.oceanicAgeGradientCoherence, coherence.oceanicAgeSampleCount,
                coherence.tectonicStrainBeltCoherence, coherence.tectonicStrainSampleCount,
                coherence.isotropicControlNoiseCoherence);
    std::printf("  [Stamps/Spk] volcanicProvinces=%u azimuthalAnisotropy=(mean=%.3f, min=%.3f)\n"
                "               survivingMacroCraters=%u maxRelief=%.1f m meanDegrad=%.3f craterAnisotropy=%.3f\n"
                "               isolatedSpikes=%u worstOutlier=(col=%u lat=%.2f lon=%.2f elev=%.0f m delta=%+.0f m)\n"
                "               worstBorehole=%s\n",
                stamps.volcanicProvinceCount, stamps.volcanicMeanAzimuthalAnisotropy,
                stamps.volcanicMinimumAzimuthalAnisotropy, stamps.survivingMacroCraterCount,
                stamps.maximumSurvivingCraterReliefMeters, stamps.meanSurvivingCraterDegradationFraction,
                stamps.matureCraterMeanAzimuthalAnisotropy, stamps.isolatedSpikeCount, stamps.worstSpikeColumnIndex,
                stamps.worstSpikeLatitudeDegrees, stamps.worstSpikeLongitudeDegrees, stamps.worstSpikeElevationMeters,
                stamps.worstSpikeNeighborDeltaMeters, stamps.worstSpikeBoreholeSummary.c_str());
    std::printf("  [3-Band 3D]  smoothSlope=(lat=%.2f lon=%.2f elev=%.0f m grad=%.3f) maxRes=%.4f m "
                "fftPeakRatio=%.2f terraceSteps=%u voxelStairs=%u (verts=%u transect=%u)\n"
                "               seam3kmGap=%.4f m | seam65.5kmGap=%.4f m | bandC150kmRetention=%.1f%%\n"
                "               peakSite=(lat=%.2f lon=%.2f elev=%.0f m) outcropSite=(lat=%.2f lon=%.2f elev=%.0f m)\n",
                terrain.smoothSlopeLatitudeDegrees, terrain.smoothSlopeLongitudeDegrees,
                terrain.smoothSlopeElevationMeters, terrain.smoothSlopeGradient,
                terrain.bandASmoothSlopeMaximumResidualMeters, terrain.bandASecondDifferencePeriodicPeakRatio,
                terrain.bandAContourTerraceStepCount, terrain.bandAVoxelStairCount, terrain.bandASmoothVertexCount,
                terrain.bandASmoothTransectSampleCount, terrain.bandABThreeKilometerSeamMaximumGapMeters,
                terrain.bandBCSixtyFiveKilometerSeamMaximumGapMeters, terrain.bandCHorizonPeakRetentionFraction * 100.0,
                terrain.mountainPeakLatitudeDegrees, terrain.mountainPeakLongitudeDegrees,
                terrain.mountainPeakElevationMeters, terrain.outcropLatitudeDegrees, terrain.outcropLongitudeDegrees,
                terrain.outcropElevationMeters);
    std::fflush(stdout);
}

[[nodiscard]] bool evaluateAndExportSnapshot(const planetRun::Snapshot& snapshot, std::uint64_t seed,
                                             double evolutionSeconds, const std::filesystem::path& outputDirectory,
                                             core::WorkQueue& workQueue, SeedAutopsyReport& reportOut) {
    const auto surfaceRelief = surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!surfaceRelief || !surfaceRelief->planetaryCells || !snapshot.columns() || !snapshot.sample) {
        std::fprintf(stderr, "[planetary-autopsy] FAIL: prepareSurfaceRelief failed for Seed %llu\n",
                     static_cast<unsigned long long>(seed));
        return false;
    }
    const auto& columns = *snapshot.columns();
    const auto& planetary = *surfaceRelief->planetaryCells;
    constexpr double secondsPerMillionYears = 1.0e6 * simulation::chronology::secondsPerJulianYear;
    reportOut.seed = seed;
    reportOut.subdivisionLevel = columns.parameters.subdivisionLevel;
    reportOut.columnCount = columns.columnCount();
    reportOut.planetaryAgeMillionYears = snapshot.sample->time.elapsedSeconds.toDouble() / secondsPerMillionYears;
    reportOut.evolutionElapsedSeconds = evolutionSeconds;
    reportOut.hypsometry = computeHypsometricBimodalityMetrics(columns, planetary);
    reportOut.continents = computeContinentCoastlineMetrics(columns, planetary);
    reportOut.coherence = computeOrogenicRidgeCoherenceMetrics(columns, planetary);
    reportOut.stampsAndSpikes = computeRadialStampAndSpikeMetrics(columns, planetary);
    reportOut.threeBandTerrain = computeThreeBandTerrainAuditMetrics(columns, *surfaceRelief, &workQueue);

    const bool mapsExported = exportPlanetaryAutopsyMaps(columns, planetary, reportOut, outputDirectory, &workQueue);
    printSeedAutopsyReport(reportOut);

    const auto& terrain = reportOut.threeBandTerrain;
    const bool finiteMetrics = std::isfinite(reportOut.hypsometry.ashmanBimodalityIndex) &&
                               std::isfinite(reportOut.continents.coastlineFractalDimension) &&
                               std::isfinite(reportOut.coherence.mountainBeltMeanCoherence);
    const bool threeBandClean =
        terrain.bandASmoothVertexCount >= 32U && terrain.bandASmoothTransectSampleCount >= 32U &&
        terrain.bandAContourTerraceStepCount == 0U && terrain.bandAVoxelStairCount == 0U &&
        terrain.bandASmoothSlopeMaximumResidualMeters < 0.15 && terrain.bandASecondDifferencePeriodicPeakRatio < 12.0 &&
        terrain.bandABThreeKilometerSeamMaximumGapMeters < 0.50 &&
        terrain.bandBCSixtyFiveKilometerSeamMaximumGapMeters < 0.05;
    if (!mapsExported || !finiteMetrics || !threeBandClean) {
        std::fprintf(stderr, "[planetary-autopsy] FAIL Seed %llu (maps=%d finite=%d 3band=%d)\n",
                     static_cast<unsigned long long>(seed), mapsExported ? 1 : 0, finiteMetrics ? 1 : 0,
                     threeBandClean ? 1 : 0);
        return false;
    }
    return true;
}

[[nodiscard]] bool auditSingleSeed(std::uint64_t seed, unsigned subdivisionLevel, std::uint64_t stepCount,
                                   std::uint64_t targetStep, std::uint64_t secondTargetStep,
                                   const std::filesystem::path& outputDirectory, core::WorkQueue& workQueue) {
    planetRun::PlanetRun run;
    planetRun::Configuration configuration{
        .seed = seed, .surfaceRefinements = subdivisionLevel, .stepCount = stepCount, .targetStep = targetStep};
    const auto startTime = std::chrono::steady_clock::now();
    if (!run.start(configuration)) {
        return false;
    }
    const auto status = waitUntilAutopsyTargetReached(run, targetStep, 600);
    const double evolutionSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
    if (!status.snapshot || status.phase != planetRun::Phase::paused) {
        return false;
    }
    SeedAutopsyReport firstReport{};
    bool passed =
        evaluateAndExportSnapshot(*status.snapshot, seed, evolutionSeconds, outputDirectory, workQueue, firstReport);
    if (passed && secondTargetStep > targetStep && secondTargetStep <= stepCount) {
        const auto secondStart = std::chrono::steady_clock::now();
        if (!run.runTo(secondTargetStep)) {
            return false;
        }
        const auto secondStatus = waitUntilAutopsyTargetReached(run, secondTargetStep, 600);
        const double totalSeconds =
            evolutionSeconds + std::chrono::duration<double>(std::chrono::steady_clock::now() - secondStart).count();
        if (!secondStatus.snapshot || secondStatus.phase != planetRun::Phase::paused) {
            return false;
        }
        SeedAutopsyReport secondReport{};
        passed = evaluateAndExportSnapshot(*secondStatus.snapshot, seed, totalSeconds,
                                           outputDirectory / ("step_" + std::to_string(secondTargetStep)), workQueue,
                                           secondReport);
    }
    return passed;
}

} // namespace

bool checkPlanetaryAutopsy() {
    const char* outputEnvironment = std::getenv("DERIVEAN_AUTOPSY_OUT");
    const std::filesystem::path outputDirectory = (outputEnvironment != nullptr && outputEnvironment[0] != '\0')
                                                      ? std::filesystem::path(outputEnvironment)
                                                      : std::filesystem::path(".out/playwright/autopsy-580");
    std::filesystem::create_directories(outputDirectory);

    const auto subdivisionLevel =
        static_cast<unsigned>(readEnvironmentUnsignedInteger("DERIVEAN_AUTOPSY_LEVEL", 4U, 4U, 6U));
    const std::uint64_t stepCount = readEnvironmentUnsignedInteger("DERIVEAN_AUTOPSY_STEPS", 457U, 20U, 4568U);
    const std::uint64_t targetStep =
        readEnvironmentUnsignedInteger("DERIVEAN_AUTOPSY_TARGET_STEP", 50U, 10U, stepCount);
    const std::uint64_t secondTargetStep =
        readEnvironmentUnsignedInteger("DERIVEAN_AUTOPSY_SECOND_TARGET_STEP", 0U, 0U, stepCount);
    const std::uint64_t controlSeed =
        readEnvironmentUnsignedInteger("DERIVEAN_AUTOPSY_CONTROL_SEED", 13U, 0U, 1'000'000U);

    core::WorkQueue workQueue(4U);
    bool allPassed =
        auditSingleSeed(42U, subdivisionLevel, stepCount, targetStep, secondTargetStep, outputDirectory, workQueue);
    if (controlSeed != 0U) {
        allPassed &= auditSingleSeed(controlSeed, subdivisionLevel, stepCount, targetStep, secondTargetStep,
                                     outputDirectory, workQueue);
    }
    std::printf("[planetary-autopsy] maps exported to %s | overall=%s\n", outputDirectory.string().c_str(),
                allPassed ? "PASS" : "FAIL");
    return allPassed;
}

} // namespace derivean::engine::test
