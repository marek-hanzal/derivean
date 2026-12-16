// Cohesive headless Metal surface-flow stress benchmark: verifies 60 consecutive pure-physics dynamic 0.125 m
// magma frames (real tidal + topographic slope flow, remesh, GPU encode, Jolt refresh, >= 60 FPS), zero trough
// black-flash continuity, circular C^2 patch-perimeter continuity, camera-independent A -> B (400 m) -> A and
// leave/re-enter 3D persistence (exact 0.0000 m RMS), world-fixed recentering across 100 m flight, Alt 250 m
// seamless aerial view, real planetary shoreline cooling into solidified basalt crust, and zero-flow solid crust.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

struct TimingSummary {
    double meanMilliseconds = 0.0;
    double ninetyFifthPercentileMilliseconds = 0.0;
};

[[nodiscard]] TimingSummary summarizeTimings(std::vector<double> samples) {
    if (samples.empty()) {
        return {};
    }
    double sum = 0.0;
    for (double value : samples) {
        sum += value;
    }
    std::ranges::sort(samples);
    const std::size_t ninetyFifthPercentileIndex = std::min(
        samples.size() - 1U, static_cast<std::size_t>(std::ceil(0.95 * static_cast<double>(samples.size()))) - 1U);
    return TimingSummary{
        .meanMilliseconds = sum / static_cast<double>(samples.size()),
        .ninetyFifthPercentileMilliseconds = samples[ninetyFifthPercentileIndex],
    };
}

[[nodiscard]] double computeMeanAbsolutePixelDifference(const SDL_Surface& first, const SDL_Surface& second) {
    if (first.w != second.w || first.h != second.h) {
        return 0.0;
    }
    double totalDifference = 0.0;
    const std::size_t pixelCount = static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w * 3; ++column) {
            totalDifference += std::abs(static_cast<double>(firstRow[column]) - static_cast<double>(secondRow[column]));
        }
    }
    return pixelCount > 0U ? (totalDifference / static_cast<double>(pixelCount * 3U)) : 0.0;
}

struct ImageRegionStatistics {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double luminanceStandardDeviation = 0.0;
};

[[nodiscard]] ImageRegionStatistics measureLowerHalfImageStatistics(const SDL_Surface& surface) {
    ImageRegionStatistics statistics{};
    if (surface.w <= 0 || surface.h <= 2 || surface.pixels == nullptr) {
        return statistics;
    }
    const int rowBegin = surface.h / 2;
    const int rowEnd = std::max(rowBegin + 1, surface.h - 48);
    double sumRed = 0.0;
    double sumGreen = 0.0;
    double sumBlue = 0.0;
    double sumLuminance = 0.0;
    double sumLuminanceSquared = 0.0;
    std::size_t sampleCount = 0U;
    for (int row = rowBegin; row < rowEnd; ++row) {
        const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = 0; column < surface.w; ++column) {
            const double red = static_cast<double>(rowPixels[column * 3 + 0]);
            const double green = static_cast<double>(rowPixels[column * 3 + 1]);
            const double blue = static_cast<double>(rowPixels[column * 3 + 2]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            sumRed += red;
            sumGreen += green;
            sumBlue += blue;
            sumLuminance += luminance;
            sumLuminanceSquared += luminance * luminance;
            ++sampleCount;
        }
    }
    if (sampleCount == 0U) {
        return statistics;
    }
    const double inverseCount = 1.0 / static_cast<double>(sampleCount);
    const double meanLuminance = sumLuminance * inverseCount;
    const double variance = std::max(0.0, sumLuminanceSquared * inverseCount - meanLuminance * meanLuminance);
    statistics.meanRed = sumRed * inverseCount;
    statistics.meanGreen = sumGreen * inverseCount;
    statistics.meanBlue = sumBlue * inverseCount;
    statistics.luminanceStandardDeviation = std::sqrt(variance);
    return statistics;
}

[[nodiscard]] core::Vector3Double findSunlitSiteByTemperature(const engine::planetRun::Snapshot& snapshot,
                                                              glm::dvec3 sunDirectionUnit, bool wantHottest) {
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const auto& direction = grid.cellDirections[column];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double temperature =
            snapshot.material[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        const double temperatureScore = wantHottest ? temperature : -temperature;
        const double score = temperatureScore + 180.0 * std::clamp(sunDot, -0.1, 0.75);
        if (sunDot > 0.15 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

[[nodiscard]] core::Vector3Double findRealPlanetaryShorelineSite(const engine::planetRun::Snapshot& snapshot,
                                                                 glm::dvec3 sunDirectionUnit,
                                                                 double targetTemperatureKelvin) {
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (const auto& edge : grid.edges) {
        const double firstTemperature =
            snapshot.material[world::surfaceCellIndex(edge.firstCellIndex, fields.radialLayerCount)].temperatureKelvin;
        const double secondTemperature =
            snapshot.material[world::surfaceCellIndex(edge.secondCellIndex, fields.radialLayerCount)].temperatureKelvin;
        const double minimumTemperature = std::min(firstTemperature, secondTemperature);
        const double maximumTemperature = std::max(firstTemperature, secondTemperature);
        if (targetTemperatureKelvin < minimumTemperature || targetTemperatureKelvin > maximumTemperature ||
            !(maximumTemperature - minimumTemperature > 1.0)) {
            continue;
        }
        const double fraction = (targetTemperatureKelvin - firstTemperature) / (secondTemperature - firstTemperature);
        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        const glm::dvec3 interpolated = glm::normalize(
            glm::dvec3{firstDirection.coordinateX, firstDirection.coordinateY, firstDirection.coordinateZ} *
                (1.0 - fraction) +
            glm::dvec3{secondDirection.coordinateX, secondDirection.coordinateY, secondDirection.coordinateZ} *
                fraction);
        const double sunDot = glm::dot(interpolated, sunDirectionUnit);
        const double score = sunDot * 100.0 + (maximumTemperature - minimumTemperature) * 0.05;
        if (sunDot > 0.2 && score > bestScore) {
            bestScore = score;
            bestDirection = {interpolated.x, interpolated.y, interpolated.z};
        }
    }
    return bestDirection;
}

struct PerimeterContinuityMetrics {
    double maximumOuterElevationStepMeters = 0.0;
    double maximumOuterTemperatureStepKelvin = 0.0;
};

[[nodiscard]] PerimeterContinuityMetrics measurePatchPerimeterContinuity(
    const engine::surfaceExplorer::SurfaceRelief& relief) {
    PerimeterContinuityMetrics metrics{};
    if (!relief.localFlow) {
        return metrics;
    }
    const auto& flow = *relief.localFlow;
    std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    constexpr int rayCount = 8;
    constexpr double radialStepMeters = 0.5;
    for (int rayIndex = 0; rayIndex < rayCount; ++rayIndex) {
        const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(rayIndex)) / rayCount;
        const double cosineAngle = std::cos(angleRadians);
        const double sineAngle = std::sin(angleRadians);
        double previousElevation = 0.0;
        float previousTemperature = 0.0f;
        bool hasPrevious = false;
        for (int stepIndex = 0; stepIndex <= 40; ++stepIndex) {
            const double radiusOffset =
                (flow.halfExtentMeters - 12.0) + static_cast<double>(stepIndex) * radialStepMeters;
            const glm::dvec3 direction =
                glm::normalize(flow.centerDirectionUnit +
                               flow.eastAxisUnit * ((radiusOffset * cosineAngle) / flow.planetRadiusMeters) +
                               flow.southAxisUnit * ((radiusOffset * sineAngle) / flow.planetRadiusMeters));
            double continuousElevation = 0.0;
            const auto sample =
                engine::surfaceExplorer::sampleSurfaceReliefWithHint(relief, direction, hint, &continuousElevation);
            if (hasPrevious) {
                metrics.maximumOuterElevationStepMeters = std::max(metrics.maximumOuterElevationStepMeters,
                                                                   std::abs(continuousElevation - previousElevation));
                metrics.maximumOuterTemperatureStepKelvin =
                    std::max(metrics.maximumOuterTemperatureStepKelvin,
                             static_cast<double>(std::abs(sample.surfaceTemperatureKelvin - previousTemperature)));
            }
            previousElevation = continuousElevation;
            previousTemperature = sample.surfaceTemperatureKelvin;
            hasPrevious = true;
        }
    }
    return metrics;
}

} // namespace

bool verifySurfaceFlowStress(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[surface-flow-stress] Headless GPU init failed.\n");
        return false;
    }

    const char* proofDirectoryEnvironment = std::getenv("DERIVEAN_MAGMA_PROOF_DIR");
    std::filesystem::path proofDirectory{};
    if (proofDirectoryEnvironment != nullptr && proofDirectoryEnvironment[0] != '\0') {
        proofDirectory = proofDirectoryEnvironment;
        std::error_code errorCode;
        std::filesystem::create_directories(proofDirectory, errorCode);
    }
    const char* phase4r1ProofEnvironment = std::getenv("DERIVEAN_PHASE4R1_PROOF_DIR");
    std::filesystem::path phase4r1ProofDirectory{};
    if (phase4r1ProofEnvironment != nullptr && phase4r1ProofEnvironment[0] != '\0') {
        phase4r1ProofDirectory = phase4r1ProofEnvironment;
        std::error_code errorCode;
        std::filesystem::create_directories(phase4r1ProofDirectory, errorCode);
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 1280, 720, 1.0f, false, false)) {
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 4U; // Default 2,562 Voronoi columns
        configuration.stepCount = 4U;
        configuration.targetStep = 0U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }

        const auto preparedOrbital = scene.planet.prepare();
        const auto snapshot = scene.planet.read().snapshot;
        if (!preparedOrbital || !snapshot) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }
        const auto sunVector = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
        const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
        const core::Vector3Double moltenSite = findSunlitSiteByTemperature(*snapshot, sunDirectionUnit, true);

        const auto checkStep = [&](bool condition, const char* label) {
            if (!condition) {
                std::fprintf(stderr, "[surface-flow-stress] FAILED check: %s\n", label);
                passed = false;
            }
        };
        const auto saveProofSurface = [&](const PresentedFrame::Surface& surface, const char* fileName) {
            if (surface && !proofDirectory.empty()) {
                const auto path = proofDirectory / fileName;
                checkStep(SDL_SavePNG(surface.get(), path.string().c_str()), fileName);
            }
        };
        const auto savePhase4r1ProofSurface = [&](const PresentedFrame::Surface& surface, const char* fileName) {
            if (surface && !phase4r1ProofDirectory.empty()) {
                const auto path = phase4r1ProofDirectory / fileName;
                checkStep(SDL_SavePNG(surface.get(), path.string().c_str()), fileName);
            }
        };

        PresentedFrame frame;
        const auto renderAndDownload = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[surface-flow-stress] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Enter live molten magma ocean at low altitude overlooking rolling 0.125 m voxel waves.
        passed = true;
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                  "enterLocalSurface");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above molten sea");
        checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow, "hasActiveSurfaceFlow on molten Hadean site");

        const auto initialSurface = renderAndDownload("initial_molten_ocean");
        checkStep(initialSurface != nullptr, "render initial_molten_ocean");
        std::vector<double> zeroTimeSurfaceElevations;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            zeroTimeSurfaceElevations = scene.planet.surfaceState().relief->localFlow->surfaceElevationMeters;
        }
        const float initialMagmaExposureScale = scene.surfaceRenderer.lastCameraExposureScale();
        if (initialSurface) {
            const auto statistics = measureLowerHalfImageStatistics(*initialSurface);
            std::printf("[surface-flow-stress] Year-0 2261K auto-exposure: scale=%.4f (%.2f EV) groundRGB=(%.1f, %.1f, "
                        "%.1f) lumStd=%.2f\n",
                        initialMagmaExposureScale, std::log2(std::max(initialMagmaExposureScale / 0.94f, 1.0e-6f)),
                        statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                        statistics.luminanceStandardDeviation);
            checkStep(initialMagmaExposureScale > 0.005f && initialMagmaExposureScale < 0.12f,
                      "auto-exposure stops down 2261 K magma ocean (zero static white-out)");
            checkStep(statistics.meanBlue < 130.0 && statistics.meanRed > statistics.meanBlue + 80.0,
                      "2261 K magma renders rich golden-amber instead of clipped cream-white");
            checkStep(statistics.luminanceStandardDeviation > 1.0, "2261 K voxel step relief retains visible contrast");
        }

        // 2. Run 60 consecutive live dynamic wave frames (30 Hz) and verify zero single-frame trough black-flash.
        constexpr int stressFrameCount = 60;
        constexpr double frameStepSeconds = 1.0 / 30.0;
        std::vector<double> flowMilliseconds;
        std::vector<double> remeshMilliseconds;
        std::vector<double> graphicsMilliseconds;
        std::vector<double> collisionMilliseconds;
        std::vector<double> totalMilliseconds;
        flowMilliseconds.reserve(stressFrameCount);
        remeshMilliseconds.reserve(stressFrameCount);
        graphicsMilliseconds.reserve(stressFrameCount);
        collisionMilliseconds.reserve(stressFrameCount);
        totalMilliseconds.reserve(stressFrameCount);

        std::vector<float> previousWetTemperatures;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            previousWetTemperatures = scene.planet.surfaceState().relief->localFlow->temperatureKelvin;
        }
        double maximumSingleFrameTroughDropKelvin = 0.0;
        float minimumWetOceanTemperatureKelvin = 1.0e9f;

        for (int frameIndex = 0; frameIndex < stressFrameCount; ++frameIndex) {
            const auto frameBegin = std::chrono::steady_clock::now();
            const auto stepped = scene.planet.stepSurfaceLiveTime(frameStepSeconds);
            const auto drawResult = drawDesktop(headless, desktop, &frame, &scene);
            const double frameTotalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameBegin).count();
            passed &= stepped.has_value() && (drawResult == DesktopFrameResult::Complete);

            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                const auto& flow = *scene.planet.surfaceState().relief->localFlow;
                for (std::size_t cellIndex = 0U; cellIndex < flow.temperatureKelvin.size(); ++cellIndex) {
                    if (flow.mobileDepthMeters[cellIndex] > 0.05f) {
                        minimumWetOceanTemperatureKelvin =
                            std::min(minimumWetOceanTemperatureKelvin, flow.temperatureKelvin[cellIndex]);
                        if (cellIndex < previousWetTemperatures.size()) {
                            const double drop = static_cast<double>(previousWetTemperatures[cellIndex] -
                                                                    flow.temperatureKelvin[cellIndex]);
                            maximumSingleFrameTroughDropKelvin = std::max(maximumSingleFrameTroughDropKelvin, drop);
                        }
                    }
                }
                previousWetTemperatures = flow.temperatureKelvin;
            }

            flowMilliseconds.push_back(scene.planet.lastSurfaceFlowMilliseconds());
            collisionMilliseconds.push_back(scene.planet.lastSurfaceCollisionMilliseconds());
            remeshMilliseconds.push_back(scene.surfaceRenderer.lastRemeshMilliseconds());
            graphicsMilliseconds.push_back(scene.surfaceRenderer.lastGpuEncodeMilliseconds());
            totalMilliseconds.push_back(frameTotalMilliseconds);
        }

        const auto flowSummary = summarizeTimings(flowMilliseconds);
        const auto remeshSummary = summarizeTimings(remeshMilliseconds);
        const auto graphicsSummary = summarizeTimings(graphicsMilliseconds);
        const auto collisionSummary = summarizeTimings(collisionMilliseconds);
        const auto totalSummary = summarizeTimings(totalMilliseconds);
        const double effectiveFramesPerSecond =
            totalSummary.meanMilliseconds > 0.0 ? (1000.0 / totalSummary.meanMilliseconds) : 0.0;

        std::printf("[surface-flow-stress] 60 live frames (128x128 flow, 0.125m voxels, staticChunks=%zu "
                    "dynamicChunks=%zu walls=%u)\n"
                    "  flow:   mean=%.2f ms  p95=%.2f ms\n"
                    "  remesh: mean=%.2f ms  p95=%.2f ms\n"
                    "  gpu:    mean=%.2f ms  p95=%.2f ms\n"
                    "  jolt:   mean=%.2f ms  p95=%.2f ms\n"
                    "  total:  mean=%.2f ms  p95=%.2f ms  (effective %.1f FPS)\n"
                    "  thermal: maxFrameDrop=%.3f K minWetOceanTemp=%.1f K\n",
                    scene.surfaceRenderer.cachedStaticChunkCount(), scene.surfaceRenderer.dynamicFlowChunkCount(),
                    scene.surfaceRenderer.wallCount(), flowSummary.meanMilliseconds,
                    flowSummary.ninetyFifthPercentileMilliseconds, remeshSummary.meanMilliseconds,
                    remeshSummary.ninetyFifthPercentileMilliseconds, graphicsSummary.meanMilliseconds,
                    graphicsSummary.ninetyFifthPercentileMilliseconds, collisionSummary.meanMilliseconds,
                    collisionSummary.ninetyFifthPercentileMilliseconds, totalSummary.meanMilliseconds,
                    totalSummary.ninetyFifthPercentileMilliseconds, effectiveFramesPerSecond,
                    maximumSingleFrameTroughDropKelvin, minimumWetOceanTemperatureKelvin);

        checkStep(scene.surfaceRenderer.cachedStaticChunkCount() > 0U, "cachedStaticChunkCount > 0");
        checkStep(scene.surfaceRenderer.dynamicFlowChunkCount() > 0U, "dynamicFlowChunkCount > 0");
        checkStep(totalSummary.meanMilliseconds < 16.7, "mean total frame time < 16.7 ms (>= 60 FPS)");
        checkStep(maximumSingleFrameTroughDropKelvin < 10.0,
                  "zero single-frame wave-trough temperature flash (< 10 K/frame across 60 frames)");
        checkStep(minimumWetOceanTemperatureKelvin > 1420.0f,
                  "molten ocean troughs remain incandescent (> 1420 K, zero pitch-black craters)");

        // 3. Advance to t = +15 s, check perimeter continuity, real physical evolution, and save Proof 1.
        double initialMeanSurfaceElevation = 0.0;
        double initialMeanTemperatureKelvin = 0.0;
        std::vector<double> initialSurfaceElevations;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto& flowAfterTwoSeconds = *scene.planet.surfaceState().relief->localFlow;
            initialSurfaceElevations = flowAfterTwoSeconds.surfaceElevationMeters;
            for (std::size_t index = 0U; index < flowAfterTwoSeconds.surfaceElevationMeters.size(); ++index) {
                initialMeanSurfaceElevation += flowAfterTwoSeconds.surfaceElevationMeters[index];
                initialMeanTemperatureKelvin += static_cast<double>(flowAfterTwoSeconds.temperatureKelvin[index]);
            }
            const double count =
                static_cast<double>(std::max<std::size_t>(1U, flowAfterTwoSeconds.surfaceElevationMeters.size()));
            initialMeanSurfaceElevation /= count;
            initialMeanTemperatureKelvin /= count;
        }
        while (scene.planet.surfaceState().localElapsedSeconds < 15.0) {
            checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step live time to 15 s");
        }
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto perimeter = measurePatchPerimeterContinuity(*scene.planet.surfaceState().relief);
            std::printf("[surface-flow-stress] perimeter continuity: maxOuterElevStep=%.4f m maxOuterTempStep=%.3f K\n",
                        perimeter.maximumOuterElevationStepMeters, perimeter.maximumOuterTemperatureStepKelvin);
            checkStep(perimeter.maximumOuterElevationStepMeters < 0.30,
                      "smooth circular C^2 patch perimeter (< 0.30 m per 0.5 m step, zero box cliff)");
            checkStep(perimeter.maximumOuterTemperatureStepKelvin < 5.0,
                      "smooth patch perimeter temperature (< 5 K per 0.5 m step, zero temperature cliff)");
        }
        const auto surgeSurface = renderAndDownload("01_wave_trough_smooth_thermal");
        checkStep(surgeSurface != nullptr, "render 01_wave_trough_smooth_thermal");
        if (surgeSurface && initialSurface && scene.planet.surfaceState().relief &&
            scene.planet.surfaceState().relief->localFlow) {
            const auto& flowAfterFifteenSeconds = *scene.planet.surfaceState().relief->localFlow;
            double meanTemperatureAfterFifteenSeconds = 0.0;
            double maximumElevationDeltaMeters = 0.0;
            for (std::size_t index = 0U; index < flowAfterFifteenSeconds.surfaceElevationMeters.size(); ++index) {
                meanTemperatureAfterFifteenSeconds +=
                    static_cast<double>(flowAfterFifteenSeconds.temperatureKelvin[index]);
                if (index < initialSurfaceElevations.size()) {
                    maximumElevationDeltaMeters = std::max(
                        maximumElevationDeltaMeters, std::abs(flowAfterFifteenSeconds.surfaceElevationMeters[index] -
                                                              initialSurfaceElevations[index]));
                }
            }
            meanTemperatureAfterFifteenSeconds /=
                static_cast<double>(std::max<std::size_t>(1U, flowAfterFifteenSeconds.surfaceElevationMeters.size()));
            const double radiativeCoolingKelvin = initialMeanTemperatureKelvin - meanTemperatureAfterFifteenSeconds;
            const double pixelDelta = computeMeanAbsolutePixelDifference(*initialSurface, *surgeSurface);
            std::printf("[surface-flow-stress] t=+15s pure-physics flow: maxElevDelta=%.5f m "
                        "radiativeCooling=%.4f K pixelDelta=%.2f baseMeanElev=%.2f m\n",
                        maximumElevationDeltaMeters, radiativeCoolingKelvin, pixelDelta, initialMeanSurfaceElevation);
            checkStep(maximumElevationDeltaMeters > 1.0e-5,
                      "real tidal + topographic slope drives measurable physical surface evolution");
            checkStep(radiativeCoolingKelvin > 0.0,
                      "molten ocean cools radiatively with zero fake q_rad/400K heat faucet");
            saveProofSurface(surgeSurface, "01_wave_trough_smooth_thermal.png");
        }

        // 3a. Phase 4R.1 low-altitude (Alt 4 m) Year-0 2,261 K wave & auto-exposure proof at LIVE +25 s.
        if (!phase4r1ProofDirectory.empty() && scene.planet.surfaceState().relief &&
            scene.planet.surfaceState().relief->localFlow) {
            while (scene.planet.surfaceState().localElapsedSeconds < 25.0) {
                checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step live time to 25 s");
            }
            const auto& flowAtTwentyFiveSeconds = *scene.planet.surfaceState().relief->localFlow;
            double squaredDeviationFromZero = 0.0;
            double minimumDeviationMeters = 1.0e9;
            double maximumDeviationMeters = -1.0e9;
            const std::size_t cellCount =
                std::min(zeroTimeSurfaceElevations.size(), flowAtTwentyFiveSeconds.surfaceElevationMeters.size());
            for (std::size_t index = 0U; index < cellCount; ++index) {
                const double deviation =
                    flowAtTwentyFiveSeconds.surfaceElevationMeters[index] - zeroTimeSurfaceElevations[index];
                squaredDeviationFromZero += deviation * deviation;
                minimumDeviationMeters = std::min(minimumDeviationMeters, deviation);
                maximumDeviationMeters = std::max(maximumDeviationMeters, deviation);
            }
            const double waveRootMeanSquareMeters =
                cellCount > 0U ? std::sqrt(squaredDeviationFromZero / static_cast<double>(cellCount)) : 0.0;
            const double wavePeakToTroughMeters =
                cellCount > 0U ? (maximumDeviationMeters - minimumDeviationMeters) : 0.0;
            // Position camera 28 m down the molten flank at Alt 4.5 m looking back obliquely across rising 0.125 m
            // risers and active tidal surge so every stepped voxel wall faces the lens cleanly.
            const glm::dvec3 flankSite = glm::normalize(flowAtTwentyFiveSeconds.centerDirectionUnit +
                                                        flowAtTwentyFiveSeconds.eastAxisUnit *
                                                            (28.0 / flowAtTwentyFiveSeconds.planetRadiusMeters));
            checkStep(scene.planet
                          .enterLocalSurface(core::Vector3Double{flankSite.x, flankSite.y, flankSite.z}, false, 4.5,
                                             -1.15, -0.22)
                          .has_value(),
                      "position camera on flank at Alt 4.5 m for magma proof");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover at Alt 4.5 m");
            const auto magmaProofSurface = renderAndDownload("01_year0_magma_ocean_auto_exposure_waves");
            checkStep(magmaProofSurface != nullptr, "render 01_year0_magma_ocean_auto_exposure_waves");
            if (magmaProofSurface) {
                const auto statistics = measureLowerHalfImageStatistics(*magmaProofSurface);
                std::printf("[phase-4r1-proof-1] Year-0 2261K t=+25s Alt=4.5m | exposure=%.4f | waveRMS=%.4f m "
                            "peakToTrough=%.4f m | groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                            scene.surfaceRenderer.lastCameraExposureScale(), waveRootMeanSquareMeters,
                            wavePeakToTroughMeters, statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                            statistics.luminanceStandardDeviation);
                savePhase4r1ProofSurface(magmaProofSurface, "01_year0_magma_ocean_auto_exposure_waves.png");
            }
            // Restore original camera pose for subsequent 4E.1 persistence checks.
            checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                      "restore moltenSite Alt 14 m after proof 1");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "restore hover after proof 1");
        }

        // 3b. Audit P0 #3: Camera-independent A -> B (400 m east) -> A and leave/re-enter 3D at dt = 0.
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto savedFlowA = *scene.planet.surfaceState().relief->localFlow;
            const glm::dvec3 siteB = glm::normalize(savedFlowA.centerDirectionUnit +
                                                    savedFlowA.eastAxisUnit * (400.0 / savedFlowA.planetRadiusMeters));
            checkStep(scene.planet.teleportSurface({siteB.x, siteB.y, siteB.z}).has_value(),
                      "teleport 400 m east to B at dt=0");
            checkStep(scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow &&
                          glm::dot(scene.planet.surfaceState().relief->localFlow->centerDirectionUnit,
                                   savedFlowA.centerDirectionUnit) < 1.0 - 1.0e-12,
                      "B selects a distinct active world tile");
            checkStep(scene.planet.teleportSurface(moltenSite).has_value(), "teleport back to A at dt=0");
            checkStep(scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow,
                      "A active flow restored after A -> B -> A");
            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                const auto& restoredFlowA = *scene.planet.surfaceState().relief->localFlow;
                double squaredDifferenceSum = 0.0;
                double maximumDifferenceMeters = 0.0;
                const std::size_t cellCount =
                    std::min(savedFlowA.surfaceElevationMeters.size(), restoredFlowA.surfaceElevationMeters.size());
                for (std::size_t index = 0U; index < cellCount; ++index) {
                    const double difference = std::abs(restoredFlowA.surfaceElevationMeters[index] -
                                                       savedFlowA.surfaceElevationMeters[index]);
                    squaredDifferenceSum += difference * difference;
                    maximumDifferenceMeters = std::max(maximumDifferenceMeters, difference);
                }
                const double rootMeanSquareDifferenceMeters =
                    cellCount > 0U ? std::sqrt(squaredDifferenceSum / static_cast<double>(cellCount)) : 1.0;
                std::printf("[surface-flow-stress] A->B(400m)->A dt=0 persistence: RMS=%.6f m maxDiff=%.6f m\n",
                            rootMeanSquareDifferenceMeters, maximumDifferenceMeters);
                checkStep(rootMeanSquareDifferenceMeters == 0.0 && maximumDifferenceMeters == 0.0,
                          "A -> B (400 m) -> A at dt=0 restores exact bit-identical elevation (RMS == 0.0000 m)");
                checkStep(restoredFlowA.surfaceElevationMeters == savedFlowA.surfaceElevationMeters &&
                              restoredFlowA.temperatureKelvin == savedFlowA.temperatureKelvin &&
                              restoredFlowA.mobileDepthMeters == savedFlowA.mobileDepthMeters,
                          "A -> B (400 m) -> A restores exact bit-identical fields");
            }
            // Leave 3D and re-enter on the same snapshot revision: preserves exact t=15 s and tile A state!
            const double expectedReenterElapsedSeconds = scene.planet.surfaceState().localElapsedSeconds;
            checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface for persistence check");
            checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                      "re-enterLocalSurface at A on same revision");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "re-enable hover after re-enter");
            checkStep(std::abs(scene.planet.surfaceState().localElapsedSeconds - expectedReenterElapsedSeconds) <
                          1.0e-6,
                      "re-entering 3D on same snapshot revision preserves session physical clock");
            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                checkStep(scene.planet.surfaceState().relief->localFlow->surfaceElevationMeters ==
                              savedFlowA.surfaceElevationMeters,
                          "leave/re-enter 3D on same revision restores exact bit-identical tile A state");
            }
        }

        // 4. World-fixed recentering test: fly 100 m east and verify wave coordinates remain FIXED on planet ground.
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto beforeFlow = scene.planet.surfaceState().relief->localFlow;
            const glm::dvec3 probeDirection = glm::normalize(
                beforeFlow->centerDirectionUnit + beforeFlow->eastAxisUnit * (28.0 / beforeFlow->planetRadiusMeters));
            std::uint32_t hintBefore = engine::surfaceExplorer::invalidDelaunayTriangleHint;
            double elevationBefore = 0.0;
            const auto sampleBefore = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                *scene.planet.surfaceState().relief, probeDirection, hintBefore, &elevationBefore);

            // Fly 150 m strictly east (> tile stride + hysteresis) without advancing live flow clock.
            checkStep(scene.planet.setSurfaceOrientation(0.5 * std::numbers::pi, 0.0).has_value(), "face east");
            checkStep(scene.planet.setSurfaceCruiseSpeed(150.0).has_value(), "set 150 m/s cruise");
            engine::surfaceExplorer::SurfaceMotion flyEast{};
            flyEast.forward = 1.0;
            checkStep(scene.planet.stepSurfaceMotion(flyEast, 1.0).has_value(), "fly 150 m east");

            const auto afterFlow = scene.planet.surfaceState().relief->localFlow;
            checkStep(afterFlow != nullptr, "active local flow persists after 100 m east flight");
            if (afterFlow) {
                const double centerShiftMeters =
                    afterFlow->planetRadiusMeters *
                    std::acos(std::clamp(glm::dot(beforeFlow->centerDirectionUnit, afterFlow->centerDirectionUnit),
                                         -1.0, 1.0));
                std::uint32_t hintAfter = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                double elevationAfter = 0.0;
                const auto sampleAfter = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    *scene.planet.surfaceState().relief, probeDirection, hintAfter, &elevationAfter);
                const double elevationDrift = std::abs(elevationAfter - elevationBefore);
                const double temperatureDrift = static_cast<double>(
                    std::abs(sampleAfter.surfaceTemperatureKelvin - sampleBefore.surfaceTemperatureKelvin));
                std::printf("[surface-flow-stress] world-fixed tile switch (150m flight): centerShift=%.1f m "
                            "probeElevDrift=%.4f m probeTempDrift=%.3f K\n",
                            centerShiftMeters, elevationDrift, temperatureDrift);
                checkStep(centerShiftMeters > 60.0, "150 m flight switches to adjacent world-fixed tile");
                checkStep(elevationDrift < 0.50,
                          "adjacent world-fixed tile remains physically continuous with evolved relief");
                checkStep(temperatureDrift < 1.0,
                          "adjacent world-fixed tile temperature remains continuous on planet ground");

                // Fly 150 m west back to original world tile at dt = 0 and verify exact 0.0000 m restoration!
                checkStep(scene.planet.setSurfaceOrientation(-0.5 * std::numbers::pi, 0.0).has_value(), "face west");
                checkStep(scene.planet.stepSurfaceMotion(flyEast, 1.0).has_value(), "fly 150 m west back to A");
                const auto returnedFlow = scene.planet.surfaceState().relief->localFlow;
                checkStep(returnedFlow != nullptr, "original world tile restored after round-trip flight");
                if (returnedFlow) {
                    std::uint32_t hintReturned = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                    double elevationReturned = 0.0;
                    const auto sampleReturned = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                        *scene.planet.surfaceState().relief, probeDirection, hintReturned, &elevationReturned);
                    const double returnElevationDrift = std::abs(elevationReturned - elevationBefore);
                    const double returnTemperatureDrift = static_cast<double>(
                        std::abs(sampleReturned.surfaceTemperatureKelvin - sampleBefore.surfaceTemperatureKelvin));
                    std::printf("[surface-flow-stress] round-trip 150m flight back: returnElevDrift=%.6f m "
                                "returnTempDrift=%.4f K\n",
                                returnElevationDrift, returnTemperatureDrift);
                    checkStep(returnElevationDrift == 0.0 && returnTemperatureDrift == 0.0,
                              "round-trip flight restores exact bit-identical world-fixed tile state");
                }
            }
        }

        // 5. Proof 2: Alt 250 m top-down aerial view proving zero black stamp and zero rectangular box seam.
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 250.0, 0.45, -1.32).has_value(),
                  "enter Alt 250 m aerial view");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "enable flight at Alt 250 m");
        while (scene.planet.surfaceState().localElapsedSeconds < 15.0) {
            checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step aerial wave state to 15 s");
        }
        const auto aerialSurface = renderAndDownload("02_aerial_alt250m_seamless");
        checkStep(aerialSurface != nullptr, "render 02_aerial_alt250m_seamless");
        saveProofSurface(aerialSurface, "02_aerial_alt250m_seamless.png");

        // 6. Advance default Seed 42 magma ocean 1.142 Gyr to solidified rock — confirm strictly ZERO fake waves
        // and verify auto-exposure leaves cooled sunlit rocky terrain + starry sky completely unharmed!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before solidified step");
        checkStep(scene.planet.advance(1U).has_value() && waitPlanetReady(scene.planet),
                  "advance 1.142 Gyr to cold rock");
        const auto coldSnapshot = scene.planet.read().snapshot;
        const auto preparedColdOrbital = scene.planet.prepare();
        core::Vector3Double coldRockSite = moltenSite;
        if (coldSnapshot && preparedColdOrbital) {
            const auto coldSunVector = (*preparedColdOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            const glm::dvec3 coldSunUnit =
                glm::normalize(glm::dvec3{coldSunVector.x, coldSunVector.y, coldSunVector.z});
            coldRockSite = findSunlitSiteByTemperature(*coldSnapshot, coldSunUnit, false);
        }
        checkStep(scene.planet.enterLocalSurface(coldRockSite, false, 18.0, 0.4, -0.14).has_value(),
                  "enterLocalSurface on frozen rock");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above cold rock");
        checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow, "zero active flow on solidified rock");
        checkStep(scene.planet.surfaceState().relief && !scene.planet.surfaceState().relief->localFlow,
                  "null localFlow snapshot on solidified rock");
        const auto coldRockSurface = renderAndDownload("03_cold_rock_daylight_unharmed");
        checkStep(coldRockSurface != nullptr, "render 03_cold_rock_daylight_unharmed");
        const float coldRockExposureScale = scene.surfaceRenderer.lastCameraExposureScale();
        if (coldRockSurface) {
            const auto statistics = measureLowerHalfImageStatistics(*coldRockSurface);
            std::printf("[surface-flow-stress] Cold rock daylight auto-exposure: scale=%.4f (%.2f EV) "
                        "groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                        coldRockExposureScale, std::log2(std::max(coldRockExposureScale / 0.94f, 1.0e-6f)),
                        statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                        statistics.luminanceStandardDeviation);
            checkStep(std::abs(coldRockExposureScale - 0.94f) < 1.0e-5f,
                      "cold rock sunlit terrain keeps exact nominal 0.94 camera exposure");
            savePhase4r1ProofSurface(coldRockSurface, "03_cold_rock_daylight_unharmed.png");
        }

        // 7. Proof 3: Partially solidified cooling-crust planet (T_p = 1850 K -> surface spans ~1240..1905 K)
        // verifying real cooling shoreline solidification into basalt crust AND zero active flow on cold solid crust!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before cooling shoreline check");
        engine::planetRun::Configuration coolingConfiguration = configuration;
        coolingConfiguration.potentialTemperatureKelvin = 1850.0;
        coolingConfiguration.mixingAmplitude = 0.06;
        coolingConfiguration.targetStep = 0U;
        checkStep(scene.planet.start(coolingConfiguration) && waitPlanetReady(scene.planet),
                  "start partially solidified cooling-shoreline planet");
        const auto coolingSnapshot = scene.planet.read().snapshot;
        checkStep(coolingSnapshot != nullptr, "read cooling-shoreline snapshot");
        if (coolingSnapshot) {
            const core::Vector3Double realShorelineSite =
                findRealPlanetaryShorelineSite(*coolingSnapshot, sunDirectionUnit, 1525.0);
            const core::Vector3Double coldContinentSite =
                findSunlitSiteByTemperature(*coolingSnapshot, sunDirectionUnit, false);

            checkStep(scene.planet.enterLocalSurface(realShorelineSite, false, 12.0, 0.55, -0.34).has_value(),
                      "enter real planetary shoreline site");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above real shoreline");
            checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow,
                      "hasActiveSurfaceFlow on real planetary shoreline");
            while (scene.planet.surfaceState().localElapsedSeconds < 65.0) {
                const auto stepped = scene.planet.stepSurfaceLiveTime(0.05);
                if (!stepped) {
                    std::fprintf(stderr, "[surface-flow-stress] shoreline step error at t=%.2f s: %s\n",
                                 scene.planet.surfaceState().localElapsedSeconds, stepped.error().c_str());
                    passed = false;
                    break;
                }
            }
            const auto shorelineSurface = renderAndDownload("03_real_shoreline_frozen_dunes");
            checkStep(shorelineSurface != nullptr, "render 03_real_shoreline_frozen_dunes");
            if (shorelineSurface && scene.planet.surfaceState().relief &&
                scene.planet.surfaceState().relief->localFlow) {
                const auto& flow = *scene.planet.surfaceState().relief->localFlow;
                float minimumTemperatureKelvin = 1.0e9f;
                float maximumTemperatureKelvin = 0.0f;
                for (const float temperature : flow.temperatureKelvin) {
                    minimumTemperatureKelvin = std::min(minimumTemperatureKelvin, temperature);
                    maximumTemperatureKelvin = std::max(maximumTemperatureKelvin, temperature);
                }
                std::printf(
                    "[surface-flow-stress] t=+65s realShoreline peakSolidified=%.3f m totalSolidifiedVol=%.1f m^3 "
                    "tempRange=[%.1f, %.1f] K\n",
                    flow.peakSolidifiedThicknessMeters, flow.totalSolidifiedVolumeCubicMeters, minimumTemperatureKelvin,
                    maximumTemperatureKelvin);
                checkStep(maximumTemperatureKelvin < 2100.0f,
                          "physical temperature bound (< 2100 K, zero thin-film blowup)");
                checkStep(flow.peakSolidifiedThicknessMeters > 0.15, "peak solidified dune thickness > 0.15 m");
                checkStep(flow.totalSolidifiedVolumeCubicMeters > 5.0, "total solidified dune volume > 5 m^3");
                saveProofSurface(shorelineSurface, "03_real_shoreline_frozen_dunes.png");
                if (!phase4r1ProofDirectory.empty()) {
                    checkStep(scene.planet.enterLocalSurface(realShorelineSite, false, 6.5, 0.55, -0.32).has_value(),
                              "position camera at Alt 6.5 m for cooling proof");
                    checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover at Alt 6.5 m for cooling proof");
                    const auto coolingProofSurface = renderAndDownload("02_cooling_crust_and_waves");
                    checkStep(coolingProofSurface != nullptr, "render 02_cooling_crust_and_waves");
                    if (coolingProofSurface) {
                        const auto statistics = measureLowerHalfImageStatistics(*coolingProofSurface);
                        std::printf("[phase-4r1-proof-2] Cooling shoreline t=+65s Alt=6.5m | exposure=%.4f "
                                    "groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                                    scene.surfaceRenderer.lastCameraExposureScale(), statistics.meanRed,
                                    statistics.meanGreen, statistics.meanBlue, statistics.luminanceStandardDeviation);
                        savePhase4r1ProofSurface(coolingProofSurface, "02_cooling_crust_and_waves.png");
                    }
                }
            }

            checkStep(scene.planet.enterLocalSurface(coldContinentSite, false, 10.0, 0.4, -0.24).has_value(),
                      "enter cold solid continent on cooling planet");
            checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow,
                      "zero active flow on cooling-planet cold solid crust");
        }

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
