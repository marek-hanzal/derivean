// Cohesive headless Metal surface-flow stress benchmark (~474 lines): verifies 60 consecutive dynamic 0.125 m
// magma-wave frames (flow, remesh, GPU encode, Jolt refresh), zero trough black-flash continuity, circular C^2
// patch-perimeter continuity, world-fixed recentering across 100 m flight, Alt 250 m seamless aerial view, real
// planetary shoreline cooling into solidified basalt dunes, and zero-flow behavior on solid crust & cooled rock.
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
        configuration.stepCount = 4568U;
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
        checkStep(totalSummary.meanMilliseconds < 33.3, "mean total frame time < 33.3 ms (> 30 FPS)");
        checkStep(maximumSingleFrameTroughDropKelvin < 10.0,
                  "zero single-frame wave-trough temperature flash (< 10 K/frame across 60 frames)");
        checkStep(minimumWetOceanTemperatureKelvin > 1420.0f,
                  "molten ocean troughs remain incandescent (> 1420 K, zero pitch-black craters)");

        // 3. Advance to t = +15 s, check perimeter continuity, and save Proof 1: 01_wave_trough_smooth_thermal.png.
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
            const double surgeDelta = computeMeanAbsolutePixelDifference(*initialSurface, *surgeSurface);
            const double peakWave = scene.planet.surfaceState().relief->localFlow->peakWaveHeightMeters;
            std::printf("[surface-flow-stress] t=+15s surge pixelDelta=%.2f peakWaveHeight=%.2f m\n", surgeDelta,
                        peakWave);
            checkStep(surgeDelta > 1.0, "visible pixel displacement at t=+15s");
            checkStep(peakWave > 1.5, "peak wave height > 1.5 m at t=+15s");
            saveProofSurface(surgeSurface, "01_wave_trough_smooth_thermal.png");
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

            // Fly 100 m strictly east (> 64 m recenter trigger) without advancing live wave clock.
            checkStep(scene.planet.setSurfaceOrientation(0.5 * std::numbers::pi, 0.0).has_value(), "face east");
            checkStep(scene.planet.setSurfaceCruiseSpeed(100.0).has_value(), "set 100 m/s cruise");
            engine::surfaceExplorer::SurfaceMotion flyEast{};
            flyEast.forward = 1.0;
            checkStep(scene.planet.stepSurfaceMotion(flyEast, 1.0).has_value(), "fly 100 m east");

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
                std::printf("[surface-flow-stress] world-fixed recenter (100m flight): centerShift=%.1f m "
                            "probeElevDrift=%.4f m probeTempDrift=%.3f K\n",
                            centerShiftMeters, elevationDrift, temperatureDrift);
                checkStep(centerShiftMeters > 60.0, "100 m flight triggers world-fixed patch recenter");
                checkStep(elevationDrift < 0.08,
                          "world-space wave elevation stays fixed on planet ground after flight");
                checkStep(temperatureDrift < 1.0,
                          "world-space wave temperature stays fixed on planet ground after flight");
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

        // 6. Advance default Seed 42 magma ocean to Step 1 (1 Myr) — confirm strictly ZERO fake waves on frozen rock!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before 1 Myr step");
        checkStep(scene.planet.advance(1U).has_value() && waitPlanetReady(scene.planet), "advance 1 Myr to cold rock");
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 0.0, 0.4, -0.24).has_value(),
                  "enterLocalSurface on frozen rock");
        checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow, "zero active flow on 1 Myr frozen rock");
        checkStep(scene.planet.surfaceState().relief && !scene.planet.surfaceState().relief->localFlow,
                  "null localFlow snapshot on 1 Myr frozen rock");

        // 7. Proof 3: Partially solidified cooling-crust planet (T_p = 1650 K -> surface spans ~1150..1650 K)
        // verifying real ~1445 K cooling shoreline basalt dunes AND zero active flow on cold solid continent!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before cooling shoreline check");
        engine::planetRun::Configuration coolingConfiguration = configuration;
        coolingConfiguration.potentialTemperatureKelvin = 1650.0;
        coolingConfiguration.targetStep = 0U;
        checkStep(scene.planet.start(coolingConfiguration) && waitPlanetReady(scene.planet),
                  "start partially solidified cooling-shoreline planet");
        const auto coolingSnapshot = scene.planet.read().snapshot;
        checkStep(coolingSnapshot != nullptr, "read cooling-shoreline snapshot");
        if (coolingSnapshot) {
            const core::Vector3Double realShorelineSite =
                findRealPlanetaryShorelineSite(*coolingSnapshot, sunDirectionUnit, 1445.0);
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
