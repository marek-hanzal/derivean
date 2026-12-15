// Cohesive headless Metal surface-flow stress benchmark (~350 lines): verifies 60 consecutive dynamic 0.125 m
// magma-wave frames (flow, remesh, GPU encode, Jolt refresh), shoreline surge displacement, solidified rock dunes,
// and zero-flow behavior on cooled rock.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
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

[[nodiscard]] core::Vector3Double findHottestSunlitSite(const engine::planetRun::Snapshot& snapshot,
                                                        glm::dvec3 sunDirectionUnit) {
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
        // Prefer hottest genuinely molten sites with low-to-mid sunlight so both glowing blackbody & matte rock shine.
        const double score = temperature + 180.0 * std::clamp(sunDot, -0.1, 0.75);
        if (sunDot > 0.15 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

[[nodiscard]] double computeCameraYawForShoreline(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                  const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& flow) {
    // Find vector from the shoreline (dry bank) toward the deepest glowing offshore wave zone.
    const std::uint32_t side = flow.gridSideCells;
    double seaEastSum = 0.0;
    double seaSouthSum = 0.0;
    double seaWeight = 0.0;
    double shoreEastSum = 0.0;
    double shoreSouthSum = 0.0;
    double shoreWeight = 0.0;
    for (std::uint32_t row = 12U; row + 12U < side; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * flow.cellSpacingMeters - flow.halfExtentMeters;
        for (std::uint32_t column = 12U; column + 12U < side; ++column) {
            const double localEast =
                (static_cast<double>(column) + 0.5) * flow.cellSpacingMeters - flow.halfExtentMeters;
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            if (flow.mobileDepthMeters[index] > 4.0f) {
                seaEastSum += localEast;
                seaSouthSum += localSouth;
                seaWeight += 1.0;
            } else if (flow.mobileDepthMeters[index] < 0.01f) {
                shoreEastSum += localEast;
                shoreSouthSum += localSouth;
                shoreWeight += 1.0;
            }
        }
    }
    if (!(seaWeight > 0.0) || !(shoreWeight > 0.0)) {
        return 0.6;
    }
    const glm::dvec2 toSeaLocal{(seaEastSum / seaWeight) - (shoreEastSum / shoreWeight),
                                (seaSouthSum / shoreWeight) - (shoreSouthSum / shoreWeight)};
    const glm::dvec3 toSeaWorld = glm::normalize(flow.eastAxisUnit * toSeaLocal.x + flow.southAxisUnit * toSeaLocal.y);
    // Look diagonally (~35 degrees along shoreline) so BOTH glowing surging waves AND dark freezing shore fill view.
    const glm::dvec3 alongShoreWorld = glm::normalize(glm::cross(flow.centerDirectionUnit, toSeaWorld));
    const glm::dvec3 lookWorld = glm::normalize(0.78 * toSeaWorld + 0.62 * alongShoreWorld);
    const double eastComponent = glm::dot(lookWorld, explorer.east);
    const double southComponent = glm::dot(lookWorld, explorer.south);
    const double chartYaw = std::atan2(eastComponent, -southComponent);
    return explorer.terrainChartYawOffsetRadians ? (chartYaw - *explorer.terrainChartYawOffsetRadians) : chartYaw;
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
        const core::Vector3Double moltenSite =
            findHottestSunlitSite(*snapshot, glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z}));

        // Land standing on the volcanic shore overlooking the Hadean magma ocean (0.125 m voxels).
        const auto checkStep = [&](bool condition, const char* label) {
            if (!condition) {
                std::fprintf(stderr, "[surface-flow-stress] FAILED check: %s\n", label);
                passed = false;
            }
        };
        passed = true;
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 0.0, 0.4, -0.26).has_value(), "enterLocalSurface");
        checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow, "hasActiveSurfaceFlow on molten Hadean site");
        if (passed && scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto& flow = *scene.planet.surfaceState().relief->localFlow;
            const double shoreYaw = computeCameraYawForShoreline(scene.planet.surfaceState().explorer, flow);
            checkStep(scene.planet.setSurfaceOrientation(shoreYaw, -0.22).has_value(), "setSurfaceOrientation");
            // Step onto the solidifying volcanic shore bank (~22 m uphill from waterline) and settle onto solid ground.
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "enable positioning flight");
            engine::surfaceExplorer::SurfaceMotion positionCamera{};
            positionCamera.forward = -1.0;
            checkStep(scene.planet.setSurfaceCruiseSpeed(22.0).has_value(), "set cruise speed");
            checkStep(scene.planet.stepSurfaceMotion(positionCamera, 1.0).has_value(), "move onto shore bank");
            checkStep(scene.planet.setSurfaceFlying(false).has_value(), "disable positioning flight");
            engine::surfaceExplorer::SurfaceMotion settle{};
            for (int settleStep = 0; settleStep < 25; ++settleStep) {
                checkStep(scene.planet.stepSurfaceMotion(settle, 0.08).has_value(), "settle onto shore");
            }
        }

        PresentedFrame frame;
        const auto renderAndDownload = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[surface-flow-stress] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Capture t = 0 s initial magma shore on 0.125 m voxels.
        const auto initialSurface = renderAndDownload("01_magma_waves_initial");
        passed &= (initialSurface != nullptr);
        if (initialSurface && !proofDirectory.empty()) {
            const auto path = proofDirectory / "01_magma_waves_initial.png";
            passed &= SDL_SavePNG(initialSurface.get(), path.string().c_str());
        }

        // 2. Run 60 consecutive live dynamic wave frames (30 Hz steps updating 0.125 m voxels + Jolt every frame).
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

        for (int frameIndex = 0; frameIndex < stressFrameCount; ++frameIndex) {
            const auto frameBegin = std::chrono::steady_clock::now();
            const auto stepped = scene.planet.stepSurfaceLiveTime(frameStepSeconds);
            const auto drawResult = drawDesktop(headless, desktop, &frame, &scene);
            const double frameTotalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameBegin).count();
            passed &= stepped.has_value() && (drawResult == DesktopFrameResult::Complete);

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
                    "  total:  mean=%.2f ms  p95=%.2f ms  (effective %.1f FPS)\n",
                    scene.surfaceRenderer.cachedStaticChunkCount(), scene.surfaceRenderer.dynamicFlowChunkCount(),
                    scene.surfaceRenderer.wallCount(), flowSummary.meanMilliseconds,
                    flowSummary.ninetyFifthPercentileMilliseconds, remeshSummary.meanMilliseconds,
                    remeshSummary.ninetyFifthPercentileMilliseconds, graphicsSummary.meanMilliseconds,
                    graphicsSummary.ninetyFifthPercentileMilliseconds, collisionSummary.meanMilliseconds,
                    collisionSummary.ninetyFifthPercentileMilliseconds, totalSummary.meanMilliseconds,
                    totalSummary.ninetyFifthPercentileMilliseconds, effectiveFramesPerSecond);

        checkStep(scene.surfaceRenderer.cachedStaticChunkCount() > 0U, "cachedStaticChunkCount > 0");
        checkStep(scene.surfaceRenderer.dynamicFlowChunkCount() > 0U, "dynamicFlowChunkCount > 0");
        checkStep(totalSummary.meanMilliseconds < 33.3, "mean total frame time < 33.3 ms (> 30 FPS)");

        // 3. Advance to t = +15 s and capture surging wave crest (visibly displaced vs t = 0 s).
        while (scene.planet.surfaceState().localElapsedSeconds < 15.0) {
            checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step live time to 15 s");
        }
        const auto surgeSurface = renderAndDownload("02_magma_waves_surge");
        checkStep(surgeSurface != nullptr, "render 02_magma_waves_surge");
        if (surgeSurface && initialSurface) {
            const double surgeDelta = computeMeanAbsolutePixelDifference(*initialSurface, *surgeSurface);
            const double peakWave = scene.planet.surfaceState().relief->localFlow->peakWaveHeightMeters;
            std::printf("[surface-flow-stress] t=+15s surge pixelDelta=%.2f peakWaveHeight=%.2f m\n", surgeDelta,
                        peakWave);
            checkStep(surgeDelta > 1.0, "visible pixel displacement at t=+15s");
            checkStep(peakWave > 1.5, "peak wave height > 1.5 m at t=+15s");
            if (!proofDirectory.empty()) {
                const auto path = proofDirectory / "02_magma_waves_surge.png";
                checkStep(SDL_SavePNG(surgeSurface.get(), path.string().c_str()), "save 02_magma_waves_surge.png");
            }
        }

        // 4. Advance to t = +65 s so shoreline magma run-up cools below solidus and freezes into permanent rock dunes.
        while (scene.planet.surfaceState().localElapsedSeconds < 65.0) {
            const auto stepped = scene.planet.stepSurfaceLiveTime(0.05);
            if (!stepped) {
                std::fprintf(stderr, "[surface-flow-stress] step error at t=%.2f s: %s\n",
                             scene.planet.surfaceState().localElapsedSeconds, stepped.error().c_str());
                passed = false;
                break;
            }
        }
        const auto frozenDunesSurface = renderAndDownload("03_magma_waves_frozen_dunes");
        checkStep(frozenDunesSurface != nullptr, "render 03_magma_waves_frozen_dunes");
        if (frozenDunesSurface && scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto& flow = *scene.planet.surfaceState().relief->localFlow;
            float maximumTemperatureKelvin = 0.0f;
            float maximumMobileDepthMeters = 0.0f;
            std::size_t hottestIndex = 0U;
            for (std::size_t index = 0U; index < flow.temperatureKelvin.size(); ++index) {
                if (flow.temperatureKelvin[index] > maximumTemperatureKelvin) {
                    maximumTemperatureKelvin = flow.temperatureKelvin[index];
                    hottestIndex = index;
                }
                maximumMobileDepthMeters = std::max(maximumMobileDepthMeters, flow.mobileDepthMeters[index]);
            }
            std::printf("[surface-flow-stress] t=+65s frozenDunes peakSolidified=%.3f m totalSolidifiedVol=%.1f m^3 "
                        "maxTemp=%.1f K (at row=%zu col=%zu depth=%.2f m accreted=%.2f m) maxDepth=%.2f m\n",
                        flow.peakSolidifiedThicknessMeters, flow.totalSolidifiedVolumeCubicMeters,
                        maximumTemperatureKelvin, hottestIndex / flow.gridSideCells, hottestIndex % flow.gridSideCells,
                        flow.mobileDepthMeters[hottestIndex], flow.accretedBedThicknessMeters[hottestIndex],
                        maximumMobileDepthMeters);
            checkStep(maximumTemperatureKelvin < 2100.0f,
                      "physical temperature bound (< 2100 K, zero thin-film blowup)");
            checkStep(flow.peakSolidifiedThicknessMeters > 0.15, "peak solidified dune thickness > 0.15 m");
            checkStep(flow.totalSolidifiedVolumeCubicMeters > 5.0, "total solidified dune volume > 5 m^3");
            if (!proofDirectory.empty()) {
                const auto path = proofDirectory / "03_magma_waves_frozen_dunes.png";
                checkStep(SDL_SavePNG(frozenDunesSurface.get(), path.string().c_str()),
                          "save 03_magma_waves_frozen_dunes.png");
            }
        }

        // 5. Advance 1 Myr (cooled frozen rock planet) and confirm ZERO fake waves!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface");
        checkStep(scene.planet.advance(1U).has_value() && waitPlanetReady(scene.planet), "advance 1 Myr to cold rock");
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 0.0, 0.4, -0.24).has_value(),
                  "enterLocalSurface on frozen rock");
        checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow, "zero active flow on frozen rock");
        checkStep(scene.planet.surfaceState().relief && !scene.planet.surfaceState().relief->localFlow,
                  "null localFlow snapshot on frozen rock");

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
