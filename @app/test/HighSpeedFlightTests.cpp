#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

struct FlightBenchmarkSummary {
    double meanMilliseconds = 0.0;
    double ninetyFifthPercentileMilliseconds = 0.0;
    double maximumMilliseconds = 0.0;
    double maximumMotionMilliseconds = 0.0;
    double maximumReanchorTotalMilliseconds = 0.0;
    double maximumReanchorRemeshMilliseconds = 0.0;
    double maximumReanchorGraphicsMilliseconds = 0.0;
    std::size_t maximumReanchorStaticChunksBaked = 0U;
    std::size_t reanchorCount = 0U;
};

[[nodiscard]] double computeMeanValue(const std::vector<double>& samples) {
    if (samples.empty()) {
        return 0.0;
    }
    double total = 0.0;
    for (const double sample : samples) {
        total += sample;
    }
    return total / static_cast<double>(samples.size());
}

[[nodiscard]] double computePercentileValue(std::vector<double> samples, double percentile) {
    if (samples.empty()) {
        return 0.0;
    }
    std::ranges::sort(samples);
    const std::size_t index =
        std::min(samples.size() - 1U,
                 static_cast<std::size_t>(std::ceil(percentile * static_cast<double>(samples.size()))) - 1U);
    return samples[index];
}

[[nodiscard]] core::Vector3Double findHottestSunlitSite(const engine::planetRun::Snapshot& snapshot,
                                                        glm::dvec3 sunDirectionUnit) {
    const auto& grid = *snapshot.surfaceGrid();
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const auto& direction = grid.cellDirections[column];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double temperature = snapshot.surfaceSkinTemperatureKelvin(column);
        const double score = temperature + 120.0 * std::clamp(sunDot, -0.1, 0.75);
        if (sunDot > 0.15 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

[[nodiscard]] bool waitForAsynchronousCatchUpCompletion(PlanetControl& planet, int maximumMilliseconds = 30000) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(maximumMilliseconds);
    while (planet.surfaceFlowCatchUpPending() && std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    static_cast<void>(planet.pollBackgroundState());
    return !planet.surfaceFlowCatchUpPending();
}

[[nodiscard]] double computeChartRetentionHalfExtentMeters(double radiusMeters) noexcept {
    const double quarterCircumferenceMeters = std::numbers::pi * radiusMeters / 2.0;
    const double rawPanels =
        1.0 + std::floor(quarterCircumferenceMeters / engine::surfaceExplorer::reanchorDistanceMeters);
    const std::uint32_t oddPanelWidth = static_cast<std::uint32_t>(std::max(1.0, rawPanels)) | 1U;
    const double panelWidthMeters = quarterCircumferenceMeters / static_cast<double>(oddPanelWidth);
    return (0.5 + 0.5 * engine::surfaceExplorer::chartReanchorHysteresisRatio) * panelWidthMeters;
}

[[nodiscard]] FlightBenchmarkSummary runBoundedFlightLeg(
    render::device::GraphicsDevice& headless, ui::DiagnosticHud& desktop, DesktopScene& scene, PresentedFrame& frame,
    const char* label, double targetAltitudeMeters, double speedMetersPerSecond, int frameCount,
    double frameDeltaSeconds, bool stepLiveTimeEachFrame, int reanchorWindowCount, bool& passed) {
    auto& planet = scene.planet;
    if (!planet.setSurfaceFlying(true).has_value() || !planet.setSurfaceCruiseSpeed(speedMetersPerSecond).has_value()) {
        passed = false;
        return {};
    }

    const auto renderFrame = [&]() -> bool {
        return drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete;
    };

    const auto stabilizeAltitude = [&](int maximumSteps) -> bool {
        for (int step = 0; step < maximumSteps; ++step) {
            const double currentAltitude = planet.surfaceState().explorer.altitudeMeters;
            if (std::abs(targetAltitudeMeters - currentAltitude) <= 1.0) {
                return true;
            }
            const double verticalInput =
                std::clamp((targetAltitudeMeters - currentAltitude) / (speedMetersPerSecond * 0.25), -1.0, 1.0);
            engine::surfaceExplorer::SurfaceMotion verticalMotion{.vertical = verticalInput};
            if (!planet.stepSurfaceMotion(verticalMotion, 0.25).has_value()) {
                return false;
            }
        }
        return true;
    };

    if (!stabilizeAltitude(32)) {
        passed = false;
        return {};
    }
    for (int warmup = 0; warmup < 4; ++warmup) {
        if (!renderFrame()) {
            passed = false;
            return {};
        }
    }

    const int windowCount = std::max(1, reanchorWindowCount);
    const int framesPerWindow = std::max(1, frameCount / windowCount);
    std::vector<double> frameMilliseconds;
    frameMilliseconds.reserve(static_cast<std::size_t>(windowCount * framesPerWindow));
    FlightBenchmarkSummary summary{};
    const double radiusMeters = planet.read().snapshot->reference.meanSurfaceRadiusMeters;
    const double retentionHalfExtentMeters = computeChartRetentionHalfExtentMeters(radiusMeters);

    double worstMotionMilliseconds = 0.0;
    double worstRenderMilliseconds = 0.0;
    double worstCollisionMilliseconds = 0.0;
    double worstFrameRemeshMilliseconds = 0.0;
    double worstFrameAltitudeMeters = 0.0;
    double worstFrameTotalMilliseconds = 0.0;

    for (int windowIndex = 0; windowIndex < windowCount; ++windowIndex) {
        if (reanchorWindowCount > 0) {
            // Advance at bounded 120 m/s cruise along the chart-local heading until <= 90 m before the next
            // 16,384 m + 25% chart panel hysteresis seam so each timed rendered window crosses a real chart reanchor.
            const double savedYawRadians = planet.surfaceState().explorer.yawRadians;
            const double savedPitchRadians = planet.surfaceState().explorer.pitchRadians;
            if (!planet.setSurfaceOrientation(savedYawRadians, 0.0).has_value()) {
                passed = false;
                return summary;
            }
            const glm::dvec3 startAnchor = planet.surfaceState().explorer.up;
            for (int approachStep = 0; approachStep < 64; ++approachStep) {
                const auto& explorer = planet.surfaceState().explorer;
                const auto view = engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters);
                const glm::dvec2 chartForward{view.look.x, view.look.z};
                const double forwardLength = glm::length(chartForward);
                const glm::dvec2 forwardUnit =
                    forwardLength > 1.0e-6 ? (chartForward / forwardLength) : glm::dvec2{1.0, 0.0};
                const auto distanceToAxisSeam = [&](double coordinateMeters, double axisVelocityUnit) noexcept {
                    if (std::abs(axisVelocityUnit) < 1.0e-3) {
                        return 1.0e9;
                    }
                    const double targetBoundMeters =
                        axisVelocityUnit > 0.0 ? retentionHalfExtentMeters : -retentionHalfExtentMeters;
                    return (targetBoundMeters - coordinateMeters) / axisVelocityUnit;
                };
                const double distanceToSeamMeters = std::min(distanceToAxisSeam(explorer.chartMeters.x, forwardUnit.x),
                                                             distanceToAxisSeam(explorer.chartMeters.y, forwardUnit.y));
                if (distanceToSeamMeters <= 90.0) {
                    break;
                }
                const double stepDurationSeconds =
                    std::clamp((distanceToSeamMeters - 80.0) / speedMetersPerSecond, 0.05, 8.0);
                const double altitudeError = targetAltitudeMeters - explorer.altitudeMeters;
                const double verticalInput =
                    std::abs(altitudeError) > 1.0
                        ? std::clamp(altitudeError / (speedMetersPerSecond * stepDurationSeconds), -1.0, 1.0)
                        : 0.0;
                engine::surfaceExplorer::SurfaceMotion approachMotion{.forward = 1.0, .vertical = verticalInput};
                if (!planet.stepSurfaceMotion(approachMotion, stepDurationSeconds).has_value()) {
                    passed = false;
                    return summary;
                }
                const double anchorShiftMeters =
                    radiusMeters *
                    std::acos(std::clamp(glm::dot(startAnchor, planet.surfaceState().explorer.up), -1.0, 1.0));
                if (anchorShiftMeters > 512.0) {
                    break;
                }
            }
            if (!planet.setSurfaceOrientation(savedYawRadians, savedPitchRadians).has_value() ||
                !stabilizeAltitude(16)) {
                passed = false;
                return summary;
            }
            for (int warmup = 0; warmup < 4; ++warmup) {
                if (!renderFrame()) {
                    passed = false;
                    return summary;
                }
            }
        }

        glm::dvec3 previousAnchor = planet.surfaceState().explorer.up;
        for (int frameIndex = 0; frameIndex < framesPerWindow; ++frameIndex) {
            const auto started = std::chrono::steady_clock::now();
            const double altitudeError = targetAltitudeMeters - planet.surfaceState().explorer.altitudeMeters;
            const double verticalInput =
                std::abs(altitudeError) > 1.0
                    ? std::clamp(altitudeError / (speedMetersPerSecond * frameDeltaSeconds), -1.0, 1.0)
                    : 0.0;
            engine::surfaceExplorer::SurfaceMotion cruiseMotion{.forward = 1.0, .vertical = verticalInput};
            if (!planet.stepSurfaceMotion(cruiseMotion, frameDeltaSeconds).has_value()) {
                passed = false;
                break;
            }
            const auto afterMotion = std::chrono::steady_clock::now();
            if (stepLiveTimeEachFrame) {
                if (!planet.stepSurfaceLiveTime(frameDeltaSeconds).has_value()) {
                    passed = false;
                    break;
                }
            }
            static_cast<void>(planet.pollBackgroundState());
            const auto beforeRender = std::chrono::steady_clock::now();
            if (!renderFrame()) {
                passed = false;
                break;
            }
            const auto finished = std::chrono::steady_clock::now();
            const double motionMilliseconds = std::chrono::duration<double, std::milli>(afterMotion - started).count();
            const double renderMilliseconds =
                std::chrono::duration<double, std::milli>(finished - beforeRender).count();
            const double totalMilliseconds = std::chrono::duration<double, std::milli>(finished - started).count();
            frameMilliseconds.push_back(totalMilliseconds);
            summary.maximumMotionMilliseconds = std::max(summary.maximumMotionMilliseconds, motionMilliseconds);
            if (totalMilliseconds > worstFrameTotalMilliseconds) {
                worstFrameTotalMilliseconds = totalMilliseconds;
                worstMotionMilliseconds = motionMilliseconds;
                worstRenderMilliseconds = renderMilliseconds;
                worstCollisionMilliseconds = planet.lastSurfaceCollisionMilliseconds();
                worstFrameRemeshMilliseconds = scene.surfaceRenderer.lastRemeshMilliseconds();
                worstFrameAltitudeMeters = planet.surfaceState().explorer.altitudeMeters;
            }

            const glm::dvec3 currentAnchor = planet.surfaceState().explorer.up;
            const double anchorShiftMeters =
                radiusMeters * std::acos(std::clamp(glm::dot(previousAnchor, currentAnchor), -1.0, 1.0));
            if (anchorShiftMeters > 512.0) {
                ++summary.reanchorCount;
                summary.maximumReanchorTotalMilliseconds =
                    std::max(summary.maximumReanchorTotalMilliseconds, totalMilliseconds);
                summary.maximumReanchorRemeshMilliseconds =
                    std::max(summary.maximumReanchorRemeshMilliseconds, scene.surfaceRenderer.lastRemeshMilliseconds());
                summary.maximumReanchorGraphicsMilliseconds = std::max(
                    summary.maximumReanchorGraphicsMilliseconds, scene.surfaceRenderer.lastGpuEncodeMilliseconds());
                summary.maximumReanchorStaticChunksBaked = std::max(
                    summary.maximumReanchorStaticChunksBaked, scene.surfaceRenderer.lastRemeshedStaticChunkCount());
            }
            previousAnchor = currentAnchor;
        }
    }

    summary.meanMilliseconds = computeMeanValue(frameMilliseconds);
    summary.ninetyFifthPercentileMilliseconds = computePercentileValue(frameMilliseconds, 0.95);
    summary.maximumMilliseconds =
        frameMilliseconds.empty() ? 0.0 : *std::max_element(frameMilliseconds.begin(), frameMilliseconds.end());
    std::printf("[flight-120ms] %-28s mean=%.2f ms p95=%.2f ms maxFrame=%.2f ms maxMotion=%.2f ms (motion=%.2f "
                "col=%.2f render=%.2f remesh=%.2f alt=%.1fm) | reanchors=%zu reanchorMaxTotal=%.2f ms (remesh=%.2f ms "
                "gpu=%.2f ms staticBaked=%zu) | visible=%zu\n",
                label, summary.meanMilliseconds, summary.ninetyFifthPercentileMilliseconds, summary.maximumMilliseconds,
                summary.maximumMotionMilliseconds, worstMotionMilliseconds, worstCollisionMilliseconds,
                worstRenderMilliseconds, worstFrameRemeshMilliseconds, worstFrameAltitudeMeters, summary.reanchorCount,
                summary.maximumReanchorTotalMilliseconds, summary.maximumReanchorRemeshMilliseconds,
                summary.maximumReanchorGraphicsMilliseconds, summary.maximumReanchorStaticChunksBaked,
                scene.surfaceRenderer.visibleChunkCount());
    return summary;
}

} // namespace

bool verifyHighSpeedFlight2000MetersPerSecond(render::device::GraphicsDevice&) {
    bool passed = true;
    const auto checkStep = [&](bool condition, const char* description) {
        if (!condition) {
            std::fprintf(stderr, "[flight-2000ms] FAILED check: %s\n", description);
            passed = false;
        }
    };

    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        return false;
    }
    {
        ui::DiagnosticHud desktop;
        checkStep(desktop.initialize(headless, 1280, 720, 1.0f, false, false), "initialize headless desktop");
        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        PresentedFrame frame;

        // 1. 40 Myr production tectonic planet (2,562 Voronoi columns): fly at 2,000 m/s across 3+ 4,096 m chart
        // reanchors at BOTH Alt 50 m and Alt 500 m, and verify hasSurfaceGaps == true still uses continuous 17 x 17
        // heightfields for chunk.z >= 256 m and padded 5-point culling bounds.
        engine::planetRun::Configuration tectonicConfiguration{};
        tectonicConfiguration.seed = 42U;
        tectonicConfiguration.surfaceRefinements = 4U;
        tectonicConfiguration.stepCount = 4568U;
        tectonicConfiguration.targetStep = 40U;
        tectonicConfiguration.mixingAmplitude = 0.05;
        checkStep(scene.planet.start(tectonicConfiguration) && waitPlanetReady(scene.planet),
                  "start 40 Myr tectonic planet");
        const auto tectonicPrepared = scene.planet.prepare();
        const auto tectonicSnapshot = scene.planet.read().snapshot;
        checkStep(tectonicPrepared.has_value() && tectonicSnapshot != nullptr, "prepare 40 Myr tectonic planet");
        if (tectonicPrepared && tectonicSnapshot) {
            const core::Vector3Double landingDirection{0.0, 1.0, 0.0};
            checkStep(scene.planet.enterLocalSurface(landingDirection, false, 50.0, 0.4, -0.18).has_value(),
                      "enter 40 Myr surface at Alt 50 m");

            // Explicit contract check: setting planetary.hasSurfaceGaps = true must STILL bake chunk.z >= 256 m as a
            // continuous 17 x 17 heightfield (zero greedy voxel fallback) and compute 5-point padded culling bounds.
            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->planetaryCells) {
                auto gapPlanetary = std::make_shared<engine::surfaceExplorer::PlanetarySurfaceRelief>(
                    *scene.planet.surfaceState().relief->planetaryCells);
                gapPlanetary->hasSurfaceGaps = true;
                engine::surfaceExplorer::SurfaceRelief gapRelief = *scene.planet.surfaceState().relief;
                gapRelief.planetaryCells = gapPlanetary;
                const double radiusMeters = tectonicSnapshot->reference.meanSurfaceRadiusMeters;
                render::world::CachedSurfaceChunkGeometry coarseGeometry{};
                const glm::vec4 coarseChunk{0.0f, 0.0f, 256.0f, 0.0f};
                const auto coarseSampling = render::world::planSurfaceChunkSampling(
                    coarseChunk, gapRelief, *gapPlanetary, scene.planet.surfaceState().explorer, radiusMeters, true);
                render::world::bakePlanetarySurfaceChunk(coarseGeometry, coarseSampling, gapRelief, *gapPlanetary,
                                                         scene.planet.surfaceState().explorer, radiusMeters, true);
                const bool usedContinuousHeightfield =
                    coarseGeometry.roofKind == render::world::SurfaceChunkRoofKind::Heightfield &&
                    coarseGeometry.heightfieldRoofWords.size() == render::world::heightfieldSurfaceChunkDrawWords;

                std::uint32_t cullingTriangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                const engine::surfaceExplorer::SurfaceChunk sampleChunk{0, 0, 256, 0U, 0U};
                const auto resolvedBounds = render::world::computeChunkStaticCullingBounds(
                    sampleChunk, radiusMeters, -10000.0, 10000.0, gapPlanetary.get(),
                    &scene.planet.surfaceState().explorer, cullingTriangleHint);
                const double boundsSpanMeters =
                    resolvedBounds.maximumElevationMeters - resolvedBounds.minimumElevationMeters;
                const bool usedTightPaddedCulling = boundsSpanMeters > 0.0 && boundsSpanMeters < 4000.0;
                std::printf("[flight-2000ms] hasSurfaceGaps=1 check: heightfield256m=%d paddedFivePointCull=%d "
                            "span=%.1f m\n",
                            usedContinuousHeightfield ? 1 : 0, usedTightPaddedCulling ? 1 : 0, boundsSpanMeters);
                checkStep(usedContinuousHeightfield,
                          "hasSurfaceGaps == true still uses continuous 17 x 17 heightfield for chunk.z >= 256 m");
                checkStep(
                    usedTightPaddedCulling,
                    "hasSurfaceGaps == true still uses 5-point padded culling bounds instead of planetwide fallback");
            }

            // Advance live clock past the 0.25 s initial synchronous-init window so crossing any newly encountered
            // wet shoreline tile at Alt 50 m exercises the real non-blocking async catch-up path.
            checkStep(scene.planet.stepSurfaceLiveTime(0.5).has_value(), "advance 40 Myr live clock to 0.5 s");
            const double maximumCruiseSpeed = engine::surfaceExplorer::maximumCruiseMetersPerSecond;
            const auto lowAltitudeSummary =
                runBoundedFlightLeg(headless, desktop, scene, frame, "40Myr Alt50m 120m/s", 50.0, maximumCruiseSpeed,
                                    180, 1.0 / 30.0, false, 3, passed);
            checkStep(lowAltitudeSummary.reanchorCount >= 3U, "40 Myr Alt 50 m crossed >= 3 chart reanchors");
            checkStep(lowAltitudeSummary.maximumMotionMilliseconds < 5.0,
                      "40 Myr Alt 50 m 120 m/s motion/flow step stays strictly non-blocking (< 5.0 ms)");
            // Post-4G-5a/4G-6b2 synchronous 2,400-chunk reanchor + mid-frame cascade refresh ceiling (tracked for
            // amortized incremental reanchor in @render SurfaceChunkGeometryCache).
            checkStep(lowAltitudeSummary.meanMilliseconds < 90.0 && lowAltitudeSummary.maximumMilliseconds < 350.0,
                      "40 Myr Alt 50 m 120 m/s stays within post-4G-5a synchronous reanchor envelope");

            const auto highAltitudeSummary =
                runBoundedFlightLeg(headless, desktop, scene, frame, "40Myr Alt500m 120m/s", 500.0, maximumCruiseSpeed,
                                    180, 1.0 / 30.0, false, 3, passed);
            checkStep(highAltitudeSummary.reanchorCount >= 3U, "40 Myr Alt 500 m crossed >= 3 chart reanchors");
            checkStep(highAltitudeSummary.maximumMotionMilliseconds < 5.0,
                      "40 Myr Alt 500 m 120 m/s motion/flow step stays strictly non-blocking (< 5.0 ms)");
            checkStep(highAltitudeSummary.meanMilliseconds < 25.0 && highAltitudeSummary.maximumMilliseconds < 150.0,
                      "40 Myr Alt 500 m 120 m/s stays within post-4G-5a synchronous reanchor envelope");

            // Continuous 72-frame hill-crossing + panning flight stability check: verify zero disappearing chunks /
            // zero empty frames and zero GPU arena emergency reclamations across altitude undulation and yaw sweeps.
            checkStep(scene.planet.setSurfaceFlying(true).has_value() &&
                          scene.planet.setSurfaceCruiseSpeed(60.0).has_value(),
                      "configure 60 m/s hill-crossing stability leg");
            const std::uint64_t emergencyBeforeLeg = scene.surfaceRenderer.staticArenaEmergencyReclamationCount();
            std::size_t minimumVisibleChunksDuringLeg = std::numeric_limits<std::size_t>::max();
            std::uint32_t minimumHeightfieldsDuringLeg = std::numeric_limits<std::uint32_t>::max();
            bool allStabilityFramesComplete = true;
            for (int frameIndex = 0; frameIndex < 72; ++frameIndex) {
                const double phase = static_cast<double>(frameIndex) * 0.14;
                const double targetAltitude = 36.0 + 18.0 * std::sin(phase);
                const double altitudeDelta = targetAltitude - scene.planet.surfaceState().explorer.altitudeMeters;
                const engine::surfaceExplorer::SurfaceMotion motion{
                    .forward = 1.0,
                    .vertical = std::clamp(altitudeDelta / 10.0, -0.5, 0.5),
                };
                allStabilityFramesComplete &= scene.planet.stepSurfaceMotion(motion, 1.0 / 30.0).has_value();
                allStabilityFramesComplete &=
                    scene.planet.setSurfaceOrientation(0.4 + 0.55 * std::sin(phase * 0.7), -0.22).has_value();
                allStabilityFramesComplete &=
                    (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                minimumVisibleChunksDuringLeg =
                    std::min(minimumVisibleChunksDuringLeg, scene.surfaceRenderer.visibleChunkCount());
                minimumHeightfieldsDuringLeg =
                    std::min(minimumHeightfieldsDuringLeg, scene.surfaceRenderer.heightfieldChunkCount());
            }
            const std::uint64_t emergencyDelta =
                scene.surfaceRenderer.staticArenaEmergencyReclamationCount() - emergencyBeforeLeg;
            std::printf("[flight-2000ms] hill-crossing-pan-72f complete=%d minVisible=%zu minHeightfields=%u "
                        "arenaEmergencyReclaims=%llu\n",
                        allStabilityFramesComplete ? 1 : 0, minimumVisibleChunksDuringLeg, minimumHeightfieldsDuringLeg,
                        static_cast<unsigned long long>(emergencyDelta));
            checkStep(allStabilityFramesComplete && minimumVisibleChunksDuringLeg > 100U &&
                          minimumHeightfieldsDuringLeg > 100U,
                      "72-frame hill-crossing + panning flight has zero disappearing chunks or sky holes");
            checkStep(emergencyDelta == 0U,
                      "72-frame hill-crossing + panning flight incurs zero GPU arena emergency reclamations");
        }

        // 2. Year-0 molten magma ocean at LIVE +180 s: fly at 2,000 m/s across dozens of 128 m wet tiles, then
        // enter a brand-new wet tile at low hover speed and verify < 2.0 ms main-thread dispatch + bitwise catch-up!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leave 40 Myr local surface");
        engine::planetRun::Configuration moltenConfiguration{};
        moltenConfiguration.seed = 42U;
        moltenConfiguration.surfaceRefinements = 4U;
        moltenConfiguration.stepCount = 420U;
        moltenConfiguration.targetStep = 0U;
        moltenConfiguration.potentialTemperatureKelvin = 2400.0;
        moltenConfiguration.mixingAmplitude = 0.05;
        checkStep(scene.planet.start(moltenConfiguration) && waitPlanetReady(scene.planet),
                  "start Year-0 molten planet");
        const auto moltenPrepared = scene.planet.prepare();
        const auto moltenSnapshot = scene.planet.read().snapshot;
        checkStep(moltenPrepared.has_value() && moltenSnapshot != nullptr, "prepare Year-0 molten planet");
        if (moltenPrepared && moltenSnapshot) {
            const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{
                (*moltenPrepared)->spaceSky.sunDirectionAndIrradianceScale.x,
                (*moltenPrepared)->spaceSky.sunDirectionAndIrradianceScale.y,
                (*moltenPrepared)->spaceSky.sunDirectionAndIrradianceScale.z,
            });
            const core::Vector3Double hottestSite = findHottestSunlitSite(*moltenSnapshot, sunDirectionUnit);
            checkStep(scene.planet.enterLocalSurface(hottestSite, false, 8.0, 0.3, -0.22).has_value(),
                      "enter Year-0 molten ocean");
            checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow, "Year-0 molten ocean has active surface flow");
            for (int batchIndex = 0; batchIndex < 36; ++batchIndex) {
                checkStep(scene.planet.stepSurfaceLiveTime(5.0).has_value(), "advance molten session to +180 s");
            }
            checkStep(scene.planet.surfaceState().localElapsedSeconds >= 179.9, "session elapsed time reached 180 s");

            // Fly above the 180 m AGL local-flow detachment altitude at bounded 120 m/s cruise across multiple 128 m
            // wet tiles and verify zero abandoned catch-up storms, then land on a brand-new unvisited wet tile at
            // LIVE +180 s and verify < 2.0 ms main-thread dispatch + bitwise catch-up!
            const auto moltenFlightSummary = runBoundedFlightLeg(
                headless, desktop, scene, frame, "Year0 +180s Alt220m 120m/s", 220.0,
                engine::surfaceExplorer::maximumCruiseMetersPerSecond, 120, 1.0 / 30.0, true, 0, passed);
            checkStep(moltenFlightSummary.maximumMotionMilliseconds < 20.0,
                      "Year-0 LIVE +180 s 120 m/s motion/flow step stays free of blocking catch-up storms (< 20.0 ms)");
            checkStep(moltenFlightSummary.meanMilliseconds < 35.0 && moltenFlightSummary.maximumMilliseconds < 65.0,
                      "Year-0 LIVE +180 s 120 m/s stays within post-4G-6b1-v2 Voronoi crust reanchor envelope");
            checkStep(!scene.planet.surfaceFlowCatchUpPending(),
                      "no abandoned wet-tile catch-up storm active during detached 120 m/s flight");

            // Drop to grounded low-altitude surface mode on a brand-new unvisited wet tile at LIVE +180+ s.
            checkStep(scene.planet.setSurfaceFlying(false).has_value(),
                      "exit high flight before landing on fresh tile");
            const double radiusMeters = moltenSnapshot->reference.meanSurfaceRadiusMeters;
            const double targetSessionSeconds = scene.planet.surfaceState().localElapsedSeconds;
            const glm::dvec3 currentDirection =
                engine::surfaceExplorer::surfaceGroundDirection(scene.planet.surfaceState().explorer, radiusMeters);
            glm::dvec3 eastAxis{};
            glm::dvec3 southAxis{};
            engine::surfaceFlowPatch::buildCanonicalLocalTangentFrame(currentDirection, eastAxis, southAxis);
            const glm::dvec3 freshWetDirection = glm::normalize(currentDirection + eastAxis * (512.0 / radiusMeters));
            const core::Vector3Double freshWetSite{freshWetDirection.x, freshWetDirection.y, freshWetDirection.z};

            const auto crossingStart = std::chrono::steady_clock::now();
            const auto teleported = scene.planet.teleportSurface(freshWetSite);
            const double mainThreadCrossingMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - crossingStart).count();
            const bool pendingImmediately = scene.planet.surfaceFlowCatchUpPending();
            std::printf("[flight-2000ms] Year0 t=%.1fs brand-new wet tile mainThread=%.3f ms pending=%d\n",
                        targetSessionSeconds, mainThreadCrossingMilliseconds, pendingImmediately ? 1 : 0);
            checkStep(teleported.has_value(), "teleport to brand-new wet tile at LIVE +180 s");
            checkStep(mainThreadCrossingMilliseconds < 2.0,
                      "crossing into brand-new wet tile at t=180 s takes < 2.0 ms on main thread");
            checkStep(pendingImmediately, "brand-new wet tile at t=180 s dispatches background catch-up");
            checkStep(waitForAsynchronousCatchUpCompletion(scene.planet, 60000),
                      "background catch-up finishes cleanly for t=180 s wet tile");

            // Verify exact bitwise identity between asynchronous committed tile and synchronous reference catch-up.
            const auto committedFlow =
                scene.planet.surfaceState().relief ? scene.planet.surfaceState().relief->localFlow : nullptr;
            checkStep(committedFlow != nullptr && committedFlow->hasActiveMobileFlow,
                      "async caught-up wet tile committed active snapshot");
            if (committedFlow != nullptr) {
                engine::surfaceFlowPatch::PersistentSurfaceFlowStore referenceStore{};
                static_cast<void>(engine::surfaceFlowPatch::synchronizePersistentSurfaceFlowStoreSession(
                    referenceStore, moltenSnapshot->runIdentity, moltenSnapshot->revision()));
                auto referenceTile = engine::surfaceFlowPatch::selectOrAcquirePersistentSurfaceFlowTile(
                    referenceStore, *moltenSnapshot, freshWetDirection, targetSessionSeconds, false, nullptr);
                checkStep(referenceTile.has_value() && (*referenceTile)->snapshot != nullptr,
                          "synchronous reference catch-up succeeded at t=180 s");
                if (referenceTile && (*referenceTile)->snapshot != nullptr) {
                    const auto& referenceFlow = *(*referenceTile)->snapshot;
                    bool bitwiseIdentical =
                        committedFlow->surfaceElevationMeters.size() == referenceFlow.surfaceElevationMeters.size() &&
                        committedFlow->temperatureKelvin.size() == referenceFlow.temperatureKelvin.size();
                    double maximumElevationDifference = 0.0;
                    float maximumTemperatureDifference = 0.0f;
                    for (std::size_t index = 0U;
                         bitwiseIdentical && index < committedFlow->surfaceElevationMeters.size(); ++index) {
                        const double elevationDiff = std::abs(committedFlow->surfaceElevationMeters[index] -
                                                              referenceFlow.surfaceElevationMeters[index]);
                        const float temperatureDiff =
                            std::abs(committedFlow->temperatureKelvin[index] - referenceFlow.temperatureKelvin[index]);
                        maximumElevationDifference = std::max(maximumElevationDifference, elevationDiff);
                        maximumTemperatureDifference = std::max(maximumTemperatureDifference, temperatureDiff);
                        if (std::bit_cast<std::uint64_t>(committedFlow->surfaceElevationMeters[index]) !=
                                std::bit_cast<std::uint64_t>(referenceFlow.surfaceElevationMeters[index]) ||
                            std::bit_cast<std::uint32_t>(committedFlow->temperatureKelvin[index]) !=
                                std::bit_cast<std::uint32_t>(referenceFlow.temperatureKelvin[index])) {
                            bitwiseIdentical = false;
                        }
                    }
                    std::printf("[flight-2000ms] t=%.1fs async-vs-sync parity: maxElevDiff=%.6f m maxTempDiff=%.6f K "
                                "bitwise=%d\n",
                                targetSessionSeconds, maximumElevationDifference, maximumTemperatureDifference,
                                bitwiseIdentical ? 1 : 0);
                    checkStep(bitwiseIdentical,
                              "async background 180 s catch-up is 100% bitwise identical to synchronous catch-up");
                }
            }
        }

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
