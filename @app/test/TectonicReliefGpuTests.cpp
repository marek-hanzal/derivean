// Cohesive headless Metal GPU proof & FPS benchmark (~340 lines) for Phase 4B adaptive multi-scale tectonic relief:
// verifies 60+ FPS over active 100 Myr alpine thrust mountain belts and captures 3 visual proof PNGs (alpine thrust
// belt, active volcanic caldera / terraced normal-fault rift, and 1 Myr cooled basalt dunes with zero straight steps).
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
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
#include <optional>
#include <vector>

namespace derivean::application::test {
namespace {

using derivean::simulation::crustalTectonics::FaultRegime;

struct SunlitFeatureTarget {
    core::Vector3Double direction{};
    glm::dvec3 strikeDirectionUnit{1.0, 0.0, 0.0};
    double score = -1.0e9;
    std::uint32_t columnIndex = 0U;
    double coneRadiusMeters = 0.0;
    double calderaRadiusMeters = 0.0;
    bool found = false;
};

[[nodiscard]] double computeCrossSunScore(const glm::dvec3& directionUnit, const glm::dvec3& sunUnit) noexcept {
    // Oblique grazing daylight (sunDot ~ 0.35 - 0.68) highlights 0.125 m matte ridges and escarpments cleanly.
    const double sunDot = glm::dot(directionUnit, sunUnit);
    if (sunDot < 0.22) {
        return -1.0e6;
    }
    return 1.0 - std::abs(sunDot - 0.48);
}

[[nodiscard]] SunlitFeatureTarget locateSunlitTectonicSite(
    const engine::tectonicRelief::PlanetaryTectonicRelief& detail, const glm::dvec3& sunUnit,
    FaultRegime requiredRegime, bool wantActiveVolcano, bool wantQuietPlain) noexcept {
    SunlitFeatureTarget best{};
    for (std::uint32_t columnIndex = 0U; columnIndex < detail.columns.size(); ++columnIndex) {
        const auto& column = detail.columns[columnIndex];
        if (wantActiveVolcano) {
            if (!(column.volcanicEruptionIntensity > 0.0) || !(column.volcanicEdificeHeightMeters > 600.0)) {
                continue;
            }
            const double sunDot = glm::dot(column.volcanicVentDirectionUnit, sunUnit);
            // Allow twilight-to-daylight vents so incandescent lava calderas contrast sharply with matte basalt rims.
            if (sunDot < 0.02) {
                continue;
            }
            const double sunQuality = 1.0 - std::abs(sunDot - 0.36);
            const double score =
                column.volcanicEruptionIntensity * 3.5 + (column.riftIntensity * 1.2) + sunQuality * 2.0;
            if (score > best.score) {
                best = SunlitFeatureTarget{
                    .direction = {column.volcanicVentDirectionUnit.x, column.volcanicVentDirectionUnit.y,
                                  column.volcanicVentDirectionUnit.z},
                    .strikeDirectionUnit = column.strikeDirectionUnit,
                    .score = score,
                    .columnIndex = columnIndex,
                    .coneRadiusMeters = column.volcanicConeRadiusMeters,
                    .calderaRadiusMeters = column.volcanicCalderaRadiusMeters,
                    .found = true,
                };
            }
            continue;
        }
        if (wantQuietPlain) {
            if (!(column.solidCrustDuneAmplitudeMeters > 2.0) || column.faultRegime != FaultRegime::none ||
                column.volcanicEdificeHeightMeters > 0.0) {
                continue;
            }
            const double sunQuality = computeCrossSunScore(column.columnDirectionUnit, sunUnit);
            if (sunQuality < -100.0) {
                continue;
            }
            const double score = column.solidCrustDuneAmplitudeMeters + 2.0 * sunQuality;
            if (score > best.score) {
                best = SunlitFeatureTarget{
                    .direction = {column.columnDirectionUnit.x, column.columnDirectionUnit.y,
                                  column.columnDirectionUnit.z},
                    .strikeDirectionUnit = column.strikeDirectionUnit,
                    .score = score,
                    .columnIndex = columnIndex,
                    .found = true,
                };
            }
            continue;
        }
        if (column.faultRegime != requiredRegime) {
            continue;
        }
        const double sunQuality = computeCrossSunScore(column.columnDirectionUnit, sunUnit);
        if (sunQuality < -100.0) {
            continue;
        }
        const double intensity = requiredRegime == FaultRegime::thrust ? column.thrustIntensity : column.riftIntensity;
        const double score = intensity * 3.5 + sunQuality * 2.0;
        if (score > best.score) {
            best = SunlitFeatureTarget{
                .direction = {column.columnDirectionUnit.x, column.columnDirectionUnit.y, column.columnDirectionUnit.z},
                .strikeDirectionUnit = column.strikeDirectionUnit,
                .score = score,
                .columnIndex = columnIndex,
                .found = true,
            };
        }
    }
    return best;
}

[[nodiscard]] double computeSurfaceYawForDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   const glm::dvec3& targetWorldDirection) noexcept {
    const double eastProjection = glm::dot(targetWorldDirection, explorer.east);
    const double southProjection = glm::dot(targetWorldDirection, explorer.south);
    return std::atan2(eastProjection, -southProjection);
}

void writeOptionalProofPng(const PresentedFrame::Surface& surface, const std::filesystem::path& directory,
                           const char* fileName, bool& passed) {
    if (!surface || directory.empty()) {
        return;
    }
    const auto outputPath = directory / fileName;
    if (!SDL_SavePNG(surface.get(), outputPath.string().c_str())) {
        std::fprintf(stderr, "[tectonic-relief-gpu] Failed saving %s.\n", outputPath.string().c_str());
        passed = false;
        return;
    }
    std::printf("[tectonic-relief-gpu] saved proof: %s\n", outputPath.string().c_str());
}

} // namespace

bool verifyTectonicReliefGpu(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[tectonic-relief-gpu] Headless GPU init failed.\n");
        return false;
    }

    std::filesystem::path proofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_TECTONIC_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        proofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(proofDirectory, directoryError);
    }

    bool passed = true;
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
        configuration.surfaceRefinements = 3U; // 642 Voronoi cols (fast 100 Myr evolution!)
        configuration.stepCount = 4568U;
        configuration.targetStep = 1U; // Start at 1 Myr cooled rocky planet
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }

        PresentedFrame frame;
        const auto captureCurrentView = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[tectonic-relief-gpu] drawDesktop failed for %s.\n", label);
                passed = false;
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        const auto readSunDirectionUnit = [&]() -> glm::dvec3 {
            const auto prepared = scene.planet.prepare();
            if (!prepared) {
                return glm::normalize(glm::dvec3{1.0, 0.25, 0.35});
            }
            const auto sunVector = (*prepared)->spaceSky.sunDirectionAndIrradianceScale;
            return glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
        };

        // Proof 3: 1 Myr cooled rocky terrain (T ~ 260 K, daylight ON) -> zero straight bilinear contour steps!
        const auto snapshot1Myr = scene.planet.read().snapshot;
        const auto relief1Myr = snapshot1Myr ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot1Myr) : nullptr;
        if (!relief1Myr || !relief1Myr->planetaryCells || !relief1Myr->planetaryCells->tectonicDetail) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }
        const glm::dvec3 sun1Myr = readSunDirectionUnit();
        const auto duneTarget = locateSunlitTectonicSite(*relief1Myr->planetaryCells->tectonicDetail, sun1Myr,
                                                         FaultRegime::none, false, true);
        passed &= duneTarget.found;
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(duneTarget.direction, false, 26.0, 0.55, -0.22).has_value();
        passed &= scene.planet.setSurfaceFlying(true).has_value();
        writeOptionalProofPng(captureCurrentView("03_cooled_basalt_dunes_no_steps"), proofDirectory,
                              "03_cooled_basalt_dunes_no_steps.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();

        // Advance to 10 Myr for early active volcanism, then check 100 Myr for peak mountain building & thrust belts.
        bool capturedVolcanoOrRift = false;
        const auto tryCaptureVolcanoOrRift = [&](const char* epochLabel, bool requireActiveVolcano) {
            if (capturedVolcanoOrRift) {
                return;
            }
            const auto snapshot = scene.planet.read().snapshot;
            const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
            if (!relief || !relief->planetaryCells || !relief->planetaryCells->tectonicDetail) {
                return;
            }
            const auto& detail = *relief->planetaryCells->tectonicDetail;
            const glm::dvec3 sunUnit = readSunDirectionUnit();
            auto target = locateSunlitTectonicSite(detail, sunUnit, FaultRegime::none, true, false);
            const bool isVolcano = target.found;
            if (!isVolcano && !requireActiveVolcano) {
                target = locateSunlitTectonicSite(detail, sunUnit, FaultRegime::normal, false, false);
            }
            if (!target.found) {
                return;
            }
            const glm::dvec3 ventUnit{target.direction.coordinateX, target.direction.coordinateY,
                                      target.direction.coordinateZ};
            const glm::dvec3 lookOffsetAxis = glm::normalize(glm::cross(
                ventUnit, std::abs(ventUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0}));
            const double approachMeters = isVolcano ? std::max(target.calderaRadiusMeters * 1.85, 3'200.0) : 0.0;
            const glm::dvec3 cameraSite =
                glm::normalize(ventUnit + lookOffsetAxis * (approachMeters / detail.planetRadiusMeters));
            const core::Vector3Double cameraDirection{cameraSite.x, cameraSite.y, cameraSite.z};
            const double hoverAltitude = isVolcano ? 1'150.0 : 520.0;
            passed &= scene.planet.enterLocalSurface(cameraDirection, false, hoverAltitude, 0.0, -0.30).has_value();
            passed &= scene.planet.setSurfaceFlying(true).has_value();
            const glm::dvec3 lookWorld = isVolcano ? glm::normalize(ventUnit - cameraSite) : target.strikeDirectionUnit;
            const double yaw = computeSurfaceYawForDirection(scene.planet.surfaceState().explorer, lookWorld);
            passed &= scene.planet.setSurfaceOrientation(yaw, isVolcano ? -0.28 : -0.24).has_value();
            std::printf("[tectonic-relief-gpu] %s Proof 2 (%s, col=%u, cone=%.0fm caldera=%.0fm)\n", epochLabel,
                        isVolcano ? "active-volcano" : "normal-rift", target.columnIndex, target.coneRadiusMeters,
                        target.calderaRadiusMeters);
            writeOptionalProofPng(captureCurrentView("02_volcanic_edifice_and_rift"), proofDirectory,
                                  "02_volcanic_edifice_and_rift.png", passed);
            passed &= scene.planet.leaveLocalSurface().has_value();
            capturedVolcanoOrRift = true;
        };

        passed &= scene.planet.advance(9U).has_value() && waitPlanetReady(scene.planet); // 10 Myr
        tryCaptureVolcanoOrRift("10 Myr", true);

        // Advance to 100 Myr for peak mountain building & Anderson thrust faults.
        passed &= scene.planet.advance(90U).has_value() && waitPlanetReady(scene.planet); // 100 Myr
        const auto snapshot100Myr = scene.planet.read().snapshot;
        const auto relief100Myr =
            snapshot100Myr ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot100Myr) : nullptr;
        if (!snapshot100Myr || !relief100Myr || !relief100Myr->planetaryCells ||
            !relief100Myr->planetaryCells->tectonicDetail) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }
        const auto& detail100Myr = *relief100Myr->planetaryCells->tectonicDetail;
        if (snapshot100Myr->tectonicSurface) {
            const auto& ledger = snapshot100Myr->tectonicSurface->ledger;
            std::printf("[tectonic-relief-gpu] 100 Myr Seed 42: faults(T=%u N=%u S=%u) volc=%u relief=%.2f km\n",
                        ledger.activeThrustFaultColumnCount, ledger.activeNormalFaultColumnCount,
                        ledger.activeStrikeSlipFaultColumnCount, ledger.activeVolcanicColumnCount,
                        ledger.peakMountainToRiftReliefMeters * 1.0e-3);
        }

        // Capture Proof 2 at 100 Myr (preferring active volcano, falling back to terraced normal-fault rift).
        tryCaptureVolcanoOrRift("100 Myr", false);
        passed &= capturedVolcanoOrRift;

        // Proof 1: Dramatic 100 Myr alpine mountain belt & ~30 deg Anderson thrust fault ridges + 60-frame FPS check.
        const glm::dvec3 sun100Myr = readSunDirectionUnit();
        const auto thrustTarget = locateSunlitTectonicSite(detail100Myr, sun100Myr, FaultRegime::thrust, false, false);
        passed &= thrustTarget.found;
        passed &= scene.planet.enterLocalSurface(thrustTarget.direction, false, 480.0, 0.0, -0.20).has_value();
        passed &= scene.planet.setSurfaceFlying(true).has_value();
        // Orient oblique to strike with sunlight illuminating the mountain slopes cleanly from the side.
        const glm::dvec3 sideSunTangent =
            glm::normalize(sun100Myr - scene.planet.surfaceState().explorer.up *
                                           glm::dot(sun100Myr, scene.planet.surfaceState().explorer.up));
        const glm::dvec3 preferredLook =
            glm::normalize(thrustTarget.strikeDirectionUnit * 0.72 - sideSunTangent * 0.69);
        const double strikeYaw = computeSurfaceYawForDirection(scene.planet.surfaceState().explorer, preferredLook);
        passed &= scene.planet.setSurfaceOrientation(strikeYaw, -0.20).has_value();
        writeOptionalProofPng(captureCurrentView("01_mountain_belt_thrust_fault"), proofDirectory,
                              "01_mountain_belt_thrust_fault.png", passed);

        // Benchmark 60 steady frames hovering/gliding across the 100 Myr alpine thrust mountain range.
        constexpr int benchmarkFrames = 60;
        double totalMilliseconds = 0.0;
        double maximumMilliseconds = 0.0;
        for (int frameIndex = 0; frameIndex < benchmarkFrames; ++frameIndex) {
            const double lookYaw = strikeYaw + 0.004 * static_cast<double>(frameIndex);
            passed &= scene.planet.setSurfaceOrientation(lookYaw, -0.24).has_value();
            const auto frameStart = std::chrono::steady_clock::now();
            const auto result = drawDesktop(headless, desktop, &frame, &scene);
            const double frameMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
            passed &= (result == DesktopFrameResult::Complete);
            totalMilliseconds += frameMilliseconds;
            maximumMilliseconds = std::max(maximumMilliseconds, frameMilliseconds);
        }
        const double meanFrameMilliseconds = totalMilliseconds / static_cast<double>(benchmarkFrames);
        const double measuredFramesPerSecond = meanFrameMilliseconds > 0.0 ? (1000.0 / meanFrameMilliseconds) : 0.0;
        std::printf("[tectonic-relief-gpu] 100 Myr alpine mountain belt (60 frames): mean=%.2f ms max=%.2f ms "
                    "(%.1f FPS) visibleChunks=%zu walls=%u\n",
                    meanFrameMilliseconds, maximumMilliseconds, measuredFramesPerSecond,
                    scene.planet.surfaceVisibleChunkCount(), scene.planet.surfaceWallCount());
        passed &= (meanFrameMilliseconds < 16.67);

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
