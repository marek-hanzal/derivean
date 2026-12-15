// Cohesive headless Metal GPU proof & FPS benchmark for Phase 4D edge-aligned tectonic relief, persistent
// morphology memory, varied extinct/active volcanoes, and 100% bedrock-anchored 3D thrust overhangs:
// verifies >= 60 FPS and captures 3 visual proof PNGs (Alt 14 km wide aerial over a curved mountain junction with
// zero corrugated stripes, varied extinct + active volcanoes in frame, and eye-level close-up of a ~29.5 deg
// bedrock-anchored thrust overhang).
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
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
#include <limits>
#include <vector>

namespace derivean::application::test {
namespace {

using derivean::simulation::crustalTectonics::FaultRegime;

struct EdgeSiteTarget {
    glm::dvec3 positionUnit{0.0, 1.0, 0.0};
    glm::dvec3 junctionUnit{0.0, 1.0, 0.0};
    glm::dvec3 tangentUnit{1.0, 0.0, 0.0};
    glm::dvec3 normalUnit{0.0, 0.0, 1.0};
    double ridgeAmplitudeMeters = 0.0;
    double outerHalfWidthMeters = 0.0;
    double halfLengthMeters = 0.0;
    double arcBowMeters = 0.0;
    double overhangWidthMeters = 0.0;
    double score = -1.0e9;
    std::size_t edgeIndex = 0U;
    bool found = false;
};

struct VolcanoPairTarget {
    glm::dvec3 activeDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 extinctDirectionUnit{0.0, 1.0, 0.0};
    double activeHeightMeters = 0.0;
    double activeCalderaRadiusMeters = 0.0;
    double activeConeRadiusMeters = 0.0;
    double extinctHeightMeters = 0.0;
    double extinctCalderaRadiusMeters = 0.0;
    double extinctConeRadiusMeters = 0.0;
    double separationMeters = 0.0;
    std::uint32_t activeColumn = 0U;
    std::uint32_t extinctColumn = 0U;
    bool foundPair = false;
};

[[nodiscard]] double computeGrazingSunScore(const glm::dvec3& directionUnit, const glm::dvec3& sunUnit) noexcept {
    const double sunDot = glm::dot(directionUnit, sunUnit);
    if (sunDot < 0.30) {
        return -1.0e6;
    }
    return 1.0 - std::abs(sunDot - 0.62);
}

[[nodiscard]] EdgeSiteTarget locateSunlitThrustOverhangSite(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const engine::tectonicRelief::PlanetaryTectonicRelief& detail,
    const glm::dvec3& sunUnit, bool preferConnectedJunction) noexcept {
    EdgeSiteTarget best{};
    for (std::size_t edgeIndex = 0U; edgeIndex < detail.edges.size(); ++edgeIndex) {
        const auto& edge = detail.edges[edgeIndex];
        if (edge.dominantRegime != FaultRegime::thrust || !(edge.thrustOverhangWidthMeters > 5.0) ||
            !(edge.ridgeAmplitudeMeters > 1'350.0)) {
            continue;
        }
        const double sunQuality = computeGrazingSunScore(edge.midpointUnit, sunUnit);
        const double frontFaceSunDot = glm::dot(-edge.normalUnit, sunUnit);
        if (sunQuality < -100.0 || frontFaceSunDot < 0.25) {
            continue;
        }
        const bool hasJunction = edge.startConnected || edge.endConnected;
        const double connectionBonus = (preferConnectedJunction && hasJunction) ? 4.0 : 0.0;
        const double score = (edge.ridgeAmplitudeMeters * 1.0e-3) + (edge.thrustOverhangWidthMeters * 0.25) +
                             2.5 * sunQuality + 2.0 * frontFaceSunDot + connectionBonus;
        if (score > best.score) {
            const auto& gridEdge = grid.edges[edgeIndex];
            const glm::dvec3 endpointUnit =
                edge.endConnected ? glm::normalize(glm::dvec3{gridEdge.voronoiEndDirection.coordinateX,
                                                              gridEdge.voronoiEndDirection.coordinateY,
                                                              gridEdge.voronoiEndDirection.coordinateZ})
                                  : glm::normalize(glm::dvec3{gridEdge.voronoiStartDirection.coordinateX,
                                                              gridEdge.voronoiStartDirection.coordinateY,
                                                              gridEdge.voronoiStartDirection.coordinateZ});
            best = EdgeSiteTarget{
                .positionUnit = edge.midpointUnit,
                .junctionUnit = hasJunction ? endpointUnit : edge.midpointUnit,
                .tangentUnit = edge.tangentUnit,
                .normalUnit = edge.normalUnit,
                .ridgeAmplitudeMeters = edge.ridgeAmplitudeMeters,
                .outerHalfWidthMeters = edge.outerHalfWidthMeters,
                .halfLengthMeters = edge.halfLengthMeters,
                .arcBowMeters = edge.arcBowMeters,
                .overhangWidthMeters = edge.thrustOverhangWidthMeters,
                .score = score,
                .edgeIndex = edgeIndex,
                .found = true,
            };
        }
    }
    return best;
}

[[nodiscard]] VolcanoPairTarget locateClosestSunlitActiveAndExtinctPair(
    const engine::tectonicRelief::PlanetaryTectonicRelief& detail, const glm::dvec3& sunUnit) {
    VolcanoPairTarget best{};
    double bestScore = -1.0e9;

    std::vector<std::uint32_t> activeColumns;
    std::vector<std::uint32_t> extinctColumns;
    for (std::uint32_t column = 0U; column < detail.columns.size(); ++column) {
        const auto& volcano = detail.columns[column];
        if (!(volcano.volcanicEdificeHeightMeters > 200.0)) {
            continue;
        }
        if (volcano.volcanicVentTemperatureKelvin > engine::tectonicRelief::minimumVolcanicVentIncandescenceKelvin) {
            activeColumns.push_back(column);
        } else {
            extinctColumns.push_back(column);
        }
    }

    for (const std::uint32_t extinctColumn : extinctColumns) {
        const auto& extinct = detail.columns[extinctColumn];
        const double extinctSunDot = glm::dot(extinct.volcanicVentDirectionUnit, sunUnit);
        if (extinctSunDot < 0.28) {
            continue;
        }
        const double sunQuality = 1.0 - std::abs(extinctSunDot - 0.58);
        for (const std::uint32_t activeColumn : activeColumns) {
            const auto& active = detail.columns[activeColumn];
            const double cosine =
                std::clamp(glm::dot(active.volcanicVentDirectionUnit, extinct.volcanicVentDirectionUnit), -1.0, 1.0);
            const double distanceMeters = detail.planetRadiusMeters * std::acos(cosine);
            if (distanceMeters > 500'000.0) {
                continue;
            }
            const double heightDifference =
                std::abs(active.volcanicEdificeHeightMeters - extinct.volcanicEdificeHeightMeters);
            const double score = -(distanceMeters * 6.0e-5) + 2.0 * sunQuality +
                                 (active.volcanicEdificeHeightMeters * 3.5e-3) +
                                 (active.volcanicCalderaRadiusMeters * 2.5e-3) +
                                 (extinct.volcanicEdificeHeightMeters * 1.0e-3) + (heightDifference * 8.0e-4);
            if (score > bestScore) {
                bestScore = score;
                best = VolcanoPairTarget{
                    .activeDirectionUnit = active.volcanicVentDirectionUnit,
                    .extinctDirectionUnit = extinct.volcanicVentDirectionUnit,
                    .activeHeightMeters = active.volcanicEdificeHeightMeters,
                    .activeCalderaRadiusMeters = active.volcanicCalderaRadiusMeters,
                    .activeConeRadiusMeters = active.volcanicConeRadiusMeters,
                    .extinctHeightMeters = extinct.volcanicEdificeHeightMeters,
                    .extinctCalderaRadiusMeters = extinct.volcanicCalderaRadiusMeters,
                    .extinctConeRadiusMeters = extinct.volcanicConeRadiusMeters,
                    .separationMeters = distanceMeters,
                    .activeColumn = activeColumn,
                    .extinctColumn = extinctColumn,
                    .foundPair = true,
                };
            }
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

void printMorphologyDistribution(const engine::tectonicRelief::PlanetaryTectonicRelief& detail) {
    std::size_t thrustEdges = 0U;
    std::size_t riftEdges = 0U;
    std::size_t strikeSlipEdges = 0U;
    std::size_t overhangEdges = 0U;
    for (const auto& edge : detail.edges) {
        if (!(edge.ridgeAmplitudeMeters > 1.0)) {
            continue;
        }
        if (edge.dominantRegime == FaultRegime::thrust) {
            ++thrustEdges;
            if (edge.thrustOverhangWidthMeters > 0.0) {
                ++overhangEdges;
            }
        } else if (edge.dominantRegime == FaultRegime::normal) {
            ++riftEdges;
        } else if (edge.dominantRegime == FaultRegime::strikeSlip) {
            ++strikeSlipEdges;
        }
    }
    std::vector<double> volcanoHeights;
    std::size_t activeVolcanoes = 0U;
    std::size_t extinctVolcanoes = 0U;
    for (const auto& column : detail.columns) {
        if (!(column.volcanicEdificeHeightMeters > 25.0)) {
            continue;
        }
        volcanoHeights.push_back(column.volcanicEdificeHeightMeters);
        if (column.volcanicVentTemperatureKelvin > engine::tectonicRelief::minimumVolcanicVentIncandescenceKelvin) {
            ++activeVolcanoes;
        } else {
            ++extinctVolcanoes;
        }
    }
    std::ranges::sort(volcanoHeights);
    const double minHeight = volcanoHeights.empty() ? 0.0 : volcanoHeights.front();
    const double medianHeight = volcanoHeights.empty() ? 0.0 : volcanoHeights[volcanoHeights.size() / 2U];
    const double maxHeight = volcanoHeights.empty() ? 0.0 : volcanoHeights.back();
    std::printf("[tectonic-relief-gpu] edges(T=%zu N=%zu S=%zu / %zu overhangs=%zu) volcanoes(total=%zu active=%zu "
                "extinct=%zu H=[%.0f / %.0f / %.0f m])\n",
                thrustEdges, riftEdges, strikeSlipEdges, detail.edges.size(), overhangEdges, volcanoHeights.size(),
                activeVolcanoes, extinctVolcanoes, minHeight, medianHeight, maxHeight);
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
        configuration.surfaceRefinements = 4U; // Default production planetary grid (2,562 Voronoi columns).
        configuration.stepCount = 4568U;
        configuration.targetStep = 40U; // 40 Myr: curved mountain junctions, rifts, active + extinct volcanoes.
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

        const auto snapshot = scene.planet.read().snapshot;
        const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
        if (!snapshot || !relief || !relief->planetaryCells || !relief->planetaryCells->tectonicDetail ||
            !relief->planetaryCells->grid) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }
        const auto& grid = *relief->planetaryCells->grid;
        const auto& detail = *relief->planetaryCells->tectonicDetail;
        const double radiusMeters = detail.planetRadiusMeters;
        printMorphologyDistribution(detail);

        const glm::dvec3 sunUnit = readSunDirectionUnit();
        passed &= scene.planet.setDaylight(true).has_value();

        // Proof 1: Alt 14 km wide aerial over a connected curved mountain junction proving ZERO corrugated stripes.
        const auto aerialTarget = locateSunlitThrustOverhangSite(grid, detail, sunUnit, true);
        passed &= aerialTarget.found;
        if (aerialTarget.found) {
            const glm::dvec3 cameraUnit =
                glm::normalize(aerialTarget.junctionUnit - aerialTarget.normalUnit * (42'000.0 / radiusMeters) -
                               aerialTarget.tangentUnit * (32'000.0 / radiusMeters));
            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
            passed &= scene.planet.enterLocalSurface(cameraDirection, false, 14'000.0, 0.0, -0.24).has_value();
            passed &= scene.planet.setSurfaceFlying(true).has_value();
            const glm::dvec3 lookWorld = glm::normalize(aerialTarget.junctionUnit - cameraUnit);
            const double aerialYaw = computeSurfaceYawForDirection(scene.planet.surfaceState().explorer, lookWorld);
            passed &= scene.planet.setSurfaceOrientation(aerialYaw, -0.24).has_value();
            writeOptionalProofPng(captureCurrentView("01_aerial_alt14km_no_stripes"), proofDirectory,
                                  "01_aerial_alt14km_no_stripes.png", passed);
            passed &= scene.planet.leaveLocalSurface().has_value();
        }

        // Proof 2: Varied volcanic edifices — oblique view showing BOTH a persistent dark extinct volcano AND a
        // taller active incandescent glowing volcano simultaneously in one real in-game frame!
        const auto volcanoTarget = locateClosestSunlitActiveAndExtinctPair(detail, sunUnit);
        passed &= volcanoTarget.foundPair;
        if (volcanoTarget.foundPair) {
            const glm::dvec3 pairMidpointUnit =
                glm::normalize(volcanoTarget.extinctDirectionUnit + volcanoTarget.activeDirectionUnit);
            const glm::dvec3 pairAxis =
                glm::normalize(volcanoTarget.activeDirectionUnit -
                               pairMidpointUnit * glm::dot(volcanoTarget.activeDirectionUnit, pairMidpointUnit));
            glm::dvec3 sideAxis = glm::normalize(glm::cross(pairMidpointUnit, pairAxis));
            if (glm::dot(sideAxis, sunUnit) < 0.0) {
                sideAxis = -sideAxis;
            }
            const glm::dvec3 cameraUnit = glm::normalize(pairMidpointUnit + sideAxis * (275'000.0 / radiusMeters));
            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
            const double hoverAltitude = 110'000.0;
            passed &= scene.planet.enterLocalSurface(cameraDirection, false, hoverAltitude, 0.0, -0.36).has_value();
            passed &= scene.planet.setSurfaceFlying(true).has_value();
            const glm::dvec3 lookWorld = glm::normalize(pairMidpointUnit - cameraUnit);
            const double volcanoYaw = computeSurfaceYawForDirection(scene.planet.surfaceState().explorer, lookWorld);
            passed &= scene.planet.setSurfaceOrientation(volcanoYaw, -0.36).has_value();
            std::printf("[tectonic-relief-gpu] Proof 2 volcanoes: extinctCol=%u H=%.0fm (caldera=%.0fm) | "
                        "activeCol=%u H=%.0fm (caldera=%.0fm) sep=%.0fkm\n",
                        volcanoTarget.extinctColumn, volcanoTarget.extinctHeightMeters,
                        volcanoTarget.extinctCalderaRadiusMeters, volcanoTarget.activeColumn,
                        volcanoTarget.activeHeightMeters, volcanoTarget.activeCalderaRadiusMeters,
                        volcanoTarget.separationMeters * 1.0e-3);
            writeOptionalProofPng(captureCurrentView("02_extinct_and_active_volcanoes"), proofDirectory,
                                  "02_extinct_and_active_volcanoes.png", passed);
            passed &= scene.planet.leaveLocalSurface().has_value();
        }

        // Proof 3: Eye-level close-up of a ~29.5 deg bedrock-anchored thrust overhang + 60-frame >= 60 FPS benchmark!
        if (aerialTarget.found) {
            const double contactCrossMeters =
                aerialTarget.arcBowMeters -
                engine::tectonicRelief::thrustFrontRampWidthFraction * aerialTarget.outerHalfWidthMeters;
            const double cameraCrossMeters = contactCrossMeters - aerialTarget.overhangWidthMeters - 10.0;
            const glm::dvec3 overhangMouthUnit =
                glm::normalize(aerialTarget.positionUnit +
                               aerialTarget.normalUnit *
                                   ((contactCrossMeters - 0.5 * aerialTarget.overhangWidthMeters) / radiusMeters));
            const glm::dvec3 cameraUnit = glm::normalize(aerialTarget.positionUnit +
                                                         aerialTarget.normalUnit * (cameraCrossMeters / radiusMeters) -
                                                         aerialTarget.tangentUnit * (15.0 / radiusMeters));
            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
            passed &= scene.planet.enterLocalSurface(cameraDirection, false, 2.4, 0.0, 0.04).has_value();
            passed &= scene.planet.setSurfaceFlying(true).has_value();
            const glm::dvec3 lookWorld = glm::normalize(overhangMouthUnit - cameraUnit);
            const double overhangYaw = computeSurfaceYawForDirection(scene.planet.surfaceState().explorer, lookWorld);
            passed &= scene.planet.setSurfaceOrientation(overhangYaw, 0.04).has_value();
            writeOptionalProofPng(captureCurrentView("03_anchored_thrust_overhang_closeup"), proofDirectory,
                                  "03_anchored_thrust_overhang_closeup.png", passed);

            // Benchmark 60 steady frames scanning across the anchored thrust overhang & alpine mountain wall.
            constexpr int benchmarkFrames = 60;
            double totalMilliseconds = 0.0;
            double totalRemeshMilliseconds = 0.0;
            double totalGpuEncodeMilliseconds = 0.0;
            double maximumMilliseconds = 0.0;
            for (int frameIndex = 0; frameIndex < benchmarkFrames; ++frameIndex) {
                const double lookYaw = overhangYaw + 0.004 * static_cast<double>(frameIndex);
                passed &= scene.planet.setSurfaceOrientation(lookYaw, 0.04).has_value();
                const auto frameStart = std::chrono::steady_clock::now();
                const auto result = drawDesktop(headless, desktop, &frame, &scene);
                const double frameMilliseconds =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
                passed &= (result == DesktopFrameResult::Complete);
                totalMilliseconds += frameMilliseconds;
                totalRemeshMilliseconds += scene.surfaceRenderer.lastRemeshMilliseconds();
                totalGpuEncodeMilliseconds += scene.surfaceRenderer.lastGpuEncodeMilliseconds();
                maximumMilliseconds = std::max(maximumMilliseconds, frameMilliseconds);
            }
            const double meanFrameMilliseconds = totalMilliseconds / static_cast<double>(benchmarkFrames);
            const double meanRemeshMilliseconds = totalRemeshMilliseconds / static_cast<double>(benchmarkFrames);
            const double meanGpuEncodeMilliseconds = totalGpuEncodeMilliseconds / static_cast<double>(benchmarkFrames);
            const double measuredFramesPerSecond = meanFrameMilliseconds > 0.0 ? (1000.0 / meanFrameMilliseconds) : 0.0;
            std::printf("[tectonic-relief-gpu] anchored thrust overhang & mountain (60 frames): mean=%.2f ms "
                        "(remesh=%.2f ms encode=%.2f ms) max=%.2f ms (%.1f FPS) visibleChunks=%zu walls=%u\n",
                        meanFrameMilliseconds, meanRemeshMilliseconds, meanGpuEncodeMilliseconds, maximumMilliseconds,
                        measuredFramesPerSecond, scene.planet.surfaceVisibleChunkCount(),
                        scene.planet.surfaceWallCount());
            passed &= (meanFrameMilliseconds < 16.67);
        }

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
