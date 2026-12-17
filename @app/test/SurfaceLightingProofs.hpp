#pragma once

#include "SurfaceLightingFixtures.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <thread>

namespace derivean::application::test {

struct LightingProofSite {
    glm::dvec3 targetUnit{0.0, 1.0, 0.0};
    glm::dvec3 cameraUnit{0.0, 1.0, 0.0};
    glm::dvec3 uphillNormalUnit{0.0, 0.0, 1.0};
    glm::dvec3 strikeTangentUnit{1.0, 0.0, 0.0};
    double radiusMeters = 6.371e6;
    double heightJumpMeters = 0.0;
    double hotSkinKelvin = 0.0;
    double coldSkinKelvin = 0.0;
    bool found = false;
};

[[nodiscard]] inline bool waitPlanetReadyTimeout(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

// Finds a low-sun mountain escarpment directly adjacent to an active blazing volcanic fissure (> 1,400 K),
// placing the camera over cooled solid rock looking across BOTH the shadowed canyon wall and the glowing lava.
[[nodiscard]] inline LightingProofSite findLowSunShadowAndLavaAerialSite(const engine::planetRun::Snapshot& snapshot,
                                                                         const glm::dvec3& sunDirectionUnit) {
    LightingProofSite best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return best;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    double bestScore = -1.0e9;
    std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const float firstSkin = cells.cellSurfaceTemperaturesKelvin[firstIndex];
        const float secondSkin = cells.cellSurfaceTemperaturesKelvin[secondIndex];
        const bool firstHot = firstSkin >= 1450.0f && secondSkin <= 360.0f;
        const bool secondHot = secondSkin >= 1450.0f && firstSkin <= 360.0f;
        if (!firstHot && !secondHot) {
            continue;
        }
        const std::uint32_t hotCell = firstHot ? firstIndex : secondIndex;
        const std::uint32_t coldCell = firstHot ? secondIndex : firstIndex;
        const double heightJumpMeters =
            std::abs(cells.cellElevationsMeters[coldCell] - cells.cellElevationsMeters[hotCell]);
        if (heightJumpMeters < 1100.0) {
            continue;
        }

        const auto& hotVector = grid.cellDirections[hotCell];
        const auto& coldVector = grid.cellDirections[coldCell];
        const glm::dvec3 hotUnit{hotVector.coordinateX, hotVector.coordinateY, hotVector.coordinateZ};
        const glm::dvec3 coldUnit{coldVector.coordinateX, coldVector.coordinateY, coldVector.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(hotUnit + coldUnit);
        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        // Low grazing sun (7 to 26 deg) casts dramatic sweeping horizon shadows across mountains and valleys.
        if (sunDot < 0.12 || sunDot > 0.44) {
            continue;
        }
        const glm::dvec3 coldFromHotRaw = coldUnit - hotUnit;
        const glm::dvec3 coldTangent = coldFromHotRaw - midpointUnit * glm::dot(coldFromHotRaw, midpointUnit);
        if (!(glm::length(coldTangent) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 coldNormalUnit = glm::normalize(coldTangent);
        const glm::dvec3 strikeTangentUnit = glm::normalize(glm::cross(midpointUnit, coldNormalUnit));

        // Position camera over cool solid rock looking diagonally across the shadowed escarpment toward the fissure.
        const glm::dvec3 candidateCameraUnit =
            glm::normalize(coldUnit + coldNormalUnit * (18'000.0 / cells.referenceRadiusMeters) +
                           strikeTangentUnit * (16'000.0 / cells.referenceRadiusMeters));
        const auto cameraSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, candidateCameraUnit, probeHint, nullptr);
        if (cameraSample.surfaceTemperatureKelvin > 360.0f) {
            continue;
        }

        const double score = static_cast<double>(cells.cellSurfaceTemperaturesKelvin[hotCell]) * 0.04 +
                             heightJumpMeters * 0.012 + (1.0 - std::abs(sunDot - 0.22)) * 35.0;
        if (score > bestScore) {
            bestScore = score;
            best = LightingProofSite{
                .targetUnit = glm::normalize(midpointUnit * 0.55 + hotUnit * 0.45),
                .cameraUnit = candidateCameraUnit,
                .uphillNormalUnit = coldNormalUnit,
                .strikeTangentUnit = strikeTangentUnit,
                .radiusMeters = cells.referenceRadiusMeters,
                .heightJumpMeters = heightJumpMeters,
                .hotSkinKelvin = static_cast<double>(cells.cellSurfaceTemperaturesKelvin[hotCell]),
                .coldSkinKelvin = static_cast<double>(cameraSample.surfaceTemperatureKelvin),
                .found = true,
            };
        }
    }
    return best;
}

[[nodiscard]] inline LightingProofSite findLowSunStratifiedCliffSite(const engine::planetRun::Snapshot& snapshot,
                                                                     const glm::dvec3& sunDirectionUnit) {
    LightingProofSite best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return best;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    double bestScore = -1.0e9;
    std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const double firstElevation = cells.cellElevationsMeters[firstIndex];
        const double secondElevation = cells.cellElevationsMeters[secondIndex];
        const double heightJumpMeters = std::abs(firstElevation - secondElevation);
        if (heightJumpMeters < 1000.0) {
            continue;
        }
        const std::uint32_t highCell = firstElevation >= secondElevation ? firstIndex : secondIndex;
        const std::uint32_t lowCell = firstElevation >= secondElevation ? secondIndex : firstIndex;
        if (cells.cellSurfaceTemperaturesKelvin[highCell] > 380.0f ||
            cells.cellSurfaceTemperaturesKelvin[lowCell] > 380.0f) {
            continue;
        }
        const auto& highVector = grid.cellDirections[highCell];
        const auto& lowVector = grid.cellDirections[lowCell];
        const glm::dvec3 highUnit{highVector.coordinateX, highVector.coordinateY, highVector.coordinateZ};
        const glm::dvec3 lowUnit{lowVector.coordinateX, lowVector.coordinateY, lowVector.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(highUnit + lowUnit);
        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        if (sunDot < 0.20 || sunDot > 0.48) {
            continue;
        }
        const glm::dvec3 uphillRaw = highUnit - lowUnit;
        const glm::dvec3 uphillTangent = uphillRaw - midpointUnit * glm::dot(uphillRaw, midpointUnit);
        if (!(glm::length(uphillTangent) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 uphillNormalUnit = glm::normalize(uphillTangent);
        const glm::dvec3 strikeTangentUnit = glm::normalize(glm::cross(midpointUnit, uphillNormalUnit));
        const double cliffFaceSunDot = glm::dot(-uphillNormalUnit, sunDirectionUnit);
        if (cliffFaceSunDot < 0.22 || cliffFaceSunDot > 0.72) {
            continue;
        }
        const double damage = cells.cellPlasticDamages.size() == grid.totalCellCount
                                  ? 0.5 * (cells.cellPlasticDamages[firstIndex] + cells.cellPlasticDamages[secondIndex])
                                  : 0.0;
        if (damage < 0.05) {
            continue;
        }

        for (int stepIndex = 4; stepIndex <= 28; stepIndex += 2) {
            const double fraction = static_cast<double>(stepIndex) / 32.0;
            const glm::dvec3 probeUnit = glm::normalize(lowUnit * (1.0 - fraction) + highUnit * fraction);
            double probeElevation = 0.0;
            const auto probeSample =
                engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, probeUnit, probeHint, &probeElevation);
            if (!probeSample.stratigraphy.valid || probeSample.surfaceTemperatureKelvin > 360.0f) {
                continue;
            }
            const glm::dvec3 uphillProbe =
                glm::normalize(probeUnit + uphillNormalUnit * (85.0 / cells.referenceRadiusMeters));
            double uphillElevation = 0.0;
            const auto uphillSample =
                engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, uphillProbe, probeHint, &uphillElevation);
            const double localSlope = (uphillElevation - probeElevation) / 85.0;
            if (localSlope < 0.28) {
                continue;
            }
            int visibleContacts = 0;
            double totalContrast = 0.0;
            const double cliffTop = std::max(uphillElevation + 15.0, probeElevation + 90.0);
            for (std::size_t contactSlot = 0U; contactSlot < 3U; ++contactSlot) {
                const double contactHeight = 0.5 * (probeSample.stratigraphy.contactElevationsMeters[contactSlot] +
                                                    uphillSample.stratigraphy.contactElevationsMeters[contactSlot]);
                const double bandContrast = glm::length(probeSample.stratigraphy.bandMatteAlbedosRgb[contactSlot] -
                                                        probeSample.stratigraphy.bandMatteAlbedosRgb[contactSlot + 1U]);
                if (contactHeight >= probeElevation - 2.0 && contactHeight <= cliffTop && bandContrast > 0.12) {
                    ++visibleContacts;
                    totalContrast += bandContrast;
                }
            }
            const double score = static_cast<double>(visibleContacts) * 110.0 + totalContrast * 120.0 +
                                 std::min(localSlope, 1.5) * 120.0 + heightJumpMeters * 0.004 +
                                 (1.0 - std::abs(sunDot - 0.28)) * 25.0;
            if (score > bestScore) {
                bestScore = score;
                best = LightingProofSite{
                    .targetUnit = probeUnit,
                    .uphillNormalUnit = uphillNormalUnit,
                    .strikeTangentUnit = strikeTangentUnit,
                    .radiusMeters = cells.referenceRadiusMeters,
                    .heightJumpMeters = heightJumpMeters,
                    .coldSkinKelvin = static_cast<double>(probeSample.surfaceTemperatureKelvin),
                    .found = true,
                };
            }
        }
    }
    return best;
}

// Finds a steep dark matte rock escarpment rising right beside an active blazing volcanic fissure (> 1,500 K)
// near twilight / low sun so warm incandescent orange GI bounce illuminates the dark matte canyon walls.
[[nodiscard]] inline LightingProofSite findActiveLavaCanyonWallSite(const engine::planetRun::Snapshot& snapshot,
                                                                    const glm::dvec3& sunDirectionUnit) {
    LightingProofSite best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return best;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    double bestScore = -1.0e9;
    std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const float firstSkin = cells.cellSurfaceTemperaturesKelvin[firstIndex];
        const float secondSkin = cells.cellSurfaceTemperaturesKelvin[secondIndex];
        const bool firstHot = firstSkin >= 1500.0f && secondSkin <= 420.0f;
        const bool secondHot = secondSkin >= 1500.0f && firstSkin <= 420.0f;
        if (!firstHot && !secondHot) {
            continue;
        }
        const std::uint32_t hotCell = firstHot ? firstIndex : secondIndex;
        const std::uint32_t coldCell = firstHot ? secondIndex : firstIndex;
        const double coldElevation = cells.cellElevationsMeters[coldCell];
        const double hotElevation = cells.cellElevationsMeters[hotCell];
        const double wallRiseMeters = coldElevation - hotElevation;
        if (wallRiseMeters < 350.0) {
            continue;
        }

        const auto& hotVector = grid.cellDirections[hotCell];
        const auto& coldVector = grid.cellDirections[coldCell];
        const glm::dvec3 hotUnit{hotVector.coordinateX, hotVector.coordinateY, hotVector.coordinateZ};
        const glm::dvec3 coldUnit{coldVector.coordinateX, coldVector.coordinateY, coldVector.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(hotUnit + coldUnit);
        const glm::dvec3 uphillRaw = coldUnit - hotUnit;
        const glm::dvec3 uphillTangent = uphillRaw - midpointUnit * glm::dot(uphillRaw, midpointUnit);
        if (!(glm::length(uphillTangent) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 uphillNormalUnit = glm::normalize(uphillTangent);
        const glm::dvec3 strikeTangentUnit = glm::normalize(glm::cross(midpointUnit, uphillNormalUnit));

        // Step along the hot -> cold edge to the glowing lava shoreline (~850-1050 K) where blazing >1,800 K lava
        // sits immediately below and beside a steep dark matte cold rock escarpment (< 620 K).
        glm::dvec3 chosenCameraUnit = midpointUnit;
        glm::dvec3 chosenTargetUnit = coldUnit;
        double bestLocalScore = -1.0e9;
        for (int stepIndex = 10; stepIndex <= 26; ++stepIndex) {
            const double fraction = static_cast<double>(stepIndex) / 32.0;
            const glm::dvec3 probeUnit = glm::normalize(hotUnit * (1.0 - fraction) + coldUnit * fraction);
            double probeElevation = 0.0;
            const auto probeSample =
                engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, probeUnit, probeHint, &probeElevation);
            if (probeSample.surfaceTemperatureKelvin < 760.0f || probeSample.surfaceTemperatureKelvin > 1180.0f) {
                continue;
            }
            const glm::dvec3 uphillProbe =
                glm::normalize(probeUnit + uphillNormalUnit * (250.0 / cells.referenceRadiusMeters));
            double uphillElevation = 0.0;
            static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, uphillProbe, probeHint,
                                                                                   &uphillElevation));
            const double localSlope = (uphillElevation - probeElevation) / 250.0;
            if (localSlope < 0.04) {
                continue;
            }
            const double targetTemperatureMatch =
                1.0 - std::abs(static_cast<double>(probeSample.surfaceTemperatureKelvin) - 960.0) / 300.0;
            const double localScore = targetTemperatureMatch * 80.0 + std::min(localSlope, 1.5) * 110.0;
            if (localScore > bestLocalScore) {
                bestLocalScore = localScore;
                // Stand slightly uphill on the cooler dark basalt bank looking diagonally across BOTH the blazing
                // volcanic lava channel (downhill/left) and the towering dark matte canyon wall lit by warm GI (right).
                chosenCameraUnit =
                    glm::normalize(probeUnit + uphillNormalUnit * (1400.0 / cells.referenceRadiusMeters) -
                                   strikeTangentUnit * (1200.0 / cells.referenceRadiusMeters));
                chosenTargetUnit =
                    glm::normalize(probeUnit - uphillNormalUnit * (1800.0 / cells.referenceRadiusMeters) +
                                   strikeTangentUnit * (2600.0 / cells.referenceRadiusMeters));
            }
        }
        if (bestLocalScore <= -1.0e8) {
            continue;
        }

        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        // Strong preference for twilight / low sun + highest-temperature active lava (> 2,000 K) for vivid GI bounce.
        const double twilightBonus = (sunDot >= -0.15 && sunDot <= 0.16) ? 110.0 : (sunDot < -0.15 ? 70.0 : 0.0);
        const double score = static_cast<double>(cells.cellSurfaceTemperaturesKelvin[hotCell]) * 0.25 +
                             std::min(wallRiseMeters, 4000.0) * 0.015 + bestLocalScore + twilightBonus;
        if (score > bestScore) {
            bestScore = score;
            best = LightingProofSite{
                .targetUnit = chosenTargetUnit,
                .cameraUnit = chosenCameraUnit,
                .uphillNormalUnit = uphillNormalUnit,
                .strikeTangentUnit = strikeTangentUnit,
                .radiusMeters = cells.referenceRadiusMeters,
                .heightJumpMeters = wallRiseMeters,
                .hotSkinKelvin = static_cast<double>(cells.cellSurfaceTemperaturesKelvin[hotCell]),
                .coldSkinKelvin = static_cast<double>(cells.cellSurfaceTemperaturesKelvin[coldCell]),
                .found = true,
            };
        }
    }
    return best;
}

inline void generatePhase4R2VisualProofs(render::device::GraphicsDevice& headless, ui::DiagnosticHud& desktop,
                                         DesktopScene& scene, PresentedFrame& frame,
                                         const std::filesystem::path& proofDirectory, bool& passed) {
    const auto prepared = scene.planet.prepare();
    const auto snapshot = scene.planet.read().snapshot;
    if (!prepared || !snapshot || !(*prepared)->surfaceMap || !(*prepared)->surfaceMap->grid) {
        passed = false;
        return;
    }

    const auto sunVector = (*prepared)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});

    // Proof 01: 55 Myr L=5 + L=7 sunlit matte orbital globe with smooth continent shading.
    auto globeView = scene.planet.view();
    globeView.daylight = true;
    globeView.flatMap = false;
    globeView.showGrid = false;
    const double cameraAzimuthRadians = std::atan2(sunUnit.z, sunUnit.x) - 0.35;
    const double cameraElevationRadians = std::clamp(std::asin(sunUnit.y) + 0.14, -0.50, 0.50);
    globeView.longitudeRadians = cameraAzimuthRadians;
    globeView.latitudeRadians = cameraElevationRadians;
    globeView.orbitalOrientation =
        engine::camera::orbitalOrientationFromSpherical(cameraAzimuthRadians, cameraElevationRadians);
    globeView.zoom = 1.45;
    passed &= scene.planet.applyView(globeView).has_value();
    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
    savePhaseProofImage(frame.download(), proofDirectory, "01_orbital_globe_smooth_l7.png", passed);

    // Proof 02: Alt 14 km dramatic low-sun aerial showing long horizon shadows + warm orange lava GI + cool HUD K.
    const auto aerialSite = findLowSunShadowAndLavaAerialSite(*snapshot, sunUnit);
    if (aerialSite.found) {
        const core::Vector3Double cameraDirection{aerialSite.cameraUnit.x, aerialSite.cameraUnit.y,
                                                  aerialSite.cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 14'000.0, 0.0, -0.34).has_value();
        const glm::dvec3 lookDirection = glm::normalize(aerialSite.targetUnit - aerialSite.cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double yaw = std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(yaw, -0.34).has_value();
        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        std::printf("[surface-lighting] proof-02 aerial jump=%.0f m hot=%.0f K hudSkin=%.1f K\n",
                    aerialSite.heightJumpMeters, aerialSite.hotSkinKelvin,
                    scene.planet.surfaceState().surfaceSkinTemperatureKelvin);
        savePhaseProofImage(frame.download(), proofDirectory, "02_alt14km_horizon_shadows_and_lava_gi.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    } else {
        std::fprintf(stderr, "[surface-lighting] Failed to locate aerial shadow+lava site.\n");
        passed = false;
    }

    // Proof 03: Alt 6 m eye-level sunlit stratified cliff with sculptural terrain AO, mountain shadows, 0.125 m voxels.
    const auto cliffSite = findLowSunStratifiedCliffSite(*snapshot, sunUnit);
    if (cliffSite.found) {
        const glm::dvec3 cameraUnit =
            glm::normalize(cliffSite.targetUnit - cliffSite.uphillNormalUnit * (135.0 / cliffSite.radiusMeters) +
                           cliffSite.strikeTangentUnit * (85.0 / cliffSite.radiusMeters));
        const glm::dvec3 lookTargetUnit =
            glm::normalize(cliffSite.targetUnit + cliffSite.uphillNormalUnit * (55.0 / cliffSite.radiusMeters));
        const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 6.0, 0.0, 0.08).has_value();
        const glm::dvec3 lookDirection = glm::normalize(lookTargetUnit - cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double yaw = std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(yaw, 0.08).has_value();
        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        std::printf("[surface-lighting] proof-03 cliff jump=%.0f m hudSkin=%.1f K\n", cliffSite.heightJumpMeters,
                    scene.planet.surfaceState().surfaceSkinTemperatureKelvin);
        savePhaseProofImage(frame.download(), proofDirectory, "03_eyelevel_stratified_cliff_shadows_ao.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    } else {
        std::fprintf(stderr, "[surface-lighting] Failed to locate eye-level stratified cliff site.\n");
        passed = false;
    }

    // Proof 04: Alt 14 m dramatic close-up next to active glowing volcanic fissure illuminating matte canyon rock
    // walls.
    const auto lavaSite = findActiveLavaCanyonWallSite(*snapshot, sunUnit);
    if (lavaSite.found) {
        const core::Vector3Double cameraDirection{lavaSite.cameraUnit.x, lavaSite.cameraUnit.y, lavaSite.cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 14.0, 0.0, -0.08).has_value();
        const glm::dvec3 lookDirection = glm::normalize(lavaSite.targetUnit - lavaSite.cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double yaw = std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(yaw, -0.08).has_value();
        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        std::printf("[surface-lighting] proof-04 lava-canyon hot=%.0f K cold=%.0f K wallRise=%.0f m hudSkin=%.1f K\n",
                    lavaSite.hotSkinKelvin, lavaSite.coldSkinKelvin, lavaSite.heightJumpMeters,
                    scene.planet.surfaceState().surfaceSkinTemperatureKelvin);
        savePhaseProofImage(frame.download(), proofDirectory, "04_eyelevel_lava_gi_on_matte_canyon.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    } else {
        std::fprintf(stderr, "[surface-lighting] Failed to locate active lava canyon wall site.\n");
        passed = false;
    }
}

} // namespace derivean::application::test
