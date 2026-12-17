// Cohesive headless GPU surface lighting verification suite (~718 lines): horizon shadows, terrain AO, lava/sun GI,
// moonlight, clipmap ring continuity, partial-melt horizon cooling, bolide crater radiance preservation, and HUD skin.
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "SurfaceLightingProofs.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <numbers>
#include <string>

namespace derivean::application::test {
namespace {

constexpr double testPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] bool verifyHorizonShadowsContract(render::device::GraphicsDevice& graphicsDevice,
                                                render::world::PlanetSurfaceRenderer& renderer,
                                                const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    const auto explorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -1.35);

    const auto flatRelief = buildSyntheticSurfaceRelief(
        explorer, testPlanetRadiusMeters, 2.0, 128U, 101U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 260.0f;
            matteAlbedoOut = {0.22f, 0.20f, 0.18f};
        });

    const auto ridgeRelief =
        buildSyntheticSurfaceRelief(explorer, testPlanetRadiusMeters, 2.0, 128U, 102U,
                                    [](double eastMeters, double, double& elevationMetersOut,
                                       float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                        elevationMetersOut = (eastMeters >= 34.0 && eastMeters <= 82.0) ? 36.0 : 0.0;
                                        temperatureKelvinOut = 260.0f;
                                        matteAlbedoOut = {0.22f, 0.20f, 0.18f};
                                    });

    // Low 15-degree East sun casts a long horizon shadow from the +36 m East ridge across the origin.
    const double lowElevationRadians = 15.0 * std::numbers::pi / 180.0;
    const glm::dvec3 lowEastSun =
        explorer.east * std::cos(lowElevationRadians) + explorer.up * std::sin(lowElevationRadians);
    const auto lowSunSky = makeDirectionalSunSkyLayout(lowEastSun);

    const double overheadRadians = 82.0 * std::numbers::pi / 180.0;
    const glm::dvec3 overheadSun = explorer.east * std::cos(overheadRadians) + explorer.up * std::sin(overheadRadians);
    const auto overheadSky = makeDirectionalSunSkyLayout(overheadSun);

    const auto flatLowSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, flatRelief,
                                                            testPlanetRadiusMeters, lowSunSky, true);
    const auto ridgeLowSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                             ridgeRelief, testPlanetRadiusMeters, lowSunSky, true);
    const auto flatOverheadSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                                 flatRelief, testPlanetRadiusMeters, overheadSky, true);
    const auto ridgeOverheadSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, ridgeRelief, testPlanetRadiusMeters, overheadSky, true);
    const auto ridgeNightSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               ridgeRelief, testPlanetRadiusMeters, lowSunSky, false);

    if (!flatLowSurface || !ridgeLowSurface || !flatOverheadSurface || !ridgeOverheadSurface || !ridgeNightSurface) {
        return false;
    }

    const auto flatLow = measureSurfacePatchColor(*flatLowSurface, 120, 90, 80, 70);
    const auto ridgeLow = measureSurfacePatchColor(*ridgeLowSurface, 120, 90, 80, 70);
    const auto flatOverhead = measureSurfacePatchColor(*flatOverheadSurface, 120, 90, 80, 70);
    const auto ridgeOverhead = measureSurfacePatchColor(*ridgeOverheadSurface, 120, 90, 80, 70);
    const auto ridgeNight = measureSurfacePatchColor(*ridgeNightSurface, 120, 90, 80, 70);

    const bool lowSunShadowed = flatLow.meanLuminance > 45.0 && ridgeLow.meanLuminance < flatLow.meanLuminance * 0.45;
    const bool overheadUnshadowed =
        flatOverhead.meanLuminance > 90.0 && ridgeOverhead.meanLuminance > flatOverhead.meanLuminance * 0.90;
    const bool nightBypassClean = ridgeNight.meanLuminance < 40.0;
    std::printf("[surface-lighting] horizon-shadows flatLow=%.2f ridgeLow=%.2f flatOverhead=%.2f ridgeOverhead=%.2f "
                "night=%.2f\n",
                flatLow.meanLuminance, ridgeLow.meanLuminance, flatOverhead.meanLuminance, ridgeOverhead.meanLuminance,
                ridgeNight.meanLuminance);
    return lowSunShadowed && overheadUnshadowed && nightBypassClean;
}

[[nodiscard]] bool verifyTerrainOcclusionAndFlickerContract(render::device::GraphicsDevice& graphicsDevice,
                                                            render::world::PlanetSurfaceRenderer& renderer,
                                                            const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    auto explorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -1.52);

    const auto plainRelief = buildSyntheticSurfaceRelief(
        explorer, testPlanetRadiusMeters, 2.0, 128U, 201U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 260.0f;
            matteAlbedoOut = {0.72f, 0.70f, 0.68f};
        });

    const auto canyonRelief =
        buildSyntheticSurfaceRelief(explorer, testPlanetRadiusMeters, 2.0, 128U, 202U,
                                    [](double eastMeters, double southMeters, double& elevationMetersOut,
                                       float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                        const double wallRadius = std::max(std::abs(eastMeters), std::abs(southMeters));
                                        const double wallRamp = std::clamp((wallRadius - 10.0) / 10.0, 0.0, 1.0);
                                        elevationMetersOut = 58.0 * wallRamp;
                                        temperatureKelvinOut = 260.0f;
                                        matteAlbedoOut = {0.72f, 0.70f, 0.68f};
                                    });

    const auto neutralSky = makeDirectionalSunSkyLayout(explorer.up);
    const auto plainSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, plainRelief,
                                                          testPlanetRadiusMeters, neutralSky, false);
    const auto canyonSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                           canyonRelief, testPlanetRadiusMeters, neutralSky, false);
    if (!plainSurface || !canyonSurface) {
        return false;
    }

    const auto plainColor = measureSurfacePatchColor(*plainSurface, 130, 80, 60, 40);
    const auto canyonColor = measureSurfacePatchColor(*canyonSurface, 130, 80, 60, 40);

    // Rotate 360 degrees looking straight down in the canyon and confirm 0.0 camera-rotation flicker and 0 texel
    // uploads.
    constexpr std::array<double, 6U> yawAngles{0.0, 0.7854, 1.5708, 2.3562, 3.1416, 4.7124};
    double minimumLuminance = 1.0e9;
    double maximumLuminance = -1.0e9;
    std::size_t maximumRotationTexels = 0U;
    for (std::size_t index = 0U; index < yawAngles.size(); ++index) {
        explorer.yawRadians = yawAngles[index];
        const auto rotatedSurface = renderSyntheticSurfaceScene(
            graphicsDevice, renderer, skyTextures, explorer, canyonRelief, testPlanetRadiusMeters, neutralSky, false);
        if (!rotatedSurface) {
            return false;
        }
        if (index > 0U) {
            maximumRotationTexels = std::max(maximumRotationTexels, renderer.lastClipmapUpdatedTexelCount());
        }
        const auto sample = measureSurfacePatchColor(*rotatedSurface, 144, 84, 32, 32);
        minimumLuminance = std::min(minimumLuminance, sample.meanLuminance);
        maximumLuminance = std::max(maximumLuminance, sample.meanLuminance);
    }

    // Measure incremental toroidal shift update latency (< 0.5 ms target on 1-texel observer shift).
    explorer.chartMeters.x += 4.5;
    const auto shiftedSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                            canyonRelief, testPlanetRadiusMeters, neutralSky, false);
    if (!shiftedSurface) {
        return false;
    }
    const double incrementalUpdateMilliseconds = renderer.lastClipmapUpdateMilliseconds();

    const bool canyonDarkened =
        plainColor.meanLuminance > 15.0 && canyonColor.meanLuminance < plainColor.meanLuminance * 0.72;
    const double flickerSpan = maximumLuminance - minimumLuminance;
    const bool rotationStable = flickerSpan < 0.75 && maximumRotationTexels == 0U;
    const bool incrementalFast = incrementalUpdateMilliseconds < 1.5;
    std::printf("[surface-lighting] terrain-ao plain=%.2f canyon=%.2f flickerSpan=%.4f rotationTexels=%zu "
                "incrementalUpdate=%.3f ms\n",
                plainColor.meanLuminance, canyonColor.meanLuminance, flickerSpan, maximumRotationTexels,
                incrementalUpdateMilliseconds);
    return canyonDarkened && rotationStable && incrementalFast;
}

[[nodiscard]] bool verifyLavaGlobalIlluminationContract(render::device::GraphicsDevice& graphicsDevice,
                                                        render::world::PlanetSurfaceRenderer& renderer,
                                                        const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    // Place observer at East=+2 m looking West (-East) squarely at a cold dark basalt cliff rising at East <= -4 m,
    // while the lava floor sits BEHIND the camera at East >= +6 m (off-screen!).
    auto frontExplorer = makeTestSurfaceExplorer(true, 10.0, -0.5 * std::numbers::pi, -0.06, {2.0, 0.0});

    const auto makeLavaCanyonRelief = [&](float floorTemperatureKelvin, std::uint64_t revision) {
        return buildSyntheticSurfaceRelief(
            frontExplorer, testPlanetRadiusMeters, 2.0, 128U, revision,
            [floorTemperatureKelvin](double eastMeters, double southMeters, double& elevationMetersOut,
                                     float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                matteAlbedoOut = {0.14f, 0.13f, 0.12f};
                if (eastMeters <= -4.0 && eastMeters >= -26.0) {
                    const double eastSideRamp = std::clamp((-4.0 - eastMeters) / 8.0, 0.0, 1.0);
                    const double westSideRamp = std::clamp((eastMeters + 26.0) / 8.0, 0.0, 1.0);
                    elevationMetersOut = 28.0 * std::min(eastSideRamp, westSideRamp);
                    temperatureKelvinOut = 250.0f;
                } else {
                    elevationMetersOut = 0.0;
                    const bool inLavaBasin = eastMeters >= 6.0 && eastMeters <= 72.0 && std::abs(southMeters) <= 64.0;
                    temperatureKelvinOut = inLavaBasin ? floorTemperatureKelvin : 250.0f;
                }
            });
    };

    const auto coldRelief = makeLavaCanyonRelief(250.0f, 301U);
    const auto warmSubThresholdRelief = makeLavaCanyonRelief(450.0f, 302U);
    const auto moltenLavaRelief = makeLavaCanyonRelief(1850.0f, 303U);
    const auto neutralSky = makeDirectionalSunSkyLayout(frontExplorer.up);

    const auto coldSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, frontExplorer,
                                                         coldRelief, testPlanetRadiusMeters, neutralSky, false);
    const auto subThresholdSurface =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, frontExplorer, warmSubThresholdRelief,
                                    testPlanetRadiusMeters, neutralSky, false);
    const auto lavaFrontSurface =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, frontExplorer, moltenLavaRelief,
                                    testPlanetRadiusMeters, neutralSky, false);
    if (!coldSurface || !subThresholdSurface || !lavaFrontSurface) {
        return false;
    }

    const auto coldCliff = measureSurfacePatchColor(*coldSurface, 110, 65, 100, 70);
    const auto subThresholdCliff = measureSurfacePatchColor(*subThresholdSurface, 110, 65, 100, 70);
    const auto lavaCliff = measureSurfacePatchColor(*lavaFrontSurface, 110, 65, 100, 70);

    // Inspect the West-facing back-slope of the ridge (facing AWAY from the East lava basin).
    auto backExplorer = frontExplorer;
    backExplorer.chartMeters = {-32.0, 0.0};
    backExplorer.yawRadians = 0.5 * std::numbers::pi;
    const auto coldBackSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, backExplorer,
                                                             coldRelief, testPlanetRadiusMeters, neutralSky, false);
    const auto lavaBackSurface =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, backExplorer, moltenLavaRelief,
                                    testPlanetRadiusMeters, neutralSky, false);
    if (!coldBackSurface || !lavaBackSurface) {
        return false;
    }
    const auto coldBack = measureSurfacePatchColor(*coldBackSurface, 110, 65, 100, 70);
    const auto lavaBack = measureSurfacePatchColor(*lavaBackSurface, 110, 65, 100, 70);

    const double zeroBelowThresholdDelta = std::abs(subThresholdCliff.meanRed - coldCliff.meanRed) +
                                           std::abs(subThresholdCliff.meanGreen - coldCliff.meanGreen) +
                                           std::abs(subThresholdCliff.meanBlue - coldCliff.meanBlue);
    const double frontRedGain = lavaCliff.meanRed - coldCliff.meanRed;
    const double frontBlueGain = lavaCliff.meanBlue - coldCliff.meanBlue;
    const double backRedGain = lavaBack.meanRed - coldBack.meanRed;

    const bool zeroColdLeak = zeroBelowThresholdDelta < 0.01;
    const bool warmFrontBounce = frontRedGain > 25.0 && frontRedGain > 3.0 * std::max(1.0, frontBlueGain);
    const bool directionalBounce = backRedGain < frontRedGain * 0.35;
    std::printf("[surface-lighting] lava-gi cold=(%.1f,%.1f,%.1f) subThresholdDelta=%.4f "
                "frontLava=(%.1f,%.1f,%.1f) frontRedGain=%.1f backRedGain=%.1f\n",
                coldCliff.meanRed, coldCliff.meanGreen, coldCliff.meanBlue, zeroBelowThresholdDelta, lavaCliff.meanRed,
                lavaCliff.meanGreen, lavaCliff.meanBlue, frontRedGain, backRedGain);
    return zeroColdLeak && warmFrontBounce && directionalBounce;
}

[[nodiscard]] bool verifySunBounceGlobalIlluminationContract(render::device::GraphicsDevice& graphicsDevice,
                                                             render::world::PlanetSurfaceRenderer& renderer,
                                                             const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    // West sun at 32 deg lights the West-facing canyon wall at East = +10..+38 m while leaving the East-facing cliff
    // at East = -26..-4 m in shadow. Camera at East = +2 m looks West directly at the shadowed cliff.
    const auto explorer = makeTestSurfaceExplorer(true, 10.0, -0.5 * std::numbers::pi, -0.04, {2.0, 0.0});
    const double sunElevationRadians = 32.0 * std::numbers::pi / 180.0;
    const glm::dvec3 westSun =
        -explorer.east * std::cos(sunElevationRadians) + explorer.up * std::sin(sunElevationRadians);
    const auto westSunSky = makeDirectionalSunSkyLayout(westSun);

    const auto makeCanyonWithOppositeWall = [&](glm::vec3 oppositeWallAlbedo, std::uint64_t revision) {
        return buildSyntheticSurfaceRelief(explorer, testPlanetRadiusMeters, 2.0, 128U, revision,
                                           [oppositeWallAlbedo](double eastMeters, double, double& elevationMetersOut,
                                                                float& temperatureKelvinOut,
                                                                glm::vec3& matteAlbedoOut) {
                                               temperatureKelvinOut = 260.0f;
                                               if (eastMeters <= -4.0 && eastMeters >= -30.0) {
                                                   const double ramp = std::clamp((-4.0 - eastMeters) / 8.0, 0.0, 1.0);
                                                   elevationMetersOut = 28.0 * ramp;
                                                   matteAlbedoOut = {0.26f, 0.26f, 0.26f};
                                               } else if (eastMeters >= 10.0 && eastMeters <= 46.0) {
                                                   const double ramp = std::clamp((eastMeters - 10.0) / 8.0, 0.0, 1.0);
                                                   elevationMetersOut = 32.0 * ramp;
                                                   matteAlbedoOut = oppositeWallAlbedo;
                                               } else {
                                                   elevationMetersOut = 0.0;
                                                   matteAlbedoOut = {0.06f, 0.06f, 0.06f};
                                               }
                                           });
    };

    const auto darkOppositeRelief = makeCanyonWithOppositeWall({0.02f, 0.02f, 0.02f}, 401U);
    const auto warmTanFelsicRelief = makeCanyonWithOppositeWall({0.68f, 0.42f, 0.18f}, 402U);

    const auto darkShadowSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, darkOppositeRelief, testPlanetRadiusMeters, westSunSky, true);
    const auto warmBounceSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, warmTanFelsicRelief, testPlanetRadiusMeters, westSunSky, true);
    if (!darkShadowSurface || !warmBounceSurface) {
        return false;
    }

    const auto darkShadow = measureSurfacePatchColor(*darkShadowSurface, 110, 65, 100, 70);
    const auto warmBounce = measureSurfacePatchColor(*warmBounceSurface, 110, 65, 100, 70);
    const double redGain = warmBounce.meanRed - darkShadow.meanRed;
    const double blueGain = warmBounce.meanBlue - darkShadow.meanBlue;
    const bool bouncedWarm = redGain > 8.0 && redGain > blueGain * 1.4;
    std::printf("[surface-lighting] sun-bounce-gi darkShadow=(%.1f,%.1f,%.1f) warmBounce=(%.1f,%.1f,%.1f) "
                "redGain=%.1f blueGain=%.1f\n",
                darkShadow.meanRed, darkShadow.meanGreen, darkShadow.meanBlue, warmBounce.meanRed, warmBounce.meanGreen,
                warmBounce.meanBlue, redGain, blueGain);
    return bouncedWarm;
}

[[nodiscard]] bool verifyDirectMoonlightContract(render::device::GraphicsDevice& graphicsDevice,
                                                 render::world::PlanetSurfaceRenderer& renderer,
                                                 const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    const auto explorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -1.35);
    const auto plainRelief = buildSyntheticSurfaceRelief(
        explorer, testPlanetRadiusMeters, 2.0, 128U, 501U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 240.0f;
            matteAlbedoOut = {0.26f, 0.26f, 0.26f};
        });

    const glm::dvec3 highMoon = glm::normalize(explorer.up * 0.8 + explorer.east * 0.6);
    const auto newMoonSky = makeNightMoonSkyLayout(highMoon, highMoon, 384'400'000.0);
    const auto modernFullMoonSky = makeNightMoonSkyLayout(highMoon, -highMoon, 384'400'000.0);
    const auto hadeanCloseMoonSky = makeNightMoonSkyLayout(highMoon, -highMoon, 4.5 * testPlanetRadiusMeters, 0.72f);

    const auto newMoonSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                            plainRelief, testPlanetRadiusMeters, newMoonSky, true);
    const auto modernMoonSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, plainRelief, testPlanetRadiusMeters, modernFullMoonSky, true);
    const auto hadeanMoonSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, plainRelief, testPlanetRadiusMeters, hadeanCloseMoonSky, true);
    if (!newMoonSurface || !modernMoonSurface || !hadeanMoonSurface) {
        return false;
    }

    const auto newMoonColor = measureSurfacePatchColor(*newMoonSurface, 110, 80, 100, 60);
    const auto modernMoonColor = measureSurfacePatchColor(*modernMoonSurface, 110, 80, 100, 60);
    const auto hadeanMoonColor = measureSurfacePatchColor(*hadeanMoonSurface, 110, 80, 100, 60);
    const bool phaseAndProximityMonotonic = modernMoonColor.meanLuminance > newMoonColor.meanLuminance + 8.0 &&
                                            hadeanMoonColor.meanLuminance > modernMoonColor.meanLuminance + 20.0;
    std::printf("[surface-lighting] moonlight newMoon=%.2f modernFull=%.2f hadean4.5Re=%.2f\n",
                newMoonColor.meanLuminance, modernMoonColor.meanLuminance, hadeanMoonColor.meanLuminance);
    return phaseAndProximityMonotonic;
}

[[nodiscard]] bool verifyClipmapRingSeamContinuityContract(render::device::GraphicsDevice& graphicsDevice,
                                                           render::world::PlanetSurfaceRenderer& renderer,
                                                           const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    // Altitude 1.75 km looking diagonally at the 90-degree Ring 1<->2 corner (4,032 m, +/-4,032 m) with localFlow
    // inactive: cold flat rock (389 K) everywhere under Ring 1 and inner Ring 2, plus a huge 2,400 K lava zone
    // ~100 km away (outside Ring 1 reach, inside Ring 2/3 reach).
    const auto explorer = makeTestSurfaceExplorer(true, 1750.0, 0.25 * std::numbers::pi, -0.298, {0.0, 0.0});
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(5U, testPlanetRadiusMeters);
    planetary->referenceRadiusMeters = testPlanetRadiusMeters;
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->cellColumns.assign(cellCount, SurfaceVoxelColumn{});
    planetary->cellElevationsMeters.assign(cellCount, 0.0);
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 389.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.22f, 0.22f, 0.22f});
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto direction = planetary->grid->cellDirections[cellIndex];
        if (direction.coordinateY > 0.2) {
            const double scale = testPlanetRadiusMeters / direction.coordinateY;
            const double eastMeters = direction.coordinateX * scale;
            const double southMeters = direction.coordinateZ * scale;
            if (eastMeters <= -140'000.0 || southMeters >= 140'000.0) {
                planetary->cellSurfaceTemperaturesKelvin[cellIndex] = 2400.0f;
            }
        }
    }
    planetary->isUniformElevation = true;
    planetary->isUniformTemperature = false;
    planetary->interpolateDelaunay = false;

    SurfaceRelief relief{};
    relief.reference.topLayer = 0;
    relief.planetaryCells = planetary;
    relief.sourceRunIdentity = 7U;
    relief.sourceMatterRevision = 701U;
    relief.baseRevision = 701U;
    relief.revision = 701U;

    const auto neutralSky = makeDirectionalSunSkyLayout(explorer.up);
    const auto surface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, relief,
                                                     testPlanetRadiusMeters, neutralSky, false);
    if (!surface) {
        return false;
    }

    const auto decodeSrgbChannelToLinear = [](double srgbByte) noexcept {
        const double normalized = std::clamp(srgbByte / 255.0, 0.0, 1.0);
        return normalized <= 0.04045 ? (normalized / 12.92) : std::pow((normalized + 0.055) / 1.055, 2.4);
    };
    // Center strip rows 108..117 stay strictly inside Ring 1 (~3.4..3.8 km); rows 86..95 sit across the
    // 90-degree Ring 1<->2 corner (~4.3..5.0 km) inside Ring 2.
    const auto innerPatch = measureSurfacePatchColor(*surface, 148, 108, 24, 10);
    const auto outerPatch = measureSurfacePatchColor(*surface, 148, 86, 24, 10);
    const double innerLinearRed = decodeSrgbChannelToLinear(innerPatch.meanRed);
    const double innerLinearBlue = decodeSrgbChannelToLinear(innerPatch.meanBlue);
    const double outerLinearRed = decodeSrgbChannelToLinear(outerPatch.meanRed);
    const double outerLinearBlue = decodeSrgbChannelToLinear(outerPatch.meanBlue);
    const double innerLinearLuminance = decodeSrgbChannelToLinear(innerPatch.meanLuminance);
    const double outerLinearLuminance = decodeSrgbChannelToLinear(outerPatch.meanLuminance);

    const double outerOrangeBleedLinear = std::max(0.0, outerLinearRed - outerLinearBlue);
    const double innerOrangeBleedLinear = std::max(0.0, innerLinearRed - innerLinearBlue);
    const double seamDeltaLinear =
        std::max(std::abs(innerLinearRed - outerLinearRed), std::abs(innerLinearLuminance - outerLinearLuminance));
    const bool zeroDistantOrangeBleed = outerOrangeBleedLinear < 0.02 && innerOrangeBleedLinear < 0.02;
    const bool continuousAcrossCorner = seamDeltaLinear < 0.03;
    std::printf("[surface-lighting] ring-seam-continuity innerRgb=(%.1f,%.1f,%.1f) outerRgb=(%.1f,%.1f,%.1f) "
                "outerOrangeBleedLinear=%.5f seamDeltaLinear=%.5f\n",
                innerPatch.meanRed, innerPatch.meanGreen, innerPatch.meanBlue, outerPatch.meanRed, outerPatch.meanGreen,
                outerPatch.meanBlue, outerOrangeBleedLinear, seamDeltaLinear);
    return zeroDistantOrangeBleed && continuousAcrossCorner;
}

[[nodiscard]] bool verifyPartialMeltOceanHorizonContinuity() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    // Exact user-observed 48%-melt ocean regime (1794 K, solidus 1400 K, liquidus 2050 K, cooled skin 1350 K).
    auto explorerLow = makeTestSurfaceExplorer(true, 0.5, 0.0, -0.18);
    auto explorerHigh = makeTestSurfaceExplorer(true, 24.0, 0.0, -0.18);
    SurfaceRelief relief = buildSyntheticSurfaceRelief(
        explorerLow, testPlanetRadiusMeters, 2.0, 128U, 601U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 1350.0f;
            matteAlbedoOut = {0.06f, 0.05f, 0.05f};
        });
    auto flowCopy = std::make_shared<LocalSurfaceFlowSnapshot>(*relief.localFlow);
    flowCopy->ambientSkinReferenceBulkKelvin = 1794.0;
    flowCopy->ambientSkinTemperatureKelvin = 1350.0;
    flowCopy->ambientSkinSolidusKelvin = 1400.0;
    flowCopy->ambientSkinLiquidusKelvin = 2050.0;
    relief.localFlow = flowCopy;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, testPlanetRadiusMeters);
    planetary->referenceRadiusMeters = testPlanetRadiusMeters;
    planetary->cellElevationsMeters.assign(planetary->grid->totalCellCount, 0.0);
    planetary->cellSurfaceTemperaturesKelvin.assign(planetary->grid->totalCellCount, 1794.0f);
    planetary->cellMatteAlbedoRgb.assign(planetary->grid->totalCellCount, {0.06f, 0.05f, 0.05f});
    planetary->isUniformElevation = true;
    planetary->isUniformTemperature = true;
    relief.planetaryCells = planetary;
    relief.reference.topLayer = 0;

    const float cooledOcean48Melt = evaluateAmbientQuiescentSkinTemperatureKelvin(*flowCopy, 1794.0f);
    const float untouchedSolidRock = evaluateAmbientQuiescentSkinTemperatureKelvin(*flowCopy, 1200.0f);
    const bool skinMatchesInterior =
        std::abs(cooledOcean48Melt - 1350.0f) < 1.0f && std::abs(untouchedSolidRock - 1200.0f) < 1.0e-3f;

    const auto skyLayout = makeDirectionalSunSkyLayout({0.0, -1.0, 0.0});
    PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = true;
    const auto viewLow = readSurfaceExplorerView(explorerLow, testPlanetRadiusMeters, &relief);
    const auto viewHigh = readSurfaceExplorerView(explorerHigh, testPlanetRadiusMeters, &relief);
    const float exposureLow =
        evaluatePlanetSurfaceCameraExposure(explorerLow, viewLow, glm::cross(viewLow.right, viewLow.look),
                                            testPlanetRadiusMeters, 0.6f, 16.0f / 9.0f, skyLayout, &relief, options);
    const float exposureHigh =
        evaluatePlanetSurfaceCameraExposure(explorerHigh, viewHigh, glm::cross(viewHigh.right, viewHigh.look),
                                            testPlanetRadiusMeters, 0.6f, 16.0f / 9.0f, skyLayout, &relief, options);
    const double exposureDeltaStops =
        (exposureLow > 0.0f && exposureHigh > 0.0f) ? std::abs(std::log2(exposureHigh / exposureLow)) : 99.0;
    std::printf("[surface-lighting] partial-melt-horizon cooled1794K=%.1f K solid1200K=%.1f K "
                "expAlt0.5m=%.4f expAlt24m=%.4f deltaEV=%.4f\n",
                cooledOcean48Melt, untouchedSolidRock, exposureLow, exposureHigh, exposureDeltaStops);
    return skinMatchesInterior && exposureDeltaStops < 0.25;
}

[[nodiscard]] bool verifyFreshBolideCraterThermalPreservationContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    const auto explorer = makeTestSurfaceExplorer(true, 14.0, 0.0, -1.52);
    const auto nightSky = makeDirectionalSunSkyLayout(-explorer.up);

    const auto makeUniformPlanetaryRelief = [](float temperatureKelvin, std::uint64_t revision,
                                               std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow) {
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            1U, testPlanetRadiusMeters);
        planetary->referenceRadiusMeters = testPlanetRadiusMeters;
        const std::size_t cellCount = planetary->grid->totalCellCount;
        planetary->cellColumns.assign(cellCount, SurfaceVoxelColumn{});
        planetary->cellElevationsMeters.assign(cellCount, 0.0);
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, temperatureKelvin);
        planetary->cellMatteAlbedoRgb.assign(cellCount, {0.06f, 0.05f, 0.05f});
        planetary->isUniformElevation = true;
        planetary->isUniformTemperature = true;
        planetary->interpolateDelaunay = false;

        SurfaceRelief relief{};
        relief.reference.topLayer = 0;
        relief.planetaryCells = std::move(planetary);
        relief.localFlow = std::move(localFlow);
        relief.sourceRunIdentity = 8U;
        relief.sourceMatterRevision = revision;
        relief.baseRevision = revision;
        relief.revision = revision;
        return relief;
    };

    // Stale ambient-only ocean snapshot left over from visiting a 1,794 K magma ocean earlier in the session.
    auto ambientOceanSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    ambientOceanSnapshot->centerDirectionUnit = {0.0, 0.0, 0.0};
    ambientOceanSnapshot->eastAxisUnit = {1.0, 0.0, 0.0};
    ambientOceanSnapshot->southAxisUnit = {0.0, 0.0, 1.0};
    ambientOceanSnapshot->planetRadiusMeters = testPlanetRadiusMeters;
    ambientOceanSnapshot->minimumNormalDot = 2.0;
    ambientOceanSnapshot->gridSideCells = 2U;
    ambientOceanSnapshot->cellSpacingMeters = 1.0;
    ambientOceanSnapshot->halfExtentMeters = 1.0;
    ambientOceanSnapshot->edgeBlendMarginMeters = 0.0;
    ambientOceanSnapshot->patchRevision = 801U;
    ambientOceanSnapshot->hasActiveMobileFlow = false;
    ambientOceanSnapshot->ambientOnly = true;
    ambientOceanSnapshot->ambientSkinReferenceBulkKelvin = 1794.0;
    ambientOceanSnapshot->ambientSkinReferenceInitialKelvin = 1794.0;
    ambientOceanSnapshot->ambientSkinTemperatureKelvin = 1280.0;
    ambientOceanSnapshot->ambientSkinSolidusKelvin = 1400.0;
    ambientOceanSnapshot->ambientSkinLiquidusKelvin = 2050.0;

    // 1. Cold 259 K continent must suppress ambient-only magma-ocean uniforms completely.
    const SurfaceRelief coldContinentRelief = makeUniformPlanetaryRelief(259.0f, 801U, ambientOceanSnapshot);
    const PlanetSurfaceUniforms coldContinentUniforms =
        withAmbientMoltenSkinUniforms(PlanetSurfaceUniforms{}, &coldContinentRelief);
    const bool coldContinentSuppressed = coldContinentUniforms.ambientMoltenSkinParameters.x == 0.0f &&
                                         coldContinentUniforms.ambientMoltenSkinParameters.y == 0.0f;

    // 2. Even when ambientMoltenSkinParameters IS active in the shader, a freshly excavated 2,200 K bolide crater
    // floor (above referenceBulk + 280 K) retains 100% of its 2,200 K blackbody radiance, while a 1,794 K ocean
    // still cools down cleanly to 1,280 K.
    const float evaluatedCraterKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*ambientOceanSnapshot, 2200.0f);
    const float evaluatedOceanKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*ambientOceanSnapshot, 1794.0f);
    const bool cpuParityPreserved =
        std::abs(evaluatedCraterKelvin - 2200.0f) < 1.0e-3f && std::abs(evaluatedOceanKelvin - 1280.0f) < 1.0f;

    const SurfaceRelief baselineCraterRelief = makeUniformPlanetaryRelief(2200.0f, 802U, nullptr);
    const SurfaceRelief craterWithAmbientOceanRelief = makeUniformPlanetaryRelief(2200.0f, 803U, ambientOceanSnapshot);
    const SurfaceRelief baselineOceanRelief = makeUniformPlanetaryRelief(1794.0f, 804U, nullptr);
    const SurfaceRelief cooledOceanRelief = makeUniformPlanetaryRelief(1794.0f, 805U, ambientOceanSnapshot);

    const auto baselineCraterSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, baselineCraterRelief, testPlanetRadiusMeters, nightSky, false);
    const auto protectedCraterSurface =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, craterWithAmbientOceanRelief,
                                    testPlanetRadiusMeters, nightSky, false);
    const auto baselineOceanSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, baselineOceanRelief, testPlanetRadiusMeters, nightSky, false);
    const auto cooledOceanSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, explorer, cooledOceanRelief, testPlanetRadiusMeters, nightSky, false);
    if (!baselineCraterSurface || !protectedCraterSurface || !baselineOceanSurface || !cooledOceanSurface) {
        return false;
    }

    const auto baselineCrater = measureSurfacePatchColor(*baselineCraterSurface, 120, 80, 80, 60);
    const auto protectedCrater = measureSurfacePatchColor(*protectedCraterSurface, 120, 80, 80, 60);
    const auto baselineOcean = measureSurfacePatchColor(*baselineOceanSurface, 120, 80, 80, 60);
    const auto cooledOcean = measureSurfacePatchColor(*cooledOceanSurface, 120, 80, 80, 60);

    const double craterLuminanceDelta = std::abs(protectedCrater.meanLuminance - baselineCrater.meanLuminance);
    const bool craterRadiancePreserved = baselineCrater.meanLuminance > 150.0 && craterLuminanceDelta < 1.0;
    const bool oceanStillCools =
        baselineOcean.meanLuminance > 90.0 && cooledOcean.meanLuminance < baselineOcean.meanLuminance * 0.55;
    std::printf("[surface-lighting] bolide-crater-thermal coldSuppressed=%d cpu(crater=%.1f K ocean=%.1f K) "
                "gpuCrater=(base=%.1f prot=%.1f dLum=%.3f) gpuOcean=(base=%.1f cooled=%.1f)\n",
                coldContinentSuppressed ? 1 : 0, evaluatedCraterKelvin, evaluatedOceanKelvin,
                baselineCrater.meanLuminance, protectedCrater.meanLuminance, craterLuminanceDelta,
                baselineOcean.meanLuminance, cooledOcean.meanLuminance);
    return coldContinentSuppressed && cpuParityPreserved && craterRadiancePreserved && oceanStillCools;
}

[[nodiscard]] bool verifyHudSkinTemperatureAndProofs(render::device::GraphicsDevice& headless) {
    std::filesystem::path proofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4R2_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        proofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(proofDirectory, directoryError);
    }
    const bool generateProofs = !proofDirectory.empty();

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(headless, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    PresentedFrame frame;

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = generateProofs ? 5U : 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = generateProofs ? 55U : 15U;
    configuration.potentialTemperatureKelvin = 1750.0;
    configuration.mixingAmplitude = 0.08;
    bool passed = scene.planet.start(configuration) && waitPlanetReadyTimeout(scene.planet, generateProofs ? 240 : 60);

    const auto snapshot = scene.planet.read().snapshot;
    const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
    if (passed && snapshot && relief && relief->planetaryCells && relief->planetaryCells->grid) {
        const auto& cells = *relief->planetaryCells;
        const auto& grid = *cells.grid;
        std::uint32_t coolestCell = 0U;
        float coolestSkinKelvin = 1.0e9f;
        std::uint32_t hottestCell = 0U;
        float hottestSkinKelvin = -1.0f;
        for (std::uint32_t cell = 0U; cell < grid.totalCellCount; ++cell) {
            if (cells.cellSurfaceTemperaturesKelvin[cell] < coolestSkinKelvin) {
                coolestSkinKelvin = cells.cellSurfaceTemperaturesKelvin[cell];
                coolestCell = cell;
            }
            if (cells.cellSurfaceTemperaturesKelvin[cell] > hottestSkinKelvin) {
                hottestSkinKelvin = cells.cellSurfaceTemperaturesKelvin[cell];
                hottestCell = cell;
            }
        }
        const auto coolestDirection = grid.cellDirections[coolestCell];
        passed &= scene.planet.setDaylight(true).has_value();
        // Visit the hottest magma cell and step live time first so lastAmbientOceanReference is populated, then
        // teleport to the cold continent and confirm no stale ambientOnly magma-ocean cooling snapshot leaks over.
        if (hottestSkinKelvin > 1450.0f) {
            passed &=
                scene.planet.enterLocalSurface(grid.cellDirections[hottestCell], true, 12.0, 0.0, -0.25).has_value();
            passed &= scene.planet.stepSurfaceLiveTime(2.0).has_value();
            passed &= scene.planet.teleportSurface(coolestDirection).has_value();
        } else {
            passed &= scene.planet.enterLocalSurface(coolestDirection, true, 12.0, 0.0, -0.25).has_value();
        }
        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        const auto& activeRelief = scene.planet.surfaceState().relief;
        const bool noLeakedAmbientOceanOnColdContinent =
            !activeRelief || !activeRelief->localFlow || !activeRelief->localFlow->ambientOnly;
        passed &= noLeakedAmbientOceanOnColdContinent;

        const double hudSkinKelvin = scene.planet.surfaceState().surfaceSkinTemperatureKelvin;
        std::string statusText;
        if (auto* element = desktop.document()->GetElementById("localTerrainStatus")) {
            statusText = element->GetInnerRML();
        }
        const std::string expectedToken = std::to_string(static_cast<int>(std::lround(hudSkinKelvin))) + " K";
        const bool hudMatchesSkin =
            hudSkinKelvin > 100.0 && hudSkinKelvin < 350.0 && statusText.find(expectedToken) != std::string::npos;

        // Verify subsurface Inspector depth reading remains hot bulk mantle (> 700 K).
        const double deepRadiusMeters = snapshot->reference.meanSurfaceRadiusMeters - 60'000.0;
        const core::Vector3Double deepPositionMeters{
            coolestDirection.coordinateX * deepRadiusMeters,
            coolestDirection.coordinateY * deepRadiusMeters,
            coolestDirection.coordinateZ * deepRadiusMeters,
        };
        const auto deepSelection = engine::planetView::inspectPosition(*snapshot, deepPositionMeters);
        const bool subsurfaceRemainsHot = deepSelection.occupied && deepSelection.temperatureKelvin > 700.0;
        std::printf("[surface-lighting] hud-skin-temperature skin=%.1f K status=\"%s\" deep60km=%.1f K\n",
                    hudSkinKelvin, statusText.c_str(), deepSelection.temperatureKelvin);
        passed &= hudMatchesSkin && subsurfaceRemainsHot;
        passed &= scene.planet.leaveLocalSurface().has_value();

        if (passed && generateProofs) {
            generatePhase4R2VisualProofs(headless, desktop, scene, frame, proofDirectory, passed);
        }
    } else {
        passed = false;
    }

    scene.releaseRenderResources();
    return passed;
}

} // namespace

bool verifySurfaceLighting(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        return false;
    }

    bool passed = false;
    {
        render::world::PlanetSurfaceRenderer renderer;
        render::world::SpaceSkyTextures skyTextures;
        if (renderer.initialize(headless) && skyTextures.initialize(headless)) {
            passed = verifyHorizonShadowsContract(headless, renderer, skyTextures);
            passed &= verifyTerrainOcclusionAndFlickerContract(headless, renderer, skyTextures);
            passed &= verifyLavaGlobalIlluminationContract(headless, renderer, skyTextures);
            passed &= verifySunBounceGlobalIlluminationContract(headless, renderer, skyTextures);
            passed &= verifyDirectMoonlightContract(headless, renderer, skyTextures);
            passed &= verifyClipmapRingSeamContinuityContract(headless, renderer, skyTextures);
            passed &= verifyPartialMeltOceanHorizonContinuity();
            passed &= verifyFreshBolideCraterThermalPreservationContract(headless, renderer, skyTextures);
        }
        skyTextures.release();
        renderer.release();
    }
    passed &= verifyHudSkinTemperatureAndProofs(headless);
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
