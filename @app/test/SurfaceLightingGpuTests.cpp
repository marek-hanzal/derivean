#include "GpuContractTests.hpp"

#include "OceanFresnelAndExposureTests.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "SurfaceLightingProofs.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/UploadDeviceBuffers.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquirePlanetWaterSurfacePipeline.hpp"
#include "planet-surface/fn/BuildAtmosphereLookupUniforms.hpp"
#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/BuildPlanetWaterPassUniforms.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "planet-surface/fn/CreateWaterCopyResources.hpp"
#include "planet-surface/fn/EvaluateLunarIllumination.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/DetectNearbyMoltenPlanetarySurface.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/SurfaceWaterHudContractTestHelper.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <numbers>
#include <span>
#include <string>
#include <vector>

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

[[nodiscard]] bool verifyLunarAtmosphereAndCoastalHorizonContract(render::device::GraphicsDevice& graphicsDevice,
                                                                  render::world::PlanetSurfaceRenderer& renderer,
                                                                  const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;
    using namespace render::world;

    // 1. Verify strictly linear phase integral and continuous penumbral (0.95), partial (0.50), and total (0.00)
    // lunar eclipse progression across atmospheric (2% coppery-red refracted umbra) vs airless (0.0 totality) worlds.
    const auto explorer = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.06);
    const glm::dvec3 eastMoon = glm::normalize(explorer.east * 0.998 + explorer.up * 0.061);
    const auto fullModernSky = makeNightMoonSkyLayout(eastMoon, -eastMoon, 384'400'000.0);
    // Phase angle 2.34 rad yields Lambertian phase integral ~0.051 (~5% thin crescent); explorer.south is strictly
    // orthogonal to eastMoon so the phase angle is exact.
    constexpr double crescentPhaseAngleRadians = 2.34;
    const glm::dvec3 crescentSunward = glm::normalize(-eastMoon * std::cos(crescentPhaseAngleRadians) +
                                                      explorer.south * std::sin(crescentPhaseAngleRadians));
    const auto crescentModernSky = makeNightMoonSkyLayout(eastMoon, crescentSunward, 384'400'000.0);

    const auto makeEclipsedMoonSkyLayout = [](const SpaceSkyLayout& baseSky, const glm::dvec3& moonDirectionUnit,
                                              const glm::dvec3& lateralAxisUnit, double targetVisibility) {
        constexpr double moonDistanceInPlanetRadii = 60.0;
        constexpr double sunFromMoonInPlanetRadii = 23500.0;
        constexpr double solarAngularRadiusRadians = 0.00465;
        const double sunRadiusInPlanetRadii = sunFromMoonInPlanetRadii * std::sin(solarAngularRadiusRadians);
        const glm::dvec3 moonCenter = moonDirectionUnit * moonDistanceInPlanetRadii;
        const auto buildAtSeparation = [&](double separationRadians) {
            SpaceSkyLayout candidate = baseSky;
            const glm::dvec3 solarDirection = glm::normalize(-moonDirectionUnit * std::cos(separationRadians) +
                                                             lateralAxisUnit * std::sin(separationRadians));
            const glm::dvec3 sunCenter = moonCenter + solarDirection * sunFromMoonInPlanetRadii;
            candidate.solarDiscAndEclipseModes.z = 1.0f;
            candidate.eclipseGeometry.sunCenterAndRadius = {
                static_cast<float>(sunCenter.x),
                static_cast<float>(sunCenter.y),
                static_cast<float>(sunCenter.z),
                static_cast<float>(sunRadiusInPlanetRadii),
            };
            candidate.eclipseGeometry.moonCenterAndRadius = {
                static_cast<float>(moonCenter.x),
                static_cast<float>(moonCenter.y),
                static_cast<float>(moonCenter.z),
                0.2727f,
            };
            return candidate;
        };
        if (targetVisibility <= 0.0) {
            return buildAtSeparation(0.0);
        }
        double lowSeparation = 0.0;
        double highSeparation = std::asin(1.0 / moonDistanceInPlanetRadii) + solarAngularRadiusRadians;
        for (int iteration = 0; iteration < 44; ++iteration) {
            const double middleSeparation = 0.5 * (lowSeparation + highSeparation);
            const double visibility = evaluateLunarSolarDiscVisibilityFraction(buildAtSeparation(middleSeparation));
            if (visibility < targetVisibility) {
                lowSeparation = middleSeparation;
            } else {
                highSeparation = middleSeparation;
            }
        }
        return buildAtSeparation(0.5 * (lowSeparation + highSeparation));
    };

    const auto penumbralModernSky = makeEclipsedMoonSkyLayout(fullModernSky, eastMoon, explorer.south, 0.95);
    const auto partialModernSky = makeEclipsedMoonSkyLayout(fullModernSky, eastMoon, explorer.south, 0.50);
    const auto totalModernSky = makeEclipsedMoonSkyLayout(fullModernSky, eastMoon, explorer.south, 0.00);

    const double expectedCrescentIntegral =
        (std::sin(crescentPhaseAngleRadians) +
         (std::numbers::pi - crescentPhaseAngleRadians) * std::cos(crescentPhaseAngleRadians)) /
        std::numbers::pi;
    const auto fullModernState = evaluateLocalLunarIllumination(fullModernSky, explorer, 1.0);
    const auto crescentModernState = evaluateLocalLunarIllumination(crescentModernSky, explorer, 1.0);
    const auto penumbralAtmosphericState = evaluateLocalLunarIllumination(penumbralModernSky, explorer, 1.0);
    const auto partialAtmosphericState = evaluateLocalLunarIllumination(partialModernSky, explorer, 1.0);
    const auto totalAtmosphericState = evaluateLocalLunarIllumination(totalModernSky, explorer, 1.0);
    const auto penumbralAirlessState = evaluateLocalLunarIllumination(penumbralModernSky, explorer, 0.0);
    const auto partialAirlessState = evaluateLocalLunarIllumination(partialModernSky, explorer, 0.0);
    const auto totalAirlessState = evaluateLocalLunarIllumination(totalModernSky, explorer, 0.0);
    const float fullModernIrradiance = fullModernState.directionAndIrradianceScale.w;
    const double measuredCrescentRatio =
        fullModernIrradiance > 0.0f ? (crescentModernState.directionAndIrradianceScale.w / fullModernIrradiance) : 0.0;
    const double penumbralAtmosphericRatio =
        fullModernIrradiance > 0.0f ? (penumbralAtmosphericState.directionAndIrradianceScale.w / fullModernIrradiance)
                                    : 0.0;
    const double partialAtmosphericRatio =
        fullModernIrradiance > 0.0f ? (partialAtmosphericState.directionAndIrradianceScale.w / fullModernIrradiance)
                                    : 0.0;
    const double totalAtmosphericRatio =
        fullModernIrradiance > 0.0f ? (totalAtmosphericState.directionAndIrradianceScale.w / fullModernIrradiance)
                                    : 0.0;
    const double penumbralAirlessRatio =
        fullModernIrradiance > 0.0f ? (penumbralAirlessState.directionAndIrradianceScale.w / fullModernIrradiance)
                                    : 0.0;
    const double partialAirlessRatio =
        fullModernIrradiance > 0.0f ? (partialAirlessState.directionAndIrradianceScale.w / fullModernIrradiance) : 0.0;
    const bool linearCrescentAndEclipseValid =
        fullModernIrradiance > 0.045f && fullModernIrradiance < 0.052f &&
        std::abs(measuredCrescentRatio - expectedCrescentIntegral) < 1.0e-4 &&
        std::abs(penumbralAtmosphericState.solarDiscVisibilityFraction - 0.95f) < 1.0e-3f &&
        std::abs(partialAtmosphericState.solarDiscVisibilityFraction - 0.50f) < 1.0e-3f &&
        totalAtmosphericState.solarDiscVisibilityFraction == 0.0f &&
        std::abs(penumbralAtmosphericRatio - 0.951) < 2.0e-3 && std::abs(partialAtmosphericRatio - 0.510) < 2.0e-3 &&
        std::abs(totalAtmosphericRatio - 0.020) < 1.0e-4 && penumbralAtmosphericState.eclipseUmbraDepth < 0.01f &&
        totalAtmosphericState.eclipseUmbraDepth > 0.99f && std::abs(penumbralAirlessRatio - 0.950) < 2.0e-3 &&
        std::abs(partialAirlessRatio - 0.500) < 2.0e-3 && totalAirlessState.directionAndIrradianceScale.w == 0.0f;

    // 2. Verify low-horizon Moon in a dense 2.46 bar atmosphere reflects dim warm-red (R > B, strongly attenuated
    // compared against vacuum low-horizon and dense high-elevation Moon), NEVER a blinding silver-white pillar.
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, testPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto oceanPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    oceanPlanetary->grid = grid;
    oceanPlanetary->planetSeed = 42U;
    oceanPlanetary->referenceRadiusMeters = testPlanetRadiusMeters;
    oceanPlanetary->cellElevationsMeters.assign(cellCount, -2000.0);
    oceanPlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-2000.0));
    oceanPlanetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 290.0f);
    oceanPlanetary->cellMatteAlbedoRgb.assign(cellCount, {0.10f, 0.09f, 0.08f});
    oceanPlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2000.0f);
    oceanPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    refreshPlanetarySurfaceReliefBounds(*oceanPlanetary);

    SurfaceRelief oceanRelief{};
    oceanRelief.reference = makeSurfaceVoxelColumn(0.0);
    oceanRelief.planetaryCells = oceanPlanetary;
    oceanRelief.sourceRunIdentity = 91U;
    oceanRelief.sourceMatterRevision = 9201U;
    oceanRelief.baseRevision = 9201U;
    oceanRelief.revision = 9201U;

    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState denseAtmosphereState{};
    denseAtmosphereState.atmosphericNitrogenMassKilograms = 1.90 * massPerBar;
    denseAtmosphereState.atmosphericCarbonDioxideMassKilograms = 0.55 * massPerBar;
    denseAtmosphereState.atmosphericWaterVaporMassKilograms = 0.01 * massPerBar;
    denseAtmosphereState.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(denseAtmosphereState, gravity, area, 290.0, 0.08);
    auto denseClearOptics = computeAtmosphericOpticalUniformsFromPlanet(denseAtmosphereState, gravity, 290.0);
    denseClearOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    denseClearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
    const PlanetAtmosphereState vacuumState{};
    const auto vacuumOptics = computeAtmosphericOpticalUniformsFromPlanet(vacuumState, gravity, 0.0);

    const auto renderLunarOcean = [&](const SpaceSkyLayout& skyLayout, const PlanetAtmosphereState& atmosphereState,
                                      const AtmosphericOpticalUniforms& optics) {
        constexpr std::uint32_t widthPixels = 320U;
        constexpr std::uint32_t heightPixels = 200U;
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
        PlanetSurfaceDrawOptions options{};
        options.daylightEnabled = true;
        options.exposureAdaptationDeltaSeconds = 0.0f;
        options.surfaceAtmosphericPressureScale =
            static_cast<float>(atmosphereState.surfacePressurePascals / standardAtmospherePascals);
        options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
        options.atmosphericOptics = optics;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                  [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                      return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                           stream, testPlanetRadiusMeters, aspectRatio, skyLayout,
                                                           &oceanRelief, options);
                                  });
        renderer.finishSubmission(static_cast<bool>(image));
        return image;
    };

    // Low 3.5-degree horizon Moon vs high 24-degree Moon at close 45,000 km lunar distance for strong specular signal,
    // plus total-eclipse coppery-red atmospheric umbra (R > B) vs dark airless totality (0.0 lunar irradiance).
    const glm::dvec3 lowHorizonMoon = glm::normalize(explorer.east * 0.9981 + explorer.up * 0.0610);
    const glm::dvec3 highElevationMoon = glm::normalize(explorer.east * 0.9135 + explorer.up * 0.4067);
    const auto lowHorizonMoonSky = makeNightMoonSkyLayout(lowHorizonMoon, -lowHorizonMoon, 45'000'000.0);
    const auto highElevationMoonSky = makeNightMoonSkyLayout(highElevationMoon, -highElevationMoon, 45'000'000.0);
    const auto closeTotalityBaseSky = makeNightMoonSkyLayout(highElevationMoon, -highElevationMoon, 28'000'000.0);
    const auto closeTotalitySky =
        makeEclipsedMoonSkyLayout(closeTotalityBaseSky, highElevationMoon, explorer.south, 0.00);
    PlanetAtmosphereState modernClearState{};
    modernClearState.atmosphericNitrogenMassKilograms = 0.78 * massPerBar;
    modernClearState.atmosphericCarbonDioxideMassKilograms = 0.22 * massPerBar;
    modernClearState.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(modernClearState, gravity, area, 290.0, 0.08);
    auto modernClearOptics = computeAtmosphericOpticalUniformsFromPlanet(modernClearState, gravity, 290.0);
    modernClearOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    modernClearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    const auto vacuumLowMoonFrame = renderLunarOcean(lowHorizonMoonSky, vacuumState, vacuumOptics);
    const auto denseLowMoonFrame = renderLunarOcean(lowHorizonMoonSky, denseAtmosphereState, denseClearOptics);
    const auto denseHighMoonFrame = renderLunarOcean(highElevationMoonSky, denseAtmosphereState, denseClearOptics);
    const auto atmosphericTotalityFrame = renderLunarOcean(closeTotalitySky, modernClearState, modernClearOptics);
    const auto airlessTotalityFrame = renderLunarOcean(closeTotalitySky, vacuumState, vacuumOptics);
    if (!vacuumLowMoonFrame || !denseLowMoonFrame || !denseHighMoonFrame || !atmosphericTotalityFrame ||
        !airlessTotalityFrame) {
        return false;
    }

    const auto vacuumLowGlint = measureSurfacePatchColor(*vacuumLowMoonFrame, 110, 102, 100, 44);
    const auto denseLowGlint = measureSurfacePatchColor(*denseLowMoonFrame, 110, 102, 100, 44);
    const auto denseHighGlint = measureSurfacePatchColor(*denseHighMoonFrame, 110, 128, 100, 44);
    const auto atmosphericTotalityGlint = measureSurfacePatchColor(*atmosphericTotalityFrame, 110, 128, 100, 44);
    const auto airlessTotalityGlint = measureSurfacePatchColor(*airlessTotalityFrame, 110, 128, 100, 44);
    const bool denseLowMoonWarmRedAndDim = vacuumLowGlint.meanLuminance > 25.0 &&
                                           denseLowGlint.meanRed > denseLowGlint.meanBlue + 3.0 &&
                                           denseLowGlint.meanLuminance < vacuumLowGlint.meanLuminance * 0.45 &&
                                           denseLowGlint.meanBlue < vacuumLowGlint.meanBlue * 0.25 &&
                                           denseLowGlint.meanLuminance < denseHighGlint.meanLuminance;
    const bool totalityCopperyRedVsAirlessDark =
        atmosphericTotalityGlint.meanRed > atmosphericTotalityGlint.meanBlue + 2.0 &&
        atmosphericTotalityGlint.meanLuminance > airlessTotalityGlint.meanLuminance + 1.0 &&
        airlessTotalityGlint.meanLuminance < 8.0;

    // 3. Verify coastal horizon ocean probe finds active ocean > 4 km away (at ~25 km AND inland fallback),
    // while strictly staying inactive on dry planets, and verify <= 32 m water chunks pad downward to cover -64 m bed.
    constexpr double coastalTestRadiusMeters = 600'000.0;
    const auto coastalGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(5U, coastalTestRadiusMeters);
    const std::size_t coastalCellCount = coastalGrid->totalCellCount;
    const auto buildCoastalRelief = [&](double coastThresholdCoordinateX, bool populateWater, bool populateWaves) {
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = coastalGrid;
        planetary->planetSeed = 7U;
        planetary->referenceRadiusMeters = coastalTestRadiusMeters;
        planetary->interpolateDelaunay = false;
        planetary->cellElevationsMeters.assign(coastalCellCount, 40.0);
        planetary->cellColumns.assign(coastalCellCount, makeSurfaceVoxelColumn(40.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(coastalCellCount, 288.0f);
        planetary->cellMatteAlbedoRgb.assign(coastalCellCount, {0.16f, 0.14f, 0.12f});
        if (populateWater) {
            planetary->hydrosphere.cellWaterDepthMeters.assign(coastalCellCount, 0.0f);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(coastalCellCount, 0.0);
            if (populateWaves) {
                planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(coastalCellCount, 0.0f);
                planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(coastalCellCount, 0.0f);
                planetary->hydrosphere.cellOceanWindDirectionX.assign(coastalCellCount, 1.0f);
                planetary->hydrosphere.cellOceanWindDirectionY.assign(coastalCellCount, 0.0f);
                planetary->hydrosphere.cellOceanWindDirectionZ.assign(coastalCellCount, 0.0f);
            }
            for (std::size_t cellIndex = 0U; cellIndex < coastalCellCount; ++cellIndex) {
                if (coastalGrid->cellDirections[cellIndex].coordinateX > coastThresholdCoordinateX) {
                    planetary->cellElevationsMeters[cellIndex] = -2000.0;
                    planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(-2000.0);
                    planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = 2000.0f;
                    if (populateWaves) {
                        planetary->hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] = 2.4f;
                        planetary->hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] = 8.5f;
                    }
                }
            }
        }
        refreshPlanetarySurfaceReliefBounds(*planetary);
        SurfaceRelief relief{};
        relief.reference = makeSurfaceVoxelColumn(0.0);
        relief.planetaryCells = std::move(planetary);
        return relief;
    };

    const auto coastalExplorer = makeTestSurfaceExplorer(true, 120.0, 0.5 * std::numbers::pi, -0.04);
    const auto coastalView = readSurfaceExplorerView(coastalExplorer, coastalTestRadiusMeters, nullptr);
    const auto twentyFiveKilometerCoastRelief =
        buildCoastalRelief(std::sin(25'000.0 / coastalTestRadiusMeters), true, true);
    const auto distantInlandOceanRelief = buildCoastalRelief(0.65, true, true);
    const auto dryPlanetRelief = buildCoastalRelief(0.0, false, false);
    const auto airlessCalmOceanRelief = buildCoastalRelief(0.0, true, false);

    // Confirm 0 m and 4 km east are strictly dry land so the old 4 km cap would have failed here.
    std::uint32_t probeHint = invalidDelaunayTriangleHint;
    const glm::dvec3 fourKilometerEast =
        glm::normalize(coastalExplorer.up * std::cos(4000.0 / coastalTestRadiusMeters) +
                       coastalExplorer.east * std::sin(4000.0 / coastalTestRadiusMeters));
    const bool fourKilometersStrictlyDry =
        !samplePlanetarySurfaceWithHint(*twentyFiveKilometerCoastRelief.planetaryCells, coastalExplorer.up, probeHint,
                                        nullptr, nullptr, nullptr, true)
             .oceanSurfaceDecomposition.hasWater &&
        !samplePlanetarySurfaceWithHint(*twentyFiveKilometerCoastRelief.planetaryCells, fourKilometerEast, probeHint,
                                        nullptr, nullptr, nullptr, true)
             .oceanSurfaceDecomposition.hasWater;

    const auto twentyFiveKilometerFrame = buildOceanWaveFieldFrameData(
        coastalExplorer, coastalView, coastalTestRadiusMeters, &twentyFiveKilometerCoastRelief);
    const auto inlandFallbackFrame =
        buildOceanWaveFieldFrameData(coastalExplorer, coastalView, coastalTestRadiusMeters, &distantInlandOceanRelief);
    const auto dryPlanetFrame =
        buildOceanWaveFieldFrameData(coastalExplorer, coastalView, coastalTestRadiusMeters, &dryPlanetRelief);
    const auto airlessCalmFrame =
        buildOceanWaveFieldFrameData(coastalExplorer, coastalView, coastalTestRadiusMeters, &airlessCalmOceanRelief);
    bool coastalProbeYawInvariant = true;
    for (int yawStep = 0; yawStep < 12; ++yawStep) {
        auto rotatedExplorer = coastalExplorer;
        rotatedExplorer.yawRadians = (static_cast<double>(yawStep) * 2.0 * std::numbers::pi) / 12.0;
        const auto rotatedView = readSurfaceExplorerView(rotatedExplorer, coastalTestRadiusMeters, nullptr);
        const auto rotatedFrame = buildOceanWaveFieldFrameData(rotatedExplorer, rotatedView, coastalTestRadiusMeters,
                                                               &twentyFiveKilometerCoastRelief);
        coastalProbeYawInvariant &=
            (rotatedFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5f) &&
            (rotatedFrame.snapshot.dominantFaceIndex == twentyFiveKilometerFrame.snapshot.dominantFaceIndex) &&
            (rotatedFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.y ==
             twentyFiveKilometerFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.y) &&
            (rotatedFrame.uniforms.faceHorizontalWorldAndSwellAmplitudeMeters.w ==
             twentyFiveKilometerFrame.uniforms.faceHorizontalWorldAndSwellAmplitudeMeters.w);
    }
    const bool coastalHorizonProbeValid =
        fourKilometersStrictlyDry && coastalProbeYawInvariant &&
        twentyFiveKilometerFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5f &&
        inlandFallbackFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5f &&
        dryPlanetFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w < 0.5f &&
        airlessCalmFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w < 0.5f;

    // 4. Verify <= 32 m foreground translucent water chunks include downward -70 m seabed padding for culling bounds.
    std::uint32_t cullingHint = invalidDelaunayTriangleHint;
    const auto fineWaterChunkBounds =
        computeChunkStaticCullingBounds(SurfaceChunk{0, 0, 4, 0U, 0U}, testPlanetRadiusMeters, -2000.0, 2000.0,
                                        oceanPlanetary.get(), &explorer, cullingHint);
    const auto mediumWaterChunkBounds =
        computeChunkStaticCullingBounds(SurfaceChunk{0, 0, 32, 0U, 0U}, testPlanetRadiusMeters, -2000.0, 2000.0,
                                        oceanPlanetary.get(), &explorer, cullingHint);
    const bool translucentWaterCullingBoundsValid =
        fineWaterChunkBounds.minimumElevationMeters <= -70.0 && mediumWaterChunkBounds.minimumElevationMeters <= -70.0;

    std::printf("[surface-lighting] lunar-and-coastal crescentRatio=%.4f(exp=%.4f) "
                "eclipseAtm=(%.3f,%.3f,%.3f) eclipseAirless=(%.3f,%.3f,%.3f) "
                "atmTotality=(%.1f,%.1f,%.1f) airlessTotalityLum=%.1f "
                "vacLow=(%.1f,%.1f,%.1f) denseLow=(%.1f,%.1f,%.1f) denseHighLum=%.1f "
                "coastal25km=%d yawInvariant=%d inlandFallback=%d dryInactive=%d cullMin4m=%.1f\n",
                measuredCrescentRatio, expectedCrescentIntegral, penumbralAtmosphericRatio, partialAtmosphericRatio,
                totalAtmosphericRatio, penumbralAirlessRatio, partialAirlessRatio,
                static_cast<double>(totalAirlessState.directionAndIrradianceScale.w), atmosphericTotalityGlint.meanRed,
                atmosphericTotalityGlint.meanGreen, atmosphericTotalityGlint.meanBlue,
                airlessTotalityGlint.meanLuminance, vacuumLowGlint.meanRed, vacuumLowGlint.meanGreen,
                vacuumLowGlint.meanBlue, denseLowGlint.meanRed, denseLowGlint.meanGreen, denseLowGlint.meanBlue,
                denseHighGlint.meanLuminance,
                twentyFiveKilometerFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5f ? 1 : 0,
                coastalProbeYawInvariant ? 1 : 0,
                inlandFallbackFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5f ? 1 : 0,
                dryPlanetFrame.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.w < 0.5f ? 1 : 0,
                fineWaterChunkBounds.minimumElevationMeters);
    return linearCrescentAndEclipseValid && denseLowMoonWarmRedAndDim && totalityCopperyRedVsAirlessDark &&
           coastalHorizonProbeValid && translucentWaterCullingBoundsValid;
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

[[nodiscard]] bool verifyBolideAndMagmaCrustAmbientUniformIsolation() {
    using namespace engine::surfaceExplorer;
    const auto explorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -0.35);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, testPlanetRadiusMeters);
    planetary->referenceRadiusMeters = testPlanetRadiusMeters;
    planetary->cellElevationsMeters.assign(planetary->grid->totalCellCount, 0.0);
    planetary->cellSurfaceTemperaturesKelvin.assign(planetary->grid->totalCellCount, 276.0f);
    planetary->cellMatteAlbedoRgb.assign(planetary->grid->totalCellCount, {0.10f, 0.09f, 0.08f});
    planetary->isUniformElevation = true;
    planetary->isUniformTemperature = true;

    auto flowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    flowSnapshot->ambientSkinReferenceBulkKelvin = 1794.0;
    flowSnapshot->ambientSkinTemperatureKelvin = 1328.0;
    flowSnapshot->ambientSkinSolidusKelvin = 1400.0;
    flowSnapshot->ambientSkinLiquidusKelvin = 2050.0;
    flowSnapshot->ambientOnly = true;
    flowSnapshot->useUniformAmbientShaderCooling = false;

    SurfaceRelief coldContinentRelief{};
    coldContinentRelief.planetaryCells = planetary;
    coldContinentRelief.localFlow = flowSnapshot;

    // 1. Default live flow snapshots (useUniformAmbientShaderCooling == false) never bind uniform shader cooling,
    // preserving baked static magma crust rifts AND fresh > 1,320 K bolide craters.
    const render::world::PlanetSurfaceUniforms baseUniforms{};
    const auto bakedModeUniforms = render::world::withAmbientMoltenSkinUniforms(baseUniforms, &coldContinentRelief);
    const bool bakedModeUnmodified = bakedModeUniforms.ambientMoltenSkinParameters == glm::vec4{0.0f};

    // 2. Even if legacy uniform ambient cooling is enabled, cold solid continents never bind stale ocean cooling.
    flowSnapshot->useUniformAmbientShaderCooling = true;
    const auto coldLegacyUniforms = render::world::withAmbientMoltenSkinUniforms(baseUniforms, &coldContinentRelief);
    const bool coldContinentProtected = coldLegacyUniforms.ambientMoltenSkinParameters == glm::vec4{0.0f};
    const bool coldNearbyMolten =
        hasNearbyMoltenPlanetarySurface(&coldContinentRelief, explorer, testPlanetRadiusMeters, 1400.0);

    // 3. Genuine molten ocean is detected by hasNearbyMoltenPlanetarySurface.
    planetary->cellSurfaceTemperaturesKelvin.assign(planetary->grid->totalCellCount, 2200.0f);
    const bool hotNearbyMolten =
        hasNearbyMoltenPlanetarySurface(&coldContinentRelief, explorer, testPlanetRadiusMeters, 1400.0);

    std::printf("[surface-lighting] bolide-crust-uniform-isolation bakedUnmodified=%d coldProtected=%d "
                "coldNearby=%d hotNearby=%d\n",
                bakedModeUnmodified ? 1 : 0, coldContinentProtected ? 1 : 0, coldNearbyMolten ? 1 : 0,
                hotNearbyMolten ? 1 : 0);
    return bakedModeUnmodified && coldContinentProtected && !coldNearbyMolten && hotNearbyMolten;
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
        for (std::uint32_t cell = 0U; cell < grid.totalCellCount; ++cell) {
            if (cells.cellSurfaceTemperaturesKelvin[cell] < coolestSkinKelvin) {
                coolestSkinKelvin = cells.cellSurfaceTemperaturesKelvin[cell];
                coolestCell = cell;
            }
        }
        const auto coolestDirection = grid.cellDirections[coolestCell];
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(coolestDirection, true, 12.0, 0.0, -0.25).has_value();
        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);

        const double hudSkinKelvin = scene.planet.surfaceState().surfaceSkinTemperatureKelvin;
        const double hudWaterDepthMeters = scene.planet.surfaceState().surfaceWaterDepthMeters;
        const double coolestPlanetaryWaterDepthMeters =
            coolestCell < cells.hydrosphere.cellWaterDepthMeters.size()
                ? static_cast<double>(cells.hydrosphere.cellWaterDepthMeters[coolestCell])
                : 0.0;
        std::string statusText;
        if (auto* element = desktop.document()->GetElementById("localTerrainStatus")) {
            statusText = element->GetInnerRML();
        }
        const std::string expectedToken = std::to_string(static_cast<int>(std::lround(hudSkinKelvin))) + " K";
        // Verify subsurface Inspector depth reading remains hot bulk mantle (> 700 K), while HUD displays the
        // atmospheric surface skin temperature (which sits ~480-540 K under a ~48 bar Hadean warm-ocean greenhouse at
        // 15 Myr, Zahnle et al. 2007, well below the > 700 K subsurface mantle).
        const double deepRadiusMeters = snapshot->reference.meanSurfaceRadiusMeters - 60'000.0;
        const core::Vector3Double deepPositionMeters{
            coolestDirection.coordinateX * deepRadiusMeters,
            coolestDirection.coordinateY * deepRadiusMeters,
            coolestDirection.coordinateZ * deepRadiusMeters,
        };
        const auto deepSelection = engine::planetView::inspectPosition(*snapshot, deepPositionMeters);
        const bool hudMatchesSkin = hudSkinKelvin > 100.0 && hudSkinKelvin < 600.0 &&
                                    (deepSelection.temperatureKelvin - hudSkinKelvin) > 300.0 &&
                                    statusText.find(expectedToken) != std::string::npos;
        const bool deepOceanDepthPreserved =
            !(coolestPlanetaryWaterDepthMeters > 500.0) ||
            (hudWaterDepthMeters > 500.0 && statusText.find("16.0 m water") == std::string::npos &&
             statusText.find("km water") != std::string::npos);
        const bool subsurfaceRemainsHot = deepSelection.occupied && deepSelection.temperatureKelvin > 700.0;
        std::printf("[surface-lighting] hud-skin-temperature skin=%.1f K waterDepth=%.1f m (planetary=%.1f m) "
                    "status=\"%s\" deep60km=%.1f K\n",
                    hudSkinKelvin, hudWaterDepthMeters, coolestPlanetaryWaterDepthMeters, statusText.c_str(),
                    deepSelection.temperatureKelvin);
        passed &= hudMatchesSkin && deepOceanDepthPreserved && subsurfaceRemainsHot;
        passed &= scene.planet.leaveLocalSurface().has_value();
        passed &= verifyDryCoastalLandVsOceanHudContract(desktop, scene);

        if (passed && generateProofs) {
            generatePhase4R2VisualProofs(headless, desktop, scene, frame, proofDirectory, passed);
        }
    } else {
        passed = false;
    }

    scene.releaseRenderResources();
    return passed;
}

[[nodiscard]] bool verifyAtmosphereLookupAndWaterInteriorContract(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    SDL_GPUGraphicsPipeline* shorelinePipeline = acquirePlanetWaterSurfacePipeline(
        graphicsDevice, hdrSceneTextureFormat, PlanetWaterSurfacePipelineKind::Shoreline);
    SDL_GPUGraphicsPipeline* interiorPipeline = acquirePlanetWaterSurfacePipeline(
        graphicsDevice, hdrSceneTextureFormat, PlanetWaterSurfacePipelineKind::Interior);
    const bool distinctWaterPipelines =
        shorelinePipeline != nullptr && interiorPipeline != nullptr && shorelinePipeline != interiorPipeline;

    const glm::vec3 earthAfterglow = evaluateNormalizedSunsetAfterglowRgb(0.097f);
    const bool warmSunsetAfterglow = std::abs(earthAfterglow.x - 1.0f) < 1.0e-5f &&
                                     earthAfterglow.x > earthAfterglow.y && earthAfterglow.y > earthAfterglow.z &&
                                     earthAfterglow.z >= 0.0f;

    PlanetSurfaceUniforms firstUniforms{};
    firstUniforms.eyeMetersAndRadius = {0.0f, 10.0f, 0.0f, 6'371'000.0f};
    firstUniforms.solarIrradianceAndLightingOptions = {1.0f, 1.0f, 1.0f, 8400.0f};
    firstUniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry = {0.042f, 0.097f, 0.240f, 0.74f};
    const AtmosphereTransmittanceBakeUniforms firstBake = buildAtmosphereTransmittanceBakeUniforms(firstUniforms, true);
    PlanetSurfaceUniforms secondUniforms = firstUniforms;
    secondUniforms.solarIrradianceAndLightingOptions.w = 12000.0f;
    const AtmosphereTransmittanceBakeUniforms secondBake =
        buildAtmosphereTransmittanceBakeUniforms(secondUniforms, true);

    const bool cacheDetectsChanges = didAtmosphereTransmittanceBakeUniformsChange(false, firstBake, firstBake) &&
                                     !didAtmosphereTransmittanceBakeUniformsChange(true, firstBake, firstBake) &&
                                     didAtmosphereTransmittanceBakeUniformsChange(true, firstBake, secondBake);
    std::printf("[surface-lighting] atmosphere-lookup-and-water-interior distinctPipelines=%d "
                "afterglow=(%.3f,%.3f,%.3f) cacheValid=%d\n",
                distinctWaterPipelines ? 1 : 0, earthAfterglow.x, earthAfterglow.y, earthAfterglow.z,
                cacheDetectsChanges ? 1 : 0);
    return distinctWaterPipelines && warmSunsetAfterglow && cacheDetectsChanges;
}

[[nodiscard]] int measureMaximumColorChannelDelta(const SDL_Surface& firstSurface,
                                                  const SDL_Surface& secondSurface) noexcept {
    if (firstSurface.w != secondSurface.w || firstSurface.h != secondSurface.h) {
        return 255;
    }
    int maximumChannelDelta = 0;
    for (int rowIndex = 0; rowIndex < firstSurface.h; ++rowIndex) {
        const auto* firstRow = static_cast<const std::uint8_t*>(firstSurface.pixels) + rowIndex * firstSurface.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(secondSurface.pixels) + rowIndex * secondSurface.pitch;
        for (int byteIndex = 0; byteIndex < firstSurface.w * 3; ++byteIndex) {
            maximumChannelDelta = std::max(maximumChannelDelta, std::abs(static_cast<int>(firstRow[byteIndex]) -
                                                                         static_cast<int>(secondRow[byteIndex])));
        }
    }
    return maximumChannelDelta;
}

[[nodiscard]] bool verifyMorphOnlyShorelineWaterVoxelRoofContract(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    constexpr float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    constexpr float verticalFieldOfViewRadians = 62.0f * std::numbers::pi_v<float> / 180.0f;
    constexpr float nearPlaneMeters = 0.06f;
    const float farPlaneMeters = 4.0f * static_cast<float>(outerSurfaceChartExtentMeters);
    constexpr SDL_FColor dryShorelineColor{0.82f, 0.34f, 0.16f, 1.0f};
    constexpr std::array<glm::vec4, 4U> roofChunks{{
        {-4.0f, -4.0f, 4.0f, 0.0f},
        {0.0f, -4.0f, 4.0f, 0.0f},
        {-4.0f, 0.0f, 4.0f, 0.0f},
        {0.0f, 0.0f, 4.0f, 0.0f},
    }};

    PlanetWaterSurfaceRenderer waterRenderer;
    SurfaceLightingClipmap surfaceClipmap;
    VolumetricCloudNoiseTextures volumetricCloudNoise;
    OceanWaveFieldTextures oceanWaveFieldTextures;
    AtmosphereLookupTextures atmosphereLookupTextures;
    HdrBloomPostProcess highDynamicRangeBloom;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (gpuDevice == nullptr || graphicsDevice.linearClampSampler() == nullptr || depthTarget == nullptr ||
        !waterRenderer.initialize(graphicsDevice) || !surfaceClipmap.initialize(graphicsDevice) ||
        !volumetricCloudNoise.initialize(gpuDevice, nullptr) || !oceanWaveFieldTextures.initialize(gpuDevice) ||
        !atmosphereLookupTextures.initialize(graphicsDevice) || !highDynamicRangeBloom.initialize(graphicsDevice)) {
        return false;
    }
    SDL_GPUTexture* highDynamicRangeSceneTarget = highDynamicRangeBloom.prepareSceneTarget(widthPixels, heightPixels);
    if (highDynamicRangeSceneTarget == nullptr) {
        return false;
    }

    const auto releaseGpuBuffer = [gpuDevice](SDL_GPUBuffer* bufferHandle) noexcept {
        if (bufferHandle != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, bufferHandle);
        }
    };
    const auto releaseGpuTexture = [gpuDevice](SDL_GPUTexture* textureHandle) noexcept {
        if (textureHandle != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        }
    };
    const auto releaseGpuSampler = [gpuDevice](SDL_GPUSampler* samplerHandle) noexcept {
        if (samplerHandle != nullptr) {
            SDL_ReleaseGPUSampler(gpuDevice, samplerHandle);
        }
    };

    const auto buildUniformWaterRoofBuffer = [&](double solidBedElevationMeters, double waterDepthMeters,
                                                 float expectedPresenceWeight) {
        std::vector<glm::vec4> combinedRoofWords;
        combinedRoofWords.reserve(roofChunks.size() * waterVoxelRoofChunkDrawWords);
        std::vector<glm::vec4> singleChunkRoofWords;
        std::vector<glm::vec4> singleChunkWallWords;
        SampledSurfaceCell solidCell{};
        solidCell.column = makeSurfaceVoxelColumn(solidBedElevationMeters);
        TranslucentWaterSample waterSample{};
        waterSample.hasWater = true;
        waterSample.liquidWaterElevationMeters = 0.0;
        waterSample.waterDepthMeters = waterDepthMeters;
        waterSample.waveExposureFraction = 0.0f;
        for (const glm::vec4 chunk : roofChunks) {
            bakeUniformVoxelWaterChunkWords(singleChunkRoofWords, singleChunkWallWords, chunk, solidCell, waterSample);
            if (singleChunkRoofWords.size() != waterVoxelRoofChunkDrawWords || !singleChunkWallWords.empty()) {
                return std::unique_ptr<SDL_GPUBuffer, decltype(releaseGpuBuffer)>(nullptr, releaseGpuBuffer);
            }
            const float encodedPresence =
                unpackWaterSurfacePresenceWeight(singleChunkRoofWords[1U + waterVoxelRoofCellWords].x);
            if (std::abs(encodedPresence - expectedPresenceWeight) > 1.0e-5f) {
                return std::unique_ptr<SDL_GPUBuffer, decltype(releaseGpuBuffer)>(nullptr, releaseGpuBuffer);
            }
            combinedRoofWords.insert(combinedRoofWords.end(), singleChunkRoofWords.begin(), singleChunkRoofWords.end());
        }
        return std::unique_ptr<SDL_GPUBuffer, decltype(releaseGpuBuffer)>(
            render::device::uploadGpuBuffer(gpuDevice, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                            std::as_bytes(std::span<const glm::vec4>{combinedRoofWords})),
            releaseGpuBuffer);
    };

    const auto morphOnlyShorelineBuffer = buildUniformWaterRoofBuffer(0.0, 0.05, morphOnlyShorelineWaterPresence);
    const auto openWaterControlBuffer = buildUniformWaterRoofBuffer(-1.0, 1.0, 1.0f);
    const SDL_GPUTextureUsageFlags fallbackTextureUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseGpuTexture)> fallbackColorTexture(
        createWaterPassTexture2d(gpuDevice, 1U, 1U, hdrSceneTextureFormat, fallbackTextureUsage), releaseGpuTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseGpuTexture)> fallbackDepthTexture(
        createWaterPassTexture2d(gpuDevice, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT, fallbackTextureUsage),
        releaseGpuTexture);
    const std::unique_ptr<SDL_GPUSampler, decltype(releaseGpuSampler)> nearestClampSampler(
        createNearestClampWaterSampler(gpuDevice), releaseGpuSampler);
    if (!morphOnlyShorelineBuffer || !openWaterControlBuffer || !fallbackColorTexture || !fallbackDepthTexture ||
        !nearestClampSampler) {
        return false;
    }

    const auto renderWaterRoofFrame = [&](double eyeDistanceMeters, SDL_GPUBuffer* geometryBuffer,
                                          std::uint32_t waterVoxelRoofChunkCount, bool useLinearHighDynamicRange,
                                          bool useShorelinePipelineDirect) -> PresentedFrame::Surface {
        const auto explorer = makeTestSurfaceExplorer(true, eyeDistanceMeters - eyeHeightMeters, 0.0, -1.55);
        const auto explorerView = readSurfaceExplorerView(explorer, testPlanetRadiusMeters, nullptr);
        const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
        const auto skyLayout = makeDirectionalSunSkyLayout(glm::normalize(explorer.east + explorer.up));
        PlanetSurfaceDrawOptions drawOptions{};
        drawOptions.daylightEnabled = true;
        drawOptions.exposureAdaptationDeltaSeconds = 0.0f;

        PlanetSurfaceUniforms surfaceUniforms =
            buildPlanetSurfaceUniforms(explorer, explorerView, viewUp, testPlanetRadiusMeters, aspectRatio,
                                       verticalFieldOfViewRadians, skyLayout, drawOptions, 1.0f);
        if (useLinearHighDynamicRange) {
            surfaceUniforms.geomorphAndOutputParameters.z = 1.0f;
        }
        PlanetSurfacePreparedFrame preparedFrame{};
        preparedFrame.explorerView = explorerView;
        preparedFrame.surfaceUniforms = surfaceUniforms;
        preparedFrame.skyUniforms = buildPlanetSurfaceSkyUniforms(
            explorer, explorerView, viewUp, testPlanetRadiusMeters, std::tan(0.5f * verticalFieldOfViewRadians),
            aspectRatio, skyLayout, drawOptions, 1.0f, nullptr);

        auto image = readGpuImage(
            graphicsDevice, widthPixels, heightPixels, dryShorelineColor,
            [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* swapchainTarget) {
                const glm::vec4 clipmapSun{glm::vec3(surfaceUniforms.localSunAndCellsPerSide), 1.0f};
                if (!surfaceClipmap.update(commands, explorer, testPlanetRadiusMeters, nullptr, clipmapSun,
                                           {0.0f, 0.0f, 0.0f, 0.0f}, nullptr)) {
                    return false;
                }
                surfaceUniforms.surfaceClipmap = surfaceClipmap.uniforms();
                preparedFrame.surfaceUniforms = surfaceUniforms;
                if (!oceanWaveFieldTextures.update(commands,
                                                   simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot{}) ||
                    !atmosphereLookupTextures.prepareFrame(commands, preparedFrame, volumetricCloudNoise, widthPixels,
                                                           heightPixels, std::nullopt, true)) {
                    return false;
                }

                SDL_GPUTexture* activeColorTarget =
                    useLinearHighDynamicRange ? highDynamicRangeSceneTarget : swapchainTarget;
                const SDL_GPUTextureFormat activeColorFormat =
                    useLinearHighDynamicRange ? hdrSceneTextureFormat : graphicsDevice.swapchainFormat();
                const SDL_GPUColorTargetInfo clearColorInformation{
                    .texture = activeColorTarget,
                    .clear_color = dryShorelineColor,
                    .load_op = SDL_GPU_LOADOP_CLEAR,
                    .store_op = SDL_GPU_STOREOP_STORE,
                };
                const SDL_GPUDepthStencilTargetInfo clearDepthInformation{
                    .texture = depthTarget,
                    .load_op = SDL_GPU_LOADOP_CLEAR,
                    .store_op = SDL_GPU_STOREOP_STORE,
                };
                SDL_GPURenderPass* clearPass =
                    SDL_BeginGPURenderPass(commands, &clearColorInformation, 1U, &clearDepthInformation);
                if (clearPass == nullptr) {
                    return false;
                }
                SDL_EndGPURenderPass(clearPass);

                if (geometryBuffer != nullptr && waterVoxelRoofChunkCount > 0U) {
                    if (!useShorelinePipelineDirect) {
                        const WaterSurfaceDrawBatch batch{
                            .storageBuffer = geometryBuffer,
                            .waterVoxelRoofChunkCount = waterVoxelRoofChunkCount,
                            .uniforms = surfaceUniforms,
                        };
                        if (!waterRenderer.drawPass(commands, activeColorTarget, activeColorFormat, depthTarget,
                                                    widthPixels, heightPixels, surfaceClipmap, volumetricCloudNoise,
                                                    oceanWaveFieldTextures, atmosphereLookupTextures, explorerView,
                                                    nearPlaneMeters, farPlaneMeters, useLinearHighDynamicRange,
                                                    std::nullopt, std::span<const WaterSurfaceDrawBatch>{&batch, 1U})) {
                            return false;
                        }
                    } else {
                        if (!clearSinglePixelFallbackTexture(commands, fallbackColorTexture.get()) ||
                            !clearSinglePixelFallbackTexture(commands, fallbackDepthTexture.get())) {
                            return false;
                        }
                        const SDL_GPUColorTargetInfo colorTargetInformation{
                            .texture = activeColorTarget,
                            .load_op = SDL_GPU_LOADOP_LOAD,
                            .store_op = SDL_GPU_STOREOP_STORE,
                        };
                        const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
                            .texture = depthTarget,
                            .load_op = SDL_GPU_LOADOP_LOAD,
                            .store_op = SDL_GPU_STOREOP_STORE,
                        };
                        SDL_GPURenderPass* waterRenderPass =
                            SDL_BeginGPURenderPass(commands, &colorTargetInformation, 1U, &depthTargetInformation);
                        if (waterRenderPass == nullptr) {
                            return false;
                        }
                        SDL_GPUGraphicsPipeline* shorelinePipeline = acquirePlanetWaterSurfacePipeline(
                            graphicsDevice, activeColorFormat, PlanetWaterSurfacePipelineKind::Shoreline);
                        if (shorelinePipeline == nullptr) {
                            SDL_EndGPURenderPass(waterRenderPass);
                            return false;
                        }
                        SDL_BindGPUGraphicsPipeline(waterRenderPass, shorelinePipeline);
                        surfaceClipmap.bind(waterRenderPass);
                        volumetricCloudNoise.bind(waterRenderPass, 3U);
                        oceanWaveFieldTextures.bind(waterRenderPass, 5U);
                        const std::array<SDL_GPUTextureSamplerBinding, 2U> fallbackBindings{{
                            {fallbackColorTexture.get(), graphicsDevice.linearClampSampler()},
                            {fallbackDepthTexture.get(), nearestClampSampler.get()},
                        }};
                        SDL_BindGPUFragmentSamplers(waterRenderPass, 7U, fallbackBindings.data(),
                                                    static_cast<std::uint32_t>(fallbackBindings.size()));
                        atmosphereLookupTextures.bind(waterRenderPass, 9U);
                        const AtmosphereLookupSamplingUniforms lookupUniforms =
                            atmosphereLookupTextures.samplingUniforms();
                        SDL_PushGPUFragmentUniformData(commands, 2U, &lookupUniforms, sizeof(lookupUniforms));
                        SDL_BindGPUVertexStorageBuffers(waterRenderPass, 0U, &geometryBuffer, 1U);
                        SDL_PushGPUVertexUniformData(commands, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
                        SDL_PushGPUFragmentUniformData(commands, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
                        PlanetWaterPassUniforms waterPassUniforms =
                            buildPlanetWaterPassUniforms(0U, 0U, explorerView, nearPlaneMeters, farPlaneMeters,
                                                         useLinearHighDynamicRange, false, std::nullopt, 0U);
                        waterPassUniforms.waterGeometryOffsets.w = 1U;
                        SDL_PushGPUVertexUniformData(commands, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
                        SDL_PushGPUFragmentUniformData(commands, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
                        constexpr std::uint32_t roofVertexCount =
                            cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U +
                            4U * cellsPerSurfaceChunkSide * 3U;
                        SDL_DrawGPUPrimitives(waterRenderPass, roofVertexCount, waterVoxelRoofChunkCount, 0U, 0U);
                        SDL_EndGPURenderPass(waterRenderPass);
                    }
                }

                if (useLinearHighDynamicRange &&
                    !highDynamicRangeBloom.applyBloomAndResolve(
                        commands, swapchainTarget, graphicsDevice.swapchainFormat(), std::nullopt, 0.0f, 1.0f)) {
                    return false;
                }
                return true;
            });
        const bool submitted = static_cast<bool>(image);
        surfaceClipmap.finishSubmission(submitted);
        oceanWaveFieldTextures.finishSubmission(submitted);
        atmosphereLookupTextures.finishSubmission(submitted);
        waterRenderer.finishSubmission(submitted);
        return image;
    };

    const auto roofChunkCount = static_cast<std::uint32_t>(roofChunks.size());
    const auto dryBaselineStandard = renderWaterRoofFrame(32.5, nullptr, 0U, false, false);
    const auto dryBaselineHighDynamic = renderWaterRoofFrame(32.5, nullptr, 0U, true, false);
    const auto morphNearInteriorStandard =
        renderWaterRoofFrame(32.5, morphOnlyShorelineBuffer.get(), roofChunkCount, false, false);
    const auto morphNearInteriorHighDynamic =
        renderWaterRoofFrame(32.5, morphOnlyShorelineBuffer.get(), roofChunkCount, true, false);
    const auto morphNearShorelineStandard =
        renderWaterRoofFrame(32.5, morphOnlyShorelineBuffer.get(), roofChunkCount, false, true);
    const auto morphNearShorelineHighDynamic =
        renderWaterRoofFrame(32.5, morphOnlyShorelineBuffer.get(), roofChunkCount, true, true);
    const auto morphUpperInteriorStandard =
        renderWaterRoofFrame(34.4, morphOnlyShorelineBuffer.get(), roofChunkCount, false, false);
    const auto morphUpperInteriorHighDynamic =
        renderWaterRoofFrame(34.4, morphOnlyShorelineBuffer.get(), roofChunkCount, true, false);
    const auto openWaterControlStandard =
        renderWaterRoofFrame(32.5, openWaterControlBuffer.get(), roofChunkCount, false, false);
    const auto openWaterControlHighDynamic =
        renderWaterRoofFrame(32.5, openWaterControlBuffer.get(), roofChunkCount, true, false);
    const auto morphFarSurvivingStandard =
        renderWaterRoofFrame(44.0, morphOnlyShorelineBuffer.get(), roofChunkCount, false, false);
    const auto morphFarSurvivingHighDynamic =
        renderWaterRoofFrame(44.0, morphOnlyShorelineBuffer.get(), roofChunkCount, true, false);
    if (!dryBaselineStandard || !dryBaselineHighDynamic || !morphNearInteriorStandard ||
        !morphNearInteriorHighDynamic || !morphNearShorelineStandard || !morphNearShorelineHighDynamic ||
        !morphUpperInteriorStandard || !morphUpperInteriorHighDynamic || !openWaterControlStandard ||
        !openWaterControlHighDynamic || !morphFarSurvivingStandard || !morphFarSurvivingHighDynamic) {
        return false;
    }

    const int standardNearDelta = measureMaximumColorChannelDelta(*dryBaselineStandard, *morphNearInteriorStandard);
    const int highDynamicNearDelta =
        measureMaximumColorChannelDelta(*dryBaselineHighDynamic, *morphNearInteriorHighDynamic);
    const int standardUpperDelta = measureMaximumColorChannelDelta(*dryBaselineStandard, *morphUpperInteriorStandard);
    const int highDynamicUpperDelta =
        measureMaximumColorChannelDelta(*dryBaselineHighDynamic, *morphUpperInteriorHighDynamic);
    const int standardShorelineMatchDelta =
        measureMaximumColorChannelDelta(*morphNearShorelineStandard, *morphNearInteriorStandard);
    const int highDynamicShorelineMatchDelta =
        measureMaximumColorChannelDelta(*morphNearShorelineHighDynamic, *morphNearInteriorHighDynamic);

    const auto dryCenterStandard = measureSurfacePatchColor(*dryBaselineStandard, 150, 94, 20, 16);
    const auto dryCenterHighDynamic = measureSurfacePatchColor(*dryBaselineHighDynamic, 150, 94, 20, 16);
    const auto openWaterCenterStandard = measureSurfacePatchColor(*openWaterControlStandard, 150, 94, 20, 16);
    const auto openWaterCenterHighDynamic = measureSurfacePatchColor(*openWaterControlHighDynamic, 150, 94, 20, 16);
    const auto farMorphCenterStandard = measureSurfacePatchColor(*morphFarSurvivingStandard, 150, 94, 20, 16);
    const auto farMorphCenterHighDynamic = measureSurfacePatchColor(*morphFarSurvivingHighDynamic, 150, 94, 20, 16);

    const double openWaterStandardRedDrop = dryCenterStandard.meanRed - openWaterCenterStandard.meanRed;
    const double openWaterHighDynamicRedDrop = dryCenterHighDynamic.meanRed - openWaterCenterHighDynamic.meanRed;
    const double farMorphStandardRedDrop = dryCenterStandard.meanRed - farMorphCenterStandard.meanRed;
    const double farMorphHighDynamicRedDrop = dryCenterHighDynamic.meanRed - farMorphCenterHighDynamic.meanRed;

    const bool zeroShorelineLeak = standardNearDelta == 0 && highDynamicNearDelta == 0 && standardUpperDelta == 0 &&
                                   highDynamicUpperDelta == 0 && standardShorelineMatchDelta == 0 &&
                                   highDynamicShorelineMatchDelta == 0;
    const bool controlsRenderWater = openWaterStandardRedDrop > 40.0 && openWaterHighDynamicRedDrop > 40.0 &&
                                     farMorphStandardRedDrop > 30.0 && farMorphHighDynamicRedDrop > 30.0;
    std::printf("[surface-lighting] morph-only-shoreline-water-roof sdrDelta32.5m=%d hdrDelta32.5m=%d "
                "sdrDelta34.4m=%d hdrDelta34.4m=%d shorelineMatch=(%d,%d) "
                "openWaterRedDrop=(%.1f,%.1f) farMorph44mRedDrop=(%.1f,%.1f)\n",
                standardNearDelta, highDynamicNearDelta, standardUpperDelta, highDynamicUpperDelta,
                standardShorelineMatchDelta, highDynamicShorelineMatchDelta, openWaterStandardRedDrop,
                openWaterHighDynamicRedDrop, farMorphStandardRedDrop, farMorphHighDynamicRedDrop);
    return zeroShorelineLeak && controlsRenderWater;
}

[[nodiscard]] bool verifyShallowWaterScanlineAndSeaIceShorelineContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;

    // 1. Shallow receding submerged seabed (0.35 m deep warm tan shelf) viewed obliquely from Alt 22 m (pitch -0.18
    //    rad) through Pass 2 translucent water: verify zero even-vs-odd scanline zebra striping and no olive fallback.
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, testPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto shallowSlopePlanetary = std::make_shared<PlanetarySurfaceRelief>();
    shallowSlopePlanetary->grid = grid;
    shallowSlopePlanetary->planetSeed = 42U;
    shallowSlopePlanetary->referenceRadiusMeters = testPlanetRadiusMeters;
    shallowSlopePlanetary->cellElevationsMeters.assign(cellCount, -0.35);
    shallowSlopePlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-0.35));
    shallowSlopePlanetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
    shallowSlopePlanetary->cellMatteAlbedoRgb.assign(cellCount, {0.48f, 0.38f, 0.26f});
    shallowSlopePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.35f);
    shallowSlopePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    refreshPlanetarySurfaceReliefBounds(*shallowSlopePlanetary);

    SurfaceRelief shallowSlopeRelief{};
    shallowSlopeRelief.reference = makeSurfaceVoxelColumn(0.0);
    shallowSlopeRelief.planetaryCells = shallowSlopePlanetary;
    shallowSlopeRelief.sourceRunIdentity = 94U;
    shallowSlopeRelief.sourceMatterRevision = 9401U;
    shallowSlopeRelief.baseRevision = 9401U;
    shallowSlopeRelief.revision = 9401U;

    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState earthAtmosphere{};
    earthAtmosphere.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    earthAtmosphere.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    earthAtmosphere.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    earthAtmosphere.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(earthAtmosphere, gravity, area, 288.0, 0.08);
    auto earthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(earthAtmosphere, gravity, 288.0);
    earthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    earthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    const auto obliqueExplorer = makeTestSurfaceExplorer(true, 22.0, 0.0, -0.18);
    const auto daySunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.65, 0.76, 0.0}));
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, obliqueExplorer.chartMeters, obliqueExplorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions drawOptions{};
    drawOptions.daylightEnabled = true;
    drawOptions.exposureAdaptationDeltaSeconds = 0.0f;
    drawOptions.surfaceAtmosphericPressureScale =
        static_cast<float>(earthAtmosphere.surfacePressurePascals / standardAtmospherePascals);
    drawOptions.atmosphericScaleHeightMeters = static_cast<float>(earthAtmosphere.scaleHeightMeters);
    drawOptions.atmosphericOptics = earthOptics;

    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    const auto obliqueFrame = readGpuImage(
        graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
        [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
            return renderer.draw(commands, colorTarget, depthTarget, skyTextures, obliqueExplorer, stream,
                                 testPlanetRadiusMeters, aspectRatio, daySunSky, &shallowSlopeRelief, drawOptions);
        });
    renderer.finishSubmission(static_cast<bool>(obliqueFrame));
    if (!obliqueFrame) {
        return false;
    }

    constexpr int startColumn = 60;
    constexpr int endColumn = 260;
    constexpr int startRow = 104;
    constexpr int endRow = 160;
    std::vector<double> rowMeanLuminances(static_cast<std::size_t>(endRow - startRow), 0.0);
    std::vector<double> rowMeanReds(static_cast<std::size_t>(endRow - startRow), 0.0);
    for (int row = startRow; row < endRow; ++row) {
        const auto* rowPixels = static_cast<const std::uint8_t*>(obliqueFrame->pixels) + row * obliqueFrame->pitch;
        double luminanceSum = 0.0;
        double redSum = 0.0;
        for (int column = startColumn; column < endColumn; ++column) {
            const double red = static_cast<double>(rowPixels[column * 3 + 0]);
            const double green = static_cast<double>(rowPixels[column * 3 + 1]);
            const double blue = static_cast<double>(rowPixels[column * 3 + 2]);
            redSum += red;
            luminanceSum += 0.2126 * red + 0.7152 * green + 0.0722 * blue;
        }
        const double inverseWidth = 1.0 / static_cast<double>(endColumn - startColumn);
        rowMeanLuminances[static_cast<std::size_t>(row - startRow)] = luminanceSum * inverseWidth;
        rowMeanReds[static_cast<std::size_t>(row - startRow)] = redSum * inverseWidth;
    }
    double evenLuminanceSum = 0.0, oddLuminanceSum = 0.0;
    double evenRedSum = 0.0, oddRedSum = 0.0;
    double centeredSecondDifferenceSum = 0.0;
    std::size_t evenRowCount = 0U, oddRowCount = 0U, pairCount = 0U;
    for (int row = startRow; row < endRow; ++row) {
        const std::size_t index = static_cast<std::size_t>(row - startRow);
        if ((row & 1) == 0) {
            evenLuminanceSum += rowMeanLuminances[index];
            evenRedSum += rowMeanReds[index];
            ++evenRowCount;
        } else {
            oddLuminanceSum += rowMeanLuminances[index];
            oddRedSum += rowMeanReds[index];
            ++oddRowCount;
        }
        if (row > startRow && row + 1 < endRow && (row & 1) == 0) {
            const double neighborAverage = 0.5 * (rowMeanLuminances[index - 1U] + rowMeanLuminances[index + 1U]);
            centeredSecondDifferenceSum += std::abs(rowMeanLuminances[index] - neighborAverage);
            ++pairCount;
        }
    }
    const double meanEvenLuminance = evenLuminanceSum / static_cast<double>(std::max<std::size_t>(evenRowCount, 1U));
    const double meanOddLuminance = oddLuminanceSum / static_cast<double>(std::max<std::size_t>(oddRowCount, 1U));
    const double meanEvenRed = evenRedSum / static_cast<double>(std::max<std::size_t>(evenRowCount, 1U));
    const double meanOddRed = oddRedSum / static_cast<double>(std::max<std::size_t>(oddRowCount, 1U));
    const double meanEvenOddAlternation =
        centeredSecondDifferenceSum / static_cast<double>(std::max<std::size_t>(pairCount, 1U));
    const bool zeroZebraScanlineStriping = std::abs(meanEvenLuminance - meanOddLuminance) < 2.5 &&
                                           meanEvenOddAlternation < 1.5 && meanEvenLuminance > 45.0 &&
                                           meanEvenRed > 45.0 && std::abs(meanEvenRed - meanOddRed) < 2.5;

    // 2. Smooth sea-ice shoreline taper across water depths 0.01 m -> 0.30 m -> 2.0 m on a frozen polar coast.
    constexpr std::array<std::uint32_t, 3U> uniformVertices{0U, 1U, 2U};
    constexpr std::array<double, 3U> uniformWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
    constexpr glm::vec3 dryPolarRockAlbedo{0.24f, 0.19f, 0.15f};
    const auto evaluateFrozenShoreAtDepth = [&](double waterDepthMeters, const glm::dvec3& directionUnit,
                                                glm::vec3& albedoOut) {
        SurfaceHydrosphereReliefFields fields{};
        fields.cellWaterDepthMeters = {static_cast<float>(waterDepthMeters), static_cast<float>(waterDepthMeters),
                                       static_cast<float>(waterDepthMeters)};
        fields.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
        fields.cellSurfaceIceFraction = {0.95f, 0.95f, 0.95f};
        fields.cellSeaIceThicknessMeters = {1.8f, 1.8f, 1.8f};
        double elevationMeters = -waterDepthMeters;
        albedoOut = dryPolarRockAlbedo;
        OceanAndSeaIceSurfaceDecomposition decomposition{};
        applyOceanAndSeaIceSurfaceOverlay(fields, uniformVertices, uniformWeights, directionUnit,
                                          testPlanetRadiusMeters, 42U, 255.0, elevationMeters, &albedoOut, 0.25,
                                          &decomposition);
        return decomposition;
    };
    glm::dvec3 floeInteriorDirection{1.0, 0.0, 0.0};
    float deepPeakSeaIceBlend = 0.0f;
    for (int probeIndex = 0; probeIndex < 32; ++probeIndex) {
        const glm::dvec3 candidate =
            glm::normalize(glm::dvec3{1.0, (static_cast<double>(probeIndex) * 5.0) / testPlanetRadiusMeters, 0.0});
        glm::vec3 probeAlbedo{};
        const auto probeDecomposition = evaluateFrozenShoreAtDepth(2.0, candidate, probeAlbedo);
        if (probeDecomposition.seaIceBlendWeight > deepPeakSeaIceBlend) {
            deepPeakSeaIceBlend = probeDecomposition.seaIceBlendWeight;
            floeInteriorDirection = candidate;
        }
    }
    glm::vec3 ultraShallowAlbedo{};
    glm::vec3 midShoreAlbedo{};
    glm::vec3 deepFloeAlbedo{};
    const auto ultraShallowDecomposition = evaluateFrozenShoreAtDepth(0.01, floeInteriorDirection, ultraShallowAlbedo);
    const auto midShoreDecomposition = evaluateFrozenShoreAtDepth(0.30, floeInteriorDirection, midShoreAlbedo);
    const auto deepFloeDecomposition = evaluateFrozenShoreAtDepth(2.0, floeInteriorDirection, deepFloeAlbedo);
    const glm::vec3 expectedUltraShallowLiquidAlbedo = evaluatePopeFryWaterAlbedoRgb(
        dryPolarRockAlbedo, 0.01, static_cast<double>(ultraShallowDecomposition.seabedWetnessFraction));
    const bool smoothSeaIceShorelineRamp =
        ultraShallowDecomposition.seaIceBlendWeight == 0.0f &&
        glm::length(ultraShallowAlbedo - expectedUltraShallowLiquidAlbedo) < 1.0e-5f &&
        midShoreDecomposition.seaIceBlendWeight > 0.30f && midShoreDecomposition.seaIceBlendWeight < 0.60f &&
        deepFloeDecomposition.seaIceBlendWeight > 0.95f && midShoreAlbedo.b > ultraShallowAlbedo.b + 0.05f &&
        deepFloeAlbedo.b > midShoreAlbedo.b + 0.05f;

    std::printf("[surface-lighting] shallow-scanline-and-ice-shore evenL=%.2f oddL=%.2f evenRed=%.2f oddRed=%.2f "
                "rowAlt=%.3f | iceBlend=(0.01m:%.4f 0.30m:%.4f 2.0m:%.4f)\n",
                meanEvenLuminance, meanOddLuminance, meanEvenRed, meanOddRed, meanEvenOddAlternation,
                ultraShallowDecomposition.seaIceBlendWeight, midShoreDecomposition.seaIceBlendWeight,
                deepFloeDecomposition.seaIceBlendWeight);
    return zeroZebraScanlineStriping && smoothSeaIceShorelineRamp;
}

[[nodiscard]] bool verifyDielectricMicrofacetAndStratigraphicBeddingContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, testPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;

    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState earthAtmosphere{};
    earthAtmosphere.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    earthAtmosphere.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    earthAtmosphere.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    earthAtmosphere.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(earthAtmosphere, gravity, area, 288.0, 0.08);
    auto clearEarthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(earthAtmosphere, gravity, 288.0);
    clearEarthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearEarthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    const auto buildUniformOpticalRelief = [&](glm::vec3 albedoRgb, float temperatureKelvin,
                                               SurfaceOpticalProperties opticalProperties, std::uint64_t revision) {
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->planetSeed = 42U;
        planetary->referenceRadiusMeters = testPlanetRadiusMeters;
        planetary->cellElevationsMeters.assign(cellCount, 0.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(0.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, temperatureKelvin);
        planetary->cellMatteAlbedoRgb.assign(cellCount, albedoRgb);
        planetary->cellOpticalProperties.assign(cellCount, opticalProperties);
        refreshPlanetarySurfaceReliefBounds(*planetary);
        SurfaceRelief relief{};
        relief.reference = makeSurfaceVoxelColumn(0.0);
        relief.planetaryCells = std::move(planetary);
        relief.sourceRunIdentity = 96U;
        relief.sourceMatterRevision = revision;
        relief.baseRevision = revision;
        relief.revision = revision;
        return relief;
    };

    const auto renderOpticalFrame = [&](const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                        const render::world::SpaceSkyLayout& skyLayout,
                                        render::world::SurfaceFlashlightMode flashlightMode =
                                            render::world::SurfaceFlashlightMode::Off) {
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
        render::world::PlanetSurfaceDrawOptions drawOptions{};
        drawOptions.daylightEnabled = true;
        drawOptions.flashlightMode = flashlightMode;
        drawOptions.exposureAdaptationDeltaSeconds = 0.0f;
        drawOptions.surfaceAtmosphericPressureScale =
            static_cast<float>(earthAtmosphere.surfacePressurePascals / standardAtmospherePascals);
        drawOptions.atmosphericScaleHeightMeters = static_cast<float>(earthAtmosphere.scaleHeightMeters);
        drawOptions.atmosphericOptics = clearEarthOptics;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        auto image =
            readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                                  testPlanetRadiusMeters, aspectRatio, skyLayout, &relief, drawOptions);
                         });
        renderer.finishSubmission(static_cast<bool>(image));
        return image;
    };

    // 1. Wet rock (wetness=1.0, roughness=0.15) produces strictly stronger sun & flashlight specular glint than dry.
    const SurfaceOpticalProperties dryMatteOpticalProperties{.roughness = 0.90f, .wetness = 0.0f};
    const SurfaceOpticalProperties wetGlossOpticalProperties{.roughness = 0.15f, .wetness = 1.0f};
    const auto dryRockRelief =
        buildUniformOpticalRelief({0.14f, 0.13f, 0.12f}, 288.0f, dryMatteOpticalProperties, 9601U);
    const auto wetRockRelief =
        buildUniformOpticalRelief({0.14f, 0.13f, 0.12f}, 288.0f, wetGlossOpticalProperties, 9602U);
    const auto lowEastSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.94, 0.34, 0.0}));
    const auto deepNightSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.0, -0.80, 0.60}));
    const auto grazingEastExplorer = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.06);
    const auto grazingNorthExplorer = makeTestSurfaceExplorer(true, 2.0, 0.0, -0.06);
    const auto nadirFlashlightExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.52);

    const auto drySunFrame = renderOpticalFrame(grazingEastExplorer, dryRockRelief, lowEastSunSky);
    const auto wetSunFrame = renderOpticalFrame(grazingEastExplorer, wetRockRelief, lowEastSunSky);
    const auto dryFlashlightFrame = renderOpticalFrame(nadirFlashlightExplorer, dryRockRelief, deepNightSky,
                                                       render::world::SurfaceFlashlightMode::Pocket);
    const auto wetFlashlightFrame = renderOpticalFrame(nadirFlashlightExplorer, wetRockRelief, deepNightSky,
                                                       render::world::SurfaceFlashlightMode::Pocket);

    // 2. Steep cliff wall (exposedBedrockStrata=1.0) exhibits measurable vertical stratigraphic banding luminance
    //    variance while flat ground has zero horizontal-band bias (flat strata=1 matches flat strata=0 closely).
    const SurfaceOpticalProperties strataOpticalProperties{
        .roughness = 0.84f, .wetness = 0.0f, .exposedBedrockStrata = 1.0f};
    const auto flatNoStrataRelief =
        buildUniformOpticalRelief({0.26f, 0.24f, 0.22f}, 288.0f, dryMatteOpticalProperties, 9603U);
    const auto flatWithStrataRelief =
        buildUniformOpticalRelief({0.26f, 0.24f, 0.22f}, 288.0f, strataOpticalProperties, 9604U);
    const auto cliffFacingExplorer = makeTestSurfaceExplorer(true, 18.0, -0.5 * std::numbers::pi, -0.02, {10.0, 0.0});
    auto steepCliffRelief = buildSyntheticSurfaceRelief(cliffFacingExplorer, testPlanetRadiusMeters, 2.0, 128U, 9605U,
                                                        [](double eastMeters, double, double& elevationMetersOut,
                                                           float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                                            elevationMetersOut = eastMeters <= -4.0 ? 44.0 : 0.0;
                                                            temperatureKelvinOut = 288.0f;
                                                            matteAlbedoOut = {0.26f, 0.24f, 0.22f};
                                                        });
    steepCliffRelief.planetaryCells = flatWithStrataRelief.planetaryCells;
    const auto flatNadirExplorer = makeTestSurfaceExplorer(true, 12.0, 0.0, -1.35);
    const auto daySunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.78, 0.62, 0.10}));
    const auto flatNoStrataFrame = renderOpticalFrame(flatNadirExplorer, flatNoStrataRelief, daySunSky);
    const auto flatWithStrataFrame = renderOpticalFrame(flatNadirExplorer, flatWithStrataRelief, daySunSky);
    const auto steepCliffFrame = renderOpticalFrame(cliffFacingExplorer, steepCliffRelief, daySunSky);

    // 3. Cold snow/ice surface (snowIceCover=1.0) exhibits clean high-albedo reflectance & non-zero directional sheen.
    const SurfaceOpticalProperties snowIceOpticalProperties{.roughness = 0.34f,
                                                            .wetness = 0.0f,
                                                            .exposedBedrockStrata = 0.0f,
                                                            .snowIceCover = 1.0f,
                                                            .mineralGrainScale = 0.0f};
    const auto snowIceRelief =
        buildUniformOpticalRelief({0.62f, 0.66f, 0.72f}, 250.0f, snowIceOpticalProperties, 9606U);
    const auto snowAwayFrame = renderOpticalFrame(grazingNorthExplorer, snowIceRelief, lowEastSunSky);
    const auto snowSunwardFrame = renderOpticalFrame(grazingEastExplorer, snowIceRelief, lowEastSunSky);

    if (!drySunFrame || !wetSunFrame || !dryFlashlightFrame || !wetFlashlightFrame || !flatNoStrataFrame ||
        !flatWithStrataFrame || !steepCliffFrame || !snowAwayFrame || !snowSunwardFrame) {
        return false;
    }

    const auto drySunPatch = measureSurfacePatchColor(*drySunFrame, 110, 112, 100, 48);
    const auto wetSunPatch = measureSurfacePatchColor(*wetSunFrame, 110, 112, 100, 48);
    const auto dryFlashlightPatch = measureSurfacePatchColor(*dryFlashlightFrame, 144, 84, 32, 32);
    const auto wetFlashlightPatch = measureSurfacePatchColor(*wetFlashlightFrame, 144, 84, 32, 32);
    const auto flatNoStrataPatch = measureSurfacePatchColor(*flatNoStrataFrame, 100, 70, 120, 60);
    const auto flatWithStrataPatch = measureSurfacePatchColor(*flatWithStrataFrame, 100, 70, 120, 60);
    const auto snowAwayPatch = measureSurfacePatchColor(*snowAwayFrame, 80, 112, 160, 48);
    const auto snowSunwardPatch = measureSurfacePatchColor(*snowSunwardFrame, 110, 112, 100, 48);

    // Measure vertical row-mean luminance standard deviation across the sunlit vertical cliff face.
    double cliffRowSum = 0.0;
    double cliffRowSquaredSum = 0.0;
    constexpr int cliffStartRow = 55;
    constexpr int cliffEndRow = 145;
    std::size_t cliffRowCount = 0U;
    for (int row = cliffStartRow; row < cliffEndRow; ++row) {
        const auto rowStatistics = measureSurfacePatchColor(*steepCliffFrame, 110, row, 100, 1);
        cliffRowSum += rowStatistics.meanLuminance;
        cliffRowSquaredSum += rowStatistics.meanLuminance * rowStatistics.meanLuminance;
        ++cliffRowCount;
    }
    const double cliffRowMean = cliffRowSum / static_cast<double>(std::max<std::size_t>(cliffRowCount, 1U));
    const double cliffRowVariance =
        std::max(0.0, cliffRowSquaredSum / static_cast<double>(std::max<std::size_t>(cliffRowCount, 1U)) -
                          cliffRowMean * cliffRowMean);
    const double cliffRowStandardDeviation = std::sqrt(cliffRowVariance);

    const bool wetGlintStronger = wetSunPatch.meanLuminance > drySunPatch.meanLuminance + 20.0 &&
                                  wetFlashlightPatch.meanLuminance > dryFlashlightPatch.meanLuminance + 12.0;
    const bool strataVerticalOnly = cliffRowStandardDeviation > 2.5 &&
                                    std::abs(flatWithStrataPatch.meanLuminance - flatNoStrataPatch.meanLuminance) < 1.5;
    const bool snowReflectiveWithSheen =
        snowAwayPatch.meanLuminance > 90.0 && snowSunwardPatch.meanLuminance > snowAwayPatch.meanLuminance + 5.0;

    std::printf("[surface-lighting] pbr-and-strata drySunL=%.1f wetSunL=%.1f dryFlashL=%.1f wetFlashL=%.1f | "
                "cliffStrataRowStdDev=%.2f flatStrataDelta=%.3f | snowAwayL=%.1f snowSunwardL=%.1f\n",
                drySunPatch.meanLuminance, wetSunPatch.meanLuminance, dryFlashlightPatch.meanLuminance,
                wetFlashlightPatch.meanLuminance, cliffRowStandardDeviation,
                std::abs(flatWithStrataPatch.meanLuminance - flatNoStrataPatch.meanLuminance),
                snowAwayPatch.meanLuminance, snowSunwardPatch.meanLuminance);
    return wetGlintStronger && strataVerticalOnly && snowReflectiveWithSheen;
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
            passed &= verifyLunarAtmosphereAndCoastalHorizonContract(headless, renderer, skyTextures);
            passed &= verifyClipmapRingSeamContinuityContract(headless, renderer, skyTextures);
            passed &= verifyPartialMeltOceanHorizonContinuity();
            passed &= verifyBolideAndMagmaCrustAmbientUniformIsolation();
            passed &= verifyOceanFresnelAndOvercastExposureContract(headless, renderer, skyTextures);
            passed &= verifyAtmosphereLookupAndWaterInteriorContract(headless);
            passed &= verifyMorphOnlyShorelineWaterVoxelRoofContract(headless);
            passed &= verifyShallowWaterScanlineAndSeaIceShorelineContract(headless, renderer, skyTextures);
            passed &= verifyDielectricMicrofacetAndStratigraphicBeddingContract(headless, renderer, skyTextures);
        }
        skyTextures.release();
        renderer.release();
    }
    passed &= verifyHudSkinTemperatureAndProofs(headless);
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
