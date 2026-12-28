#include "CoastalSurfaceFlowRenderParityTests.hpp"
#include "GpuContractTests.hpp"

#include "OceanFresnelAndExposureTests.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "SurfaceLightingProofs.hpp"
#include "ZeroCheatWaterGpuTests.hpp"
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
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-session/fn/DetectNearbyMoltenPlanetarySurface.hpp"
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

    const auto nightSky = makeDirectionalSunSkyLayout(-explorer.up);
    const auto flatLowSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, flatRelief,
                                                            testPlanetRadiusMeters, lowSunSky);
    const auto ridgeLowSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                             ridgeRelief, testPlanetRadiusMeters, lowSunSky);
    const auto flatOverheadSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                                 flatRelief, testPlanetRadiusMeters, overheadSky);
    const auto ridgeOverheadSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                                  ridgeRelief, testPlanetRadiusMeters, overheadSky);
    const auto ridgeNightSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               ridgeRelief, testPlanetRadiusMeters, nightSky);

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

    const auto nightSky = makeDirectionalSunSkyLayout(-explorer.up);
    const auto plainSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, plainRelief,
                                                          testPlanetRadiusMeters, nightSky);
    const auto canyonSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                           canyonRelief, testPlanetRadiusMeters, nightSky);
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
        const auto rotatedSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                                canyonRelief, testPlanetRadiusMeters, nightSky);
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
                                                            canyonRelief, testPlanetRadiusMeters, nightSky);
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
    const auto nightSky = makeDirectionalSunSkyLayout(-frontExplorer.up);

    const auto coldSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, frontExplorer,
                                                         coldRelief, testPlanetRadiusMeters, nightSky);
    const auto subThresholdSurface = renderSyntheticSurfaceScene(
        graphicsDevice, renderer, skyTextures, frontExplorer, warmSubThresholdRelief, testPlanetRadiusMeters, nightSky);
    const auto lavaFrontSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, frontExplorer,
                                                              moltenLavaRelief, testPlanetRadiusMeters, nightSky);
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
                                                             coldRelief, testPlanetRadiusMeters, nightSky);
    const auto lavaBackSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, backExplorer,
                                                             moltenLavaRelief, testPlanetRadiusMeters, nightSky);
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

    const auto darkShadowSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               darkOppositeRelief, testPlanetRadiusMeters, westSunSky);
    const auto warmBounceSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               warmTanFelsicRelief, testPlanetRadiusMeters, westSunSky);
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
                                                            plainRelief, testPlanetRadiusMeters, newMoonSky);
    const auto modernMoonSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               plainRelief, testPlanetRadiusMeters, modernFullMoonSky);
    const auto hadeanMoonSurface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer,
                                                               plainRelief, testPlanetRadiusMeters, hadeanCloseMoonSky);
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

    // 4. Verify <= 32 m foreground translucent water chunks and 64 m underwater closing-skirt chunks cover -72 m.
    std::uint32_t cullingHint = invalidDelaunayTriangleHint;
    const auto fineWaterChunkBounds =
        computeChunkStaticCullingBounds(SurfaceChunk{0, 0, 4, 0U, 0U}, testPlanetRadiusMeters, -2000.0, 2000.0,
                                        oceanPlanetary.get(), &explorer, cullingHint);
    const auto mediumWaterChunkBounds =
        computeChunkStaticCullingBounds(SurfaceChunk{0, 0, 32, 0U, 0U}, testPlanetRadiusMeters, -2000.0, 2000.0,
                                        oceanPlanetary.get(), &explorer, cullingHint);
    const auto closingSkirtWaterChunkBounds =
        computeChunkStaticCullingBounds(SurfaceChunk{0, 0, 64, 0U, 0U}, testPlanetRadiusMeters, -2000.0, 2000.0,
                                        oceanPlanetary.get(), &explorer, cullingHint);
    const bool translucentWaterCullingBoundsValid = fineWaterChunkBounds.minimumElevationMeters <= -72.0 &&
                                                    mediumWaterChunkBounds.minimumElevationMeters <= -72.0 &&
                                                    closingSkirtWaterChunkBounds.minimumElevationMeters <= -72.0;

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

    const auto nightSky = makeDirectionalSunSkyLayout(-explorer.up);
    const auto surface = renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, explorer, relief,
                                                     testPlanetRadiusMeters, nightSky);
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
    const bool coldNearbyMolten = engine::surfaceSession::hasNearbyMoltenPlanetarySurface(
        &coldContinentRelief, explorer, testPlanetRadiusMeters, 1400.0);

    // 3. Genuine molten ocean is detected by hasNearbyMoltenPlanetarySurface.
    planetary->cellSurfaceTemperaturesKelvin.assign(planetary->grid->totalCellCount, 2200.0f);
    const bool hotNearbyMolten = engine::surfaceSession::hasNearbyMoltenPlanetarySurface(
        &coldContinentRelief, explorer, testPlanetRadiusMeters, 1400.0);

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
        if ((row % 2) == 0) {
            evenLuminanceSum += rowMeanLuminances[index];
            evenRedSum += rowMeanReds[index];
            ++evenRowCount;
        } else {
            oddLuminanceSum += rowMeanLuminances[index];
            oddRedSum += rowMeanReds[index];
            ++oddRowCount;
        }
        if (row > startRow && row + 1 < endRow && (row % 2) == 0) {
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

    // 4. Faceted rock cleavage contrast on exposed rocky steep cliffs (basalt columnar & bedded sandstone) vs
    //    strictly 0.000 cleavage leakage on smooth sand, snow, and deep ocean water.
    const auto measureWithinRowHorizontalStandardDeviation = [](const SDL_Surface& surface, int startColumn,
                                                                int startRow, int width, int height) {
        double standardDeviationSum = 0.0;
        std::size_t rowCount = 0U;
        const int endRow = std::min(startRow + height, surface.h);
        const int endColumn = std::min(startColumn + width, surface.w);
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
            double sum = 0.0;
            double squaredSum = 0.0;
            std::size_t columnCount = 0U;
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                const double luminance = 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
                                         0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
                                         0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
                sum += luminance;
                squaredSum += luminance * luminance;
                ++columnCount;
            }
            if (columnCount > 0U) {
                const double mean = sum / static_cast<double>(columnCount);
                const double variance = std::max(0.0, squaredSum / static_cast<double>(columnCount) - mean * mean);
                standardDeviationSum += std::sqrt(variance);
                ++rowCount;
            }
        }
        return rowCount > 0U ? (standardDeviationSum / static_cast<double>(rowCount)) : 0.0;
    };

    const auto measureMaximumRgbDelta = [](const SDL_Surface& first, const SDL_Surface& second, int startColumn,
                                           int startRow, int width, int height) {
        double maximumDelta = 0.0;
        const int endRow = std::min({startRow + height, first.h, second.h});
        const int endColumn = std::min({startColumn + width, first.w, second.w});
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
            const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                for (int channel = 0; channel < 3; ++channel) {
                    const double delta = std::abs(static_cast<double>(firstRow[column * 3 + channel]) -
                                                  static_cast<double>(secondRow[column * 3 + channel]));
                    maximumDelta = std::max(maximumDelta, delta);
                }
            }
        }
        return maximumDelta;
    };

    const SurfaceOpticalProperties basaltCleavageOptical{
        .roughness = 0.78f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 1.0f,
        .snowIceCover = 0.0f,
        .mineralGrainScale = 0.67f,
    };
    const SurfaceOpticalProperties beddedSandstoneOptical{
        .roughness = 0.86f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 1.0f,
        .snowIceCover = 0.0f,
        .mineralGrainScale = 0.33f,
    };
    const SurfaceOpticalProperties smoothSandOptical{
        .roughness = 0.88f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 0.0f,
        .snowIceCover = 0.0f,
        .mineralGrainScale = 0.0f,
    };
    const auto buildPlanetarySlopeOpticalRelief =
        [&](double slopeGradient, glm::vec3 albedoRgb, float temperatureKelvin,
            SurfaceOpticalProperties opticalProperties, std::uint64_t revision) {
            auto relief = buildUniformOpticalRelief(albedoRgb, temperatureKelvin, opticalProperties, revision);
            auto mutablePlanetary = std::make_shared<PlanetarySurfaceRelief>(*relief.planetaryCells);
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double elevationMeters = -slopeGradient * testPlanetRadiusMeters *
                                               static_cast<double>(grid->cellDirections[cellIndex].coordinateX);
                mutablePlanetary->cellElevationsMeters[cellIndex] = elevationMeters;
                mutablePlanetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(elevationMeters);
            }
            refreshPlanetarySurfaceReliefBounds(*mutablePlanetary);
            relief.planetaryCells = std::move(mutablePlanetary);
            return relief;
        };
    const auto steepBasaltCliffRelief =
        buildPlanetarySlopeOpticalRelief(1.65, {0.26f, 0.24f, 0.22f}, 288.0f, basaltCleavageOptical, 9607U);
    const auto steepBeddedSandstoneRelief =
        buildPlanetarySlopeOpticalRelief(1.65, {0.26f, 0.24f, 0.22f}, 288.0f, beddedSandstoneOptical, 9608U);
    const auto steepSandSlopeRelief =
        buildPlanetarySlopeOpticalRelief(1.65, {0.26f, 0.24f, 0.22f}, 288.0f, smoothSandOptical, 9609U);
    const auto flatSandRelief = buildUniformOpticalRelief({0.54f, 0.44f, 0.30f}, 288.0f, smoothSandOptical, 9610U);

    // Deep calm ocean with underlying exposed bedrock vs plain seabed must have exact 0.000 cleavage leakage.
    const SurfaceOpticalProperties submergedBedrockOptical{
        .roughness = 0.58f,
        .wetness = 1.0f,
        .exposedBedrockStrata = 1.0f,
        .snowIceCover = 0.0f,
        .mineralGrainScale = 0.0f,
    };
    const SurfaceOpticalProperties submergedPlainOptical{
        .roughness = 0.58f,
        .wetness = 1.0f,
        .exposedBedrockStrata = 0.0f,
        .snowIceCover = 0.0f,
        .mineralGrainScale = 0.0f,
    };
    const auto buildCalmDeepOceanOpticalRelief = [&](SurfaceOpticalProperties seabedOptics, std::uint64_t revision) {
        auto relief = buildUniformOpticalRelief({0.14f, 0.13f, 0.12f}, 288.0f, seabedOptics, revision);
        auto mutablePlanetary = std::make_shared<PlanetarySurfaceRelief>(*relief.planetaryCells);
        mutablePlanetary->cellElevationsMeters.assign(cellCount, -2000.0);
        mutablePlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-2000.0));
        mutablePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2000.0f);
        mutablePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        mutablePlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
        mutablePlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
        refreshPlanetarySurfaceReliefBounds(*mutablePlanetary);
        relief.planetaryCells = std::move(mutablePlanetary);
        return relief;
    };
    const auto waterOverRockRelief = buildCalmDeepOceanOpticalRelief(submergedBedrockOptical, 9611U);
    const auto waterOverSandRelief = buildCalmDeepOceanOpticalRelief(submergedPlainOptical, 9612U);

    const SurfaceOpticalProperties snowOverBedrockOptical{
        .roughness = 0.34f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 1.0f,
        .snowIceCover = 1.0f,
        .mineralGrainScale = 0.34f,
    };
    const SurfaceOpticalProperties snowOverPlainOptical{
        .roughness = 0.34f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 0.0f,
        .snowIceCover = 1.0f,
        .mineralGrainScale = 0.34f,
    };
    const auto flatSnowOverBedrockRelief =
        buildUniformOpticalRelief({0.62f, 0.66f, 0.72f}, 250.0f, snowOverBedrockOptical, 9613U);
    const auto flatSnowOverPlainRelief =
        buildUniformOpticalRelief({0.62f, 0.66f, 0.72f}, 250.0f, snowOverPlainOptical, 9614U);

    const auto slopeFacingExplorer = makeTestSurfaceExplorer(true, 18.0, -0.5 * std::numbers::pi, -0.35, {10.0, 0.0});
    const auto obliqueSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.48, 0.62, 0.62}));
    const auto steepBasaltCliffFrame = renderOpticalFrame(slopeFacingExplorer, steepBasaltCliffRelief, obliqueSunSky);
    const auto steepBeddedSandstoneFrame =
        renderOpticalFrame(slopeFacingExplorer, steepBeddedSandstoneRelief, obliqueSunSky);
    const auto steepSandSlopeFrame = renderOpticalFrame(slopeFacingExplorer, steepSandSlopeRelief, obliqueSunSky);
    const auto flatSandFrame = renderOpticalFrame(flatNadirExplorer, flatSandRelief, daySunSky);
    const auto flatSnowOverBedrockFrame = renderOpticalFrame(flatNadirExplorer, flatSnowOverBedrockRelief, daySunSky);
    const auto flatSnowOverPlainFrame = renderOpticalFrame(flatNadirExplorer, flatSnowOverPlainRelief, daySunSky);
    const auto waterOverRockFrame = renderOpticalFrame(flatNadirExplorer, waterOverRockRelief, daySunSky);
    const auto waterOverSandFrame = renderOpticalFrame(flatNadirExplorer, waterOverSandRelief, daySunSky);
    if (!steepBasaltCliffFrame || !steepBeddedSandstoneFrame || !steepSandSlopeFrame || !flatSandFrame ||
        !flatSnowOverBedrockFrame || !flatSnowOverPlainFrame || !waterOverRockFrame || !waterOverSandFrame) {
        return false;
    }

    const double basaltCliffHorizontalStandardDeviation =
        measureWithinRowHorizontalStandardDeviation(*steepBasaltCliffFrame, 90, 60, 140, 80);
    const double beddedSandstoneHorizontalStandardDeviation =
        measureWithinRowHorizontalStandardDeviation(*steepBeddedSandstoneFrame, 90, 60, 140, 80);
    const double sandSlopeHorizontalStandardDeviation =
        measureWithinRowHorizontalStandardDeviation(*steepSandSlopeFrame, 90, 60, 140, 80);
    const double flatSandHorizontalStandardDeviation =
        measureWithinRowHorizontalStandardDeviation(*flatSandFrame, 100, 70, 120, 60);
    const double flatSnowCleavageMaximumDelta =
        measureMaximumRgbDelta(*flatSnowOverBedrockFrame, *flatSnowOverPlainFrame, 100, 70, 120, 60);
    const double waterCleavageMaximumDelta =
        measureMaximumRgbDelta(*waterOverRockFrame, *waterOverSandFrame, 100, 70, 120, 60);

    const bool rockyCliffsFaceted =
        basaltCliffHorizontalStandardDeviation > 5.0 && beddedSandstoneHorizontalStandardDeviation > 4.5 &&
        basaltCliffHorizontalStandardDeviation > sandSlopeHorizontalStandardDeviation * 1.45 &&
        beddedSandstoneHorizontalStandardDeviation > sandSlopeHorizontalStandardDeviation * 1.35;
    const bool smoothNonRockNoLeakage = flatSandHorizontalStandardDeviation < 3.5 &&
                                        flatSnowCleavageMaximumDelta == 0.0 && waterCleavageMaximumDelta == 0.0;
    std::printf("[surface-lighting] rock-cleavage basaltHorizStdDev=%.2f beddedHorizStdDev=%.2f "
                "sandSlopeHorizStdDev=%.2f flatSandHorizStdDev=%.2f snowCleavageMaxDelta=%.4f "
                "waterCleavageMaxDelta=%.4f\n",
                basaltCliffHorizontalStandardDeviation, beddedSandstoneHorizontalStandardDeviation,
                sandSlopeHorizontalStandardDeviation, flatSandHorizontalStandardDeviation, flatSnowCleavageMaximumDelta,
                waterCleavageMaximumDelta);

    // 5. Grazing-angle 32 m <-> 64 m open-ocean border sky-bleed regression (deep ocean & bright 8 m sand shelf).
    const auto buildUniformOceanRelief = [&](double seabedDepthMeters, glm::vec3 seabedAlbedoRgb,
                                             std::uint64_t revision) {
        auto relief = buildUniformOpticalRelief(seabedAlbedoRgb, 288.0f, smoothSandOptical, revision);
        auto mutablePlanetary = std::make_shared<PlanetarySurfaceRelief>(*relief.planetaryCells);
        mutablePlanetary->cellElevationsMeters.assign(cellCount, -seabedDepthMeters);
        mutablePlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-seabedDepthMeters));
        mutablePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, static_cast<float>(seabedDepthMeters));
        mutablePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        mutablePlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
        mutablePlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
        refreshPlanetarySurfaceReliefBounds(*mutablePlanetary);
        relief.planetaryCells = std::move(mutablePlanetary);
        return relief;
    };
    const auto measureOceanBorderMaximumSpikes = [](const SDL_Surface& surface, double& meanLuminanceOut,
                                                    double& maximumLuminanceSpikeOut, double& maximumBlueSpikeOut) {
        constexpr int startRow = 92;
        constexpr int endRow = 182;
        constexpr int startColumn = 40;
        constexpr int patchWidth = 240;
        std::vector<double> rowLuminances(static_cast<std::size_t>(endRow - startRow), 0.0);
        std::vector<double> rowBlues(static_cast<std::size_t>(endRow - startRow), 0.0);
        double luminanceSum = 0.0;
        for (int row = startRow; row < endRow; ++row) {
            const auto patch = measureSurfacePatchColor(surface, startColumn, row, patchWidth, 1);
            const std::size_t index = static_cast<std::size_t>(row - startRow);
            rowLuminances[index] = patch.meanLuminance;
            rowBlues[index] = patch.meanBlue;
            luminanceSum += patch.meanLuminance;
        }
        meanLuminanceOut = luminanceSum / static_cast<double>(endRow - startRow);
        maximumLuminanceSpikeOut = 0.0;
        maximumBlueSpikeOut = 0.0;
        for (std::size_t index = 2U; index + 2U < rowLuminances.size(); ++index) {
            const double neighborLuminance = 0.5 * (rowLuminances[index - 2U] + rowLuminances[index + 2U]);
            const double neighborBlue = 0.5 * (rowBlues[index - 2U] + rowBlues[index + 2U]);
            maximumLuminanceSpikeOut = std::max(maximumLuminanceSpikeOut, rowLuminances[index] - neighborLuminance);
            maximumBlueSpikeOut = std::max(maximumBlueSpikeOut, rowBlues[index] - neighborBlue);
        }
    };
    const auto deepOceanBorderRelief = buildUniformOceanRelief(2000.0, {0.14f, 0.13f, 0.12f}, 9615U);
    const auto sandShelfBorderRelief = buildUniformOceanRelief(8.0, {0.58f, 0.48f, 0.32f}, 9616U);
    const auto grazingOceanExplorer = makeTestSurfaceExplorer(true, 12.0, 0.5 * std::numbers::pi, -0.08);
    const auto deepOceanBorderFrame = renderOpticalFrame(grazingOceanExplorer, deepOceanBorderRelief, daySunSky);
    const auto sandShelfBorderFrame = renderOpticalFrame(grazingOceanExplorer, sandShelfBorderRelief, daySunSky);
    if (!deepOceanBorderFrame || !sandShelfBorderFrame) {
        return false;
    }
    double deepMeanLuminance = 0.0, deepLuminanceSpike = 0.0, deepBlueSpike = 0.0;
    double shelfMeanLuminance = 0.0, shelfLuminanceSpike = 0.0, shelfBlueSpike = 0.0;
    measureOceanBorderMaximumSpikes(*deepOceanBorderFrame, deepMeanLuminance, deepLuminanceSpike, deepBlueSpike);
    measureOceanBorderMaximumSpikes(*sandShelfBorderFrame, shelfMeanLuminance, shelfLuminanceSpike, shelfBlueSpike);
    const bool oceanBordersZeroSkyBleed = deepMeanLuminance > 10.0 && deepMeanLuminance < 180.0 &&
                                          shelfMeanLuminance > 10.0 && shelfMeanLuminance < 180.0 &&
                                          deepLuminanceSpike < 3.5 && deepBlueSpike < 4.5 &&
                                          shelfLuminanceSpike < 3.5 && shelfBlueSpike < 4.5;
    std::printf("[surface-lighting] ocean-border-sky-bleed deep=(meanL=%.1f spikeL=%.2f spikeB=%.2f) "
                "shelf8m=(meanL=%.1f spikeL=%.2f spikeB=%.2f)\n",
                deepMeanLuminance, deepLuminanceSpike, deepBlueSpike, shelfMeanLuminance, shelfLuminanceSpike,
                shelfBlueSpike);

    // 6. Stage B rock-crease shadow-gating check (vacuum sky so any direct-sun leak produces an unmistakable bright
    //    stripe): crisp +18 m exposed rock cliff lip inside a +90 m East mountain horizon shadow under a 22 deg East
    //    sun has dot(smoothNormal, sunDir) < 0 and dot(faceNormal, sunDir) > 0, and must stay darkly shadowed.
    const auto basaltPlanetaryTemplate =
        buildUniformOpticalRelief({0.26f, 0.24f, 0.22f}, 288.0f, basaltCleavageOptical, 9617U);
    const auto cliffLipExplorer = makeTestSurfaceExplorer(true, 26.0, 0.5 * std::numbers::pi, -0.85, {-6.0, 0.0});
    const double lowEastSunAngleRadians = 22.0 * std::numbers::pi / 180.0;
    const auto lowShadowSunSky =
        makeDirectionalSunSkyLayout(glm::normalize(cliffLipExplorer.east * std::cos(lowEastSunAngleRadians) +
                                                   cliffLipExplorer.up * std::sin(lowEastSunAngleRadians)));
    const auto buildCliffLipRelief = [&](bool withEastMountainShadow, std::uint64_t revision) {
        auto relief = buildSyntheticSurfaceRelief(
            cliffLipExplorer, testPlanetRadiusMeters, 2.0, 128U, revision,
            [withEastMountainShadow](double eastMeters, double, double& elevationMetersOut, float& temperatureKelvinOut,
                                     glm::vec3& matteAlbedoOut) {
                temperatureKelvinOut = 288.0f;
                matteAlbedoOut = {0.26f, 0.24f, 0.22f};
                if (withEastMountainShadow && eastMeters >= 48.0 && eastMeters <= 108.0) {
                    elevationMetersOut = 90.0;
                } else if (eastMeters >= 0.0 && eastMeters <= 12.0) {
                    elevationMetersOut = 18.0;
                } else if (eastMeters > -4.0 && eastMeters < 0.0) {
                    elevationMetersOut = 18.0 * ((eastMeters + 4.0) / 4.0);
                } else if (eastMeters > 12.0 && eastMeters < 16.0) {
                    elevationMetersOut = 18.0 * ((16.0 - eastMeters) / 4.0);
                } else {
                    elevationMetersOut = 0.0;
                }
            });
        relief.planetaryCells = basaltPlanetaryTemplate.planetaryCells;
        return relief;
    };
    const auto unshadowedCliffLipRelief = buildCliffLipRelief(false, 9618U);
    const auto shadowedCliffLipRelief = buildCliffLipRelief(true, 9619U);
    const auto unshadowedCliffLipFrame =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, cliffLipExplorer, unshadowedCliffLipRelief,
                                    testPlanetRadiusMeters, lowShadowSunSky);
    const auto shadowedCliffLipFrame =
        renderSyntheticSurfaceScene(graphicsDevice, renderer, skyTextures, cliffLipExplorer, shadowedCliffLipRelief,
                                    testPlanetRadiusMeters, lowShadowSunSky);
    if (!unshadowedCliffLipFrame || !shadowedCliffLipFrame) {
        return false;
    }
    const auto measureMaximumRowAndPixelLuminance = [](const SDL_Surface& surface, int startColumn, int startRow,
                                                       int width, int height, double& maximumRowLuminanceOut,
                                                       double& maximumPixelLuminanceOut) {
        maximumRowLuminanceOut = 0.0;
        maximumPixelLuminanceOut = 0.0;
        for (int row = startRow; row < startRow + height; ++row) {
            const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
            double rowLuminanceSum = 0.0;
            for (int column = startColumn; column < startColumn + width; ++column) {
                const double luminance = 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
                                         0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
                                         0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
                rowLuminanceSum += luminance;
                maximumPixelLuminanceOut = std::max(maximumPixelLuminanceOut, luminance);
            }
            maximumRowLuminanceOut = std::max(maximumRowLuminanceOut, rowLuminanceSum / static_cast<double>(width));
        }
    };
    const auto unshadowedLipPatch = measureSurfacePatchColor(*unshadowedCliffLipFrame, 90, 50, 140, 100);
    const auto shadowedLipPatch = measureSurfacePatchColor(*shadowedCliffLipFrame, 90, 50, 140, 100);
    double unshadowedLipPeakRow = 0.0, unshadowedLipPeakPixel = 0.0;
    double shadowedLipPeakRow = 0.0, shadowedLipPeakPixel = 0.0;
    measureMaximumRowAndPixelLuminance(*unshadowedCliffLipFrame, 90, 50, 140, 100, unshadowedLipPeakRow,
                                       unshadowedLipPeakPixel);
    measureMaximumRowAndPixelLuminance(*shadowedCliffLipFrame, 90, 50, 140, 100, shadowedLipPeakRow,
                                       shadowedLipPeakPixel);
    const bool cliffLipNoShadowSunLeak = unshadowedLipPeakRow > 60.0 &&
                                         shadowedLipPeakRow < unshadowedLipPeakRow * 0.30 &&
                                         shadowedLipPeakPixel < unshadowedLipPeakRow * 0.45 &&
                                         shadowedLipPatch.meanLuminance < unshadowedLipPatch.meanLuminance * 0.35;
    std::printf("[surface-lighting] cliff-lip-shadow-gating unshadowed=(meanL=%.1f peakRowL=%.1f peakPxL=%.1f) "
                "shadowed=(meanL=%.1f peakRowL=%.1f peakPxL=%.1f)\n",
                unshadowedLipPatch.meanLuminance, unshadowedLipPeakRow, unshadowedLipPeakPixel,
                shadowedLipPatch.meanLuminance, shadowedLipPeakRow, shadowedLipPeakPixel);

    return wetGlintStronger && strataVerticalOnly && snowReflectiveWithSheen && rockyCliffsFaceted &&
           smoothNonRockNoLeakage && oceanBordersZeroSkyBleed && cliffLipNoShadowSunLeak;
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
            passed &= verifyShallowWaterScanlineAndSeaIceShorelineContract(headless, renderer, skyTextures);
            passed &= verifyDielectricMicrofacetAndStratigraphicBeddingContract(headless, renderer, skyTextures);
            passed &= verifyZeroCheatWaterAndClipmapShelteringContract(headless, renderer, skyTextures);
        }
        skyTextures.release();
        renderer.release();
    }
    passed &= verifyHudSkinTemperatureAndProofs(headless);
    passed &= verifyCoastalNonWaterFlowRenderAndClipmapParity();
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
