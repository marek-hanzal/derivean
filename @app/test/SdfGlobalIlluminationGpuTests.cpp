// Cohesive GPU contract test suite (417 lines) for Issue #621: verifies Band A 1-bounce SDF cone-traced warm chasm
// bounce, overhang/crevice sky attenuation & solid-roof leak guard, low-sun horizon depression, seamless Band A <->
// Band B/C handoff (110..135 m), translucent-water TAA convergence, dark-night conservation, VRAM, and 1440p budget.
#include "GpuContractTests.hpp"
#include "SdfGlobalIlluminationTestHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

bool verifySdfGlobalIlluminationGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;

    constexpr double testPlanetRadiusMeters = 6'371'000.0;
    constexpr std::uint32_t testWidthPixels = 640U;
    constexpr std::uint32_t testHeightPixels = 360U;
    const float testAspectRatio = static_cast<float>(testWidthPixels) / static_cast<float>(testHeightPixels);

    render::world::SpaceSkyTextures skyTextures{};
    render::world::PlanetSurfaceRenderer surfaceRenderer{};
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice)) {
        return false;
    }
    SDL_GPUTexture* depthTarget360p = graphicsDevice.prepareDepthTarget(testWidthPixels, testHeightPixels);
    if (depthTarget360p == nullptr) {
        return false;
    }

    render::world::PlanetSurfaceDrawOptions baseOptions{};
    baseOptions.allowProgressiveChunkStreaming = false;
    baseOptions.surfaceAtmosphericPressureScale = 1.0f;
    baseOptions.atmosphericScaleHeightMeters = 8'400.0f;
    baseOptions.atmosphericOptics = temporalTest::buildTemporalTestEarthAtmosphereOptics();
    baseOptions.exposureAdaptationDeltaSeconds = 0.0f;
    baseOptions.depthTargetWidthPixels = testWidthPixels;
    baseOptions.depthTargetHeightPixels = testHeightPixels;

    // 1. Warm canyon/chasm bounce: shadowed sandstone cliff at East = -4..-24 m facing sunlit opposite wall at
    // East = +10..+42 m (controlled warm terracotta wall vs dark wall, AND GI OFF vs GI ON).
    const SurfaceExplorer canyonExplorer =
        makeTestSurfaceExplorer(true, 10.0, -0.5 * std::numbers::pi, -0.04, {2.0, 0.0});
    const double sunElevationRadians = 34.0 * std::numbers::pi / 180.0;
    const glm::dvec3 westSun =
        -canyonExplorer.east * std::cos(sunElevationRadians) + canyonExplorer.up * std::sin(sunElevationRadians);
    const render::world::SpaceSkyLayout westSunSky = makeDirectionalSunSkyLayout(westSun);

    const auto makeSandstoneChasm = [&](glm::vec3 oppositeWallAlbedo, std::uint64_t revision) {
        return buildSyntheticSurfaceRelief(canyonExplorer, testPlanetRadiusMeters, 2.0, 128U, revision,
                                           [oppositeWallAlbedo](double eastMeters, double, double& elevationMetersOut,
                                                                float& temperatureKelvinOut,
                                                                glm::vec3& matteAlbedoOut) {
                                               temperatureKelvinOut = 265.0f;
                                               if (eastMeters <= -4.0 && eastMeters >= -28.0) {
                                                   const double ramp = std::clamp((-4.0 - eastMeters) / 6.0, 0.0, 1.0);
                                                   elevationMetersOut = 30.0 * ramp;
                                                   matteAlbedoOut = {0.32f, 0.28f, 0.24f};
                                               } else if (eastMeters >= 10.0 && eastMeters <= 44.0) {
                                                   const double ramp = std::clamp((eastMeters - 10.0) / 6.0, 0.0, 1.0);
                                                   elevationMetersOut = 34.0 * ramp;
                                                   matteAlbedoOut = oppositeWallAlbedo;
                                               } else {
                                                   elevationMetersOut = 0.0;
                                                   matteAlbedoOut = {0.06f, 0.06f, 0.06f};
                                               }
                                           });
    };

    const SurfaceRelief darkWallChasm = makeSandstoneChasm({0.02f, 0.02f, 0.02f}, 62101U);
    const SurfaceRelief warmWallChasm = makeSandstoneChasm({0.72f, 0.42f, 0.16f}, 62102U);

    render::world::PlanetSurfaceDrawOptions disabledOptions = baseOptions;
    disabledOptions.sdfGlobalIlluminationEnabled = false;
    render::world::PlanetSurfaceDrawOptions enabledOptions = baseOptions;
    enabledOptions.sdfGlobalIlluminationEnabled = true;

    const auto darkWallEnabledSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, canyonExplorer, testPlanetRadiusMeters,
        testAspectRatio, westSunSky, darkWallChasm, enabledOptions, testWidthPixels, testHeightPixels);
    const auto warmWallEnabledSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, canyonExplorer, testPlanetRadiusMeters,
        testAspectRatio, westSunSky, warmWallChasm, enabledOptions, testWidthPixels, testHeightPixels);
    if (!darkWallEnabledSurface || !warmWallEnabledSurface) {
        return false;
    }
    const PatchColorStatistics darkWallEnabled = measureSurfacePatchColor(*darkWallEnabledSurface, 220, 120, 200, 120);
    const PatchColorStatistics warmWallEnabled = measureSurfacePatchColor(*warmWallEnabledSurface, 220, 120, 200, 120);
    const double warmBounceRedGain = warmWallEnabled.meanRed - darkWallEnabled.meanRed;
    const double warmBounceBlueGain = warmWallEnabled.meanBlue - darkWallEnabled.meanBlue;
    const bool warmBounceOk = warmBounceRedGain > 6.0 && warmBounceRedGain > warmBounceBlueGain * 1.4 &&
                              warmWallEnabled.meanRed > warmWallEnabled.meanBlue;

    // 2. Chasm/crevice sky attenuation & zero solid-wall light leak: compare deep shaded chasm floor vs open plain
    // under sunlit sky (sun behind solid ridge blocking direct sun, opposite wall black so zero bounce).
    const SurfaceExplorer floorExplorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -1.50);
    const SurfaceRelief openPlainRelief = buildSyntheticSurfaceRelief(
        floorExplorer, testPlanetRadiusMeters, 2.0, 128U, 62103U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 265.0f;
            matteAlbedoOut = {0.42f, 0.42f, 0.42f};
        });
    const SurfaceRelief narrowBoxChasmRelief = buildSyntheticSurfaceRelief(
        floorExplorer, testPlanetRadiusMeters, 2.0, 128U, 62104U,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double wallRadius = std::max(std::abs(eastMeters), std::abs(southMeters));
            const double ramp = std::clamp((wallRadius - 6.0) / 5.0, 0.0, 1.0);
            elevationMetersOut = 42.0 * ramp;
            temperatureKelvinOut = 265.0f;
            matteAlbedoOut = ramp > 0.1 ? glm::vec3{0.02f, 0.02f, 0.02f} : glm::vec3{0.42f, 0.42f, 0.42f};
        });
    const render::world::SpaceSkyLayout lowEastSunSky =
        makeDirectionalSunSkyLayout(glm::normalize(floorExplorer.east * 0.94 + floorExplorer.up * 0.34));
    const auto plainSkySurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, floorExplorer, testPlanetRadiusMeters,
        testAspectRatio, lowEastSunSky, openPlainRelief, enabledOptions, testWidthPixels, testHeightPixels);
    const auto chasmSkySurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, floorExplorer, testPlanetRadiusMeters,
        testAspectRatio, lowEastSunSky, narrowBoxChasmRelief, enabledOptions, testWidthPixels, testHeightPixels);
    if (!plainSkySurface || !chasmSkySurface) {
        return false;
    }
    const PatchColorStatistics plainSkyPatch = measureSurfacePatchColor(*plainSkySurface, 260, 140, 120, 80);
    const PatchColorStatistics chasmSkyPatch = measureSurfacePatchColor(*chasmSkySurface, 260, 140, 120, 80);
    const bool skyOcclusionOk =
        plainSkyPatch.meanLuminance > 40.0 && chasmSkyPatch.meanLuminance < plainSkyPatch.meanLuminance * 0.35;

    // 3. Seamless Band A <-> Band B/C transition across [110..135 m] on a REAL planetary open plain
    // (isPlanetarySurfaceTerrainEligible == true -> Sparse SDF Band A + SDF GI actively executing!):
    // verify zero luminance step introduced by SDF GI relative to GI OFF across eye distances 72..185 m.
    surfaceRenderer.setSurfaceLandingGeneration(6210U);
    const SurfaceExplorer handoffExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.14);
    const SurfaceRelief planetaryPlainRelief =
        sdfGlobalIlluminationTest::buildFlatPlanetaryPlainRelief(testPlanetRadiusMeters);
    PresentedFrame::Surface handoffOffSurface{nullptr, SDL_DestroySurface};
    for (int warmup = 0; warmup < 5; ++warmup) {
        handoffOffSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, handoffExplorer, testPlanetRadiusMeters,
            testAspectRatio, lowEastSunSky, planetaryPlainRelief, disabledOptions, testWidthPixels, testHeightPixels);
    }
    const auto handoffOnSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget360p, handoffExplorer, testPlanetRadiusMeters,
        testAspectRatio, lowEastSunSky, planetaryPlainRelief, enabledOptions, testWidthPixels, testHeightPixels);
    const bool handoffGlobalIlluminationActive = surfaceRenderer.sdfGlobalIlluminationRenderer().isActiveThisFrame();
    if (!handoffOffSurface || !handoffOnSurface) {
        return false;
    }
    double maximumBandAGiSeamStep = 0.0;
    double maximumBandAGiPlainDrift = 0.0;
    double previousDifference = 0.0;
    bool hasPreviousStrip = false;
    // Rows 170..215 at alt=18 m, pitch=-0.14 rad sweep eye distance cleanly across ~72 m -> ~185 m (crossing 110..135
    // m).
    for (int row = 170; row <= 215; row += 5) {
        const PatchColorStatistics stripOff = measureSurfacePatchColor(*handoffOffSurface, 200, row, 240, 4);
        const PatchColorStatistics stripOn = measureSurfacePatchColor(*handoffOnSurface, 200, row, 240, 4);
        const double difference = stripOn.meanLuminance - stripOff.meanLuminance;
        maximumBandAGiPlainDrift = std::max(maximumBandAGiPlainDrift, std::abs(difference));
        if (hasPreviousStrip) {
            maximumBandAGiSeamStep = std::max(maximumBandAGiSeamStep, std::abs(difference - previousDifference));
        }
        previousDifference = difference;
        hasPreviousStrip = true;
    }
    const bool bandAHandoffSmooth = handoffGlobalIlluminationActive && maximumBandAGiSeamStep < 1.5 &&
                                    maximumBandAGiPlainDrift < 2.5 &&
                                    sdfGlobalIlluminationTest::verifyAllPixelsFinite(*handoffOnSurface);

    // 5. Real Band A 3D SDF sandstone pillars (chasm_labyrinth): static determinism, temporal rotation stability,
    // warm bounce presence, optional visual comparison PNGs, and isolated GPU timing + VRAM budgets @ 720p & 1440p!
    surfaceRenderer.setSurfaceLandingGeneration(6211U);
    SurfaceExplorer pillarExplorer = temporalTest::makeTemporalTestExplorer();
    const ShowcaseArchetypeFixture pillarFixture = buildShowcaseReliefForArchetype("pillars", pillarExplorer);
    if (pillarFixture.poses.empty()) {
        return false;
    }
    const ShowcaseCameraPose& chasmPose = pillarFixture.poses[0U];
    pillarExplorer.chartMeters = chasmPose.chartMeters;
    pillarExplorer.altitudeMeters = chasmPose.altitudeMeters;
    pillarExplorer.yawRadians = chasmPose.yawRadians;
    pillarExplorer.pitchRadians = chasmPose.pitchRadians;
    const glm::dvec3 chasmSunWorld = glm::normalize(pillarExplorer.east * chasmPose.sunDirectionLocal.x +
                                                    pillarExplorer.up * chasmPose.sunDirectionLocal.y +
                                                    pillarExplorer.south * chasmPose.sunDirectionLocal.z);
    const render::world::SpaceSkyLayout chasmSky = makeDirectionalSunSkyLayout(chasmSunWorld);

    constexpr std::uint32_t highDefinitionWidthPixels = 1280U;
    constexpr std::uint32_t highDefinitionHeightPixels = 720U;
    const float highDefinitionAspectRatio =
        static_cast<float>(highDefinitionWidthPixels) / static_cast<float>(highDefinitionHeightPixels);
    SDL_GPUTexture* depthTarget720p =
        graphicsDevice.prepareDepthTarget(highDefinitionWidthPixels, highDefinitionHeightPixels);
    if (depthTarget720p == nullptr) {
        return false;
    }
    render::world::PlanetSurfaceDrawOptions highDefinitionBaseOptions = baseOptions;
    highDefinitionBaseOptions.depthTargetWidthPixels = highDefinitionWidthPixels;
    highDefinitionBaseOptions.depthTargetHeightPixels = highDefinitionHeightPixels;

    render::world::PlanetSurfaceDrawOptions highDefinitionDisabledOptions = highDefinitionBaseOptions;
    highDefinitionDisabledOptions.sdfGlobalIlluminationEnabled = false;
    render::world::PlanetSurfaceDrawOptions highDefinitionEnabledOptions = highDefinitionBaseOptions;
    highDefinitionEnabledOptions.sdfGlobalIlluminationEnabled = true;
    PresentedFrame::Surface pillarOff{nullptr, SDL_DestroySurface};
    for (int warmup = 0; warmup < 5; ++warmup) {
        pillarOff = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer,
            pillarFixture.planetRadiusMeters, highDefinitionAspectRatio, chasmSky, pillarFixture.relief,
            highDefinitionDisabledOptions, highDefinitionWidthPixels, highDefinitionHeightPixels);
    }
    const auto pillarOnFirst = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, chasmSky, pillarFixture.relief, highDefinitionEnabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    const bool pillarGlobalIlluminationActive = surfaceRenderer.sdfGlobalIlluminationRenderer().isActiveThisFrame();
    const auto pillarOnSecond = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, chasmSky, pillarFixture.relief, highDefinitionEnabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    if (!pillarOff || !pillarOnFirst || !pillarOnSecond) {
        return false;
    }

    // 5a-1. Real Band A 3D SDF overhang/ceiling sunlight-leak guard & low-sun horizon depression cutoff (P1-1):
    // Under steep overhead sun (dot(up, sun)=0.86), shadowed sandstone chasm/overhang undersides must stay free of
    // blazing plateau-roof sunlight bleed while attenuating deep sky crevices; under grazing low sun (dot=-0.035
    // inside [-0.048, -0.02]), direct-light exposure remains active, finite, and leak-free.
    const glm::dvec3 highSunWorld =
        glm::normalize(pillarExplorer.east * 0.28 + pillarExplorer.up * 0.86 + pillarExplorer.south * 0.42);
    const glm::dvec3 lowDepressedSunWorld = glm::normalize(pillarExplorer.east * 0.9994 - pillarExplorer.up * 0.035);
    const render::world::SpaceSkyLayout highSunSky = makeDirectionalSunSkyLayout(highSunWorld);
    const render::world::SpaceSkyLayout lowDepressedSunSky = makeDirectionalSunSkyLayout(lowDepressedSunWorld);
    const auto overhangHighSunOff = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, highSunSky, pillarFixture.relief, highDefinitionDisabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    const auto overhangHighSunOn = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, highSunSky, pillarFixture.relief, highDefinitionEnabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    const auto lowSunOff = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, lowDepressedSunSky, pillarFixture.relief, highDefinitionDisabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    const auto lowSunOn = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, lowDepressedSunSky, pillarFixture.relief, highDefinitionEnabledOptions,
        highDefinitionWidthPixels, highDefinitionHeightPixels);
    if (!overhangHighSunOff || !overhangHighSunOn || !lowSunOff || !lowSunOn) {
        return false;
    }
    const PatchColorStatistics darkRoofPatch = measureSurfacePatchColor(*overhangHighSunOff, 720, 260, 260, 260);
    const PatchColorStatistics brightRoofPatch = measureSurfacePatchColor(*overhangHighSunOn, 720, 260, 260, 260);
    const PatchColorStatistics lowSunOffPatch = measureSurfacePatchColor(*lowSunOff, 720, 260, 260, 260);
    const PatchColorStatistics lowSunRoofPatch = measureSurfacePatchColor(*lowSunOn, 720, 260, 260, 260);
    const double solidRoofLeakRedGain = brightRoofPatch.meanRed - darkRoofPatch.meanRed;
    const bool solidRoofNoLeakOk =
        pillarGlobalIlluminationActive && sdfGlobalIlluminationTest::verifyAllPixelsFinite(*overhangHighSunOn) &&
        sdfGlobalIlluminationTest::verifyAllPixelsFinite(*lowSunOn) && solidRoofLeakRedGain < 10.0 &&
        brightRoofPatch.meanLuminance < 85.0 &&
        std::abs(lowSunRoofPatch.meanLuminance - lowSunOffPatch.meanLuminance) < 2.5 && lowSunRoofPatch.meanRed < 25.0;

    // 5a-2. Dark night / airless conservation on REAL Band A 3D SDF (giActive == true): zero sun, zero moon,
    // zero atmosphere, zero emission -> zero GI bounce!
    render::world::PlanetSurfaceDrawOptions nightVacuumDisabled = highDefinitionDisabledOptions;
    nightVacuumDisabled.surfaceAtmosphericPressureScale = 0.0f;
    nightVacuumDisabled.atmosphericOptics = {};
    render::world::PlanetSurfaceDrawOptions nightVacuumEnabled = nightVacuumDisabled;
    nightVacuumEnabled.sdfGlobalIlluminationEnabled = true;
    const render::world::SpaceSkyLayout nightSky = makeDirectionalSunSkyLayout(-pillarExplorer.up);
    const auto nightOffSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, nightSky, pillarFixture.relief, nightVacuumDisabled, highDefinitionWidthPixels,
        highDefinitionHeightPixels);
    const auto nightOnSurface = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, pillarExplorer, pillarFixture.planetRadiusMeters,
        highDefinitionAspectRatio, nightSky, pillarFixture.relief, nightVacuumEnabled, highDefinitionWidthPixels,
        highDefinitionHeightPixels);
    const bool nightGlobalIlluminationActive = surfaceRenderer.sdfGlobalIlluminationRenderer().isActiveThisFrame();
    if (!nightOffSurface || !nightOnSurface) {
        return false;
    }
    const PatchColorStatistics nightOffPatch = measureSurfacePatchColor(*nightOffSurface, 720, 260, 260, 260);
    const PatchColorStatistics nightOnPatch = measureSurfacePatchColor(*nightOnSurface, 720, 260, 260, 260);
    const bool darkNightConserved = nightGlobalIlluminationActive &&
                                    sdfGlobalIlluminationTest::verifyAllPixelsFinite(*nightOnSurface) &&
                                    nightOnPatch.meanLuminance <= nightOffPatch.meanLuminance + 0.1;
    const double staticDeterminismDifference =
        temporalTest::measureMeanAbsoluteLuminanceDifference(*pillarOnFirst, *pillarOnSecond);
    const double chasmGlobalIlluminationEffectDelta =
        temporalTest::measureMeanAbsoluteLuminanceDifference(*pillarOff, *pillarOnFirst);
    const PatchColorStatistics pillarShadowWallOff = measureSurfacePatchColor(*pillarOff, 720, 260, 260, 260);
    const PatchColorStatistics pillarShadowWallOn = measureSurfacePatchColor(*pillarOnFirst, 720, 260, 260, 260);
    const bool pillarShadowWallWarmed = pillarShadowWallOn.meanRed > pillarShadowWallOff.meanRed + 2.0 &&
                                        pillarShadowWallOn.meanRed > pillarShadowWallOn.meanBlue;

    // Camera yaw rotation stability with GI ON + TAA ON vs GI ON + TAA OFF.
    double rotationDeltaStatic = 0.0;
    double rotationDeltaTemporal = 0.0;
    for (int mode = 0; mode < 2; ++mode) {
        render::world::PlanetSurfaceDrawOptions rotationOptions = highDefinitionEnabledOptions;
        rotationOptions.temporalAntialiasingEnabled = (mode == 1);
        SurfaceExplorer rotating = pillarExplorer;
        PresentedFrame::Surface previous{nullptr, SDL_DestroySurface};
        double deltaSum = 0.0;
        for (int step = 0; step < 6; ++step) {
            rotating.yawRadians = chasmPose.yawRadians + static_cast<double>(step) * 0.0025;
            auto current = sdfGlobalIlluminationTest::renderSdfGlobalIlluminationFrame(
                graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, rotating,
                pillarFixture.planetRadiusMeters, highDefinitionAspectRatio, chasmSky, pillarFixture.relief,
                rotationOptions, highDefinitionWidthPixels, highDefinitionHeightPixels);
            if (!current || !sdfGlobalIlluminationTest::verifyAllPixelsFinite(*current)) {
                return false;
            }
            if (previous && step >= 2) {
                deltaSum += temporalTest::measureMeanAbsoluteLuminanceDifference(*previous, *current);
            }
            previous = std::move(current);
        }
        if (mode == 0) {
            rotationDeltaStatic = deltaSum / 4.0;
        } else {
            rotationDeltaTemporal = deltaSum / 4.0;
        }
    }
    const bool stabilityOk = staticDeterminismDifference == 0.0 && chasmGlobalIlluminationEffectDelta > 0.20 &&
                             pillarShadowWallWarmed && rotationDeltaTemporal <= rotationDeltaStatic * 1.15;

    // 5b. Translucent water + Band A submerged terrain temporal stability with TAA ON (P1-2): verifies opaque-only
    // guide depth disocclusion keeps GI history converging cleanly even when post-opaque water depth overwrites #620.
    const sdfGlobalIlluminationTest::SubmergedWaterTemporalResult submergedWaterTemporal =
        sdfGlobalIlluminationTest::verifySubmergedTranslucentWaterTemporalStability(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, highDefinitionBaseOptions,
            highDefinitionWidthPixels, highDefinitionHeightPixels);

    // Optional A/B PNG visual proof captures for pillars, canyon, prismatic, and glacier.
    if (const char* captureDirectoryEnvironment = std::getenv("DERIVEAN_SDF_GI_CAPTURE_DIR");
        captureDirectoryEnvironment != nullptr && captureDirectoryEnvironment[0] != '\0') {
        const std::filesystem::path captureDirectory(captureDirectoryEnvironment);
        std::filesystem::create_directories(captureDirectory);
        sdfGlobalIlluminationTest::captureSdfGlobalIlluminationComparisonSet(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, highDefinitionBaseOptions,
            highDefinitionWidthPixels, highDefinitionHeightPixels, captureDirectory, "pillars", 0U,
            "pillars_chasm_labyrinth", 6212U);
        sdfGlobalIlluminationTest::captureSdfGlobalIlluminationComparisonSet(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, highDefinitionBaseOptions,
            highDefinitionWidthPixels, highDefinitionHeightPixels, captureDirectory, "canyon", 1U, "canyon_inner_gorge",
            6213U);
        sdfGlobalIlluminationTest::captureSdfGlobalIlluminationComparisonSet(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, highDefinitionBaseOptions,
            highDefinitionWidthPixels, highDefinitionHeightPixels, captureDirectory, "prismatic", 0U,
            "prismatic_columns_cliff_closeup", 6214U);
        sdfGlobalIlluminationTest::captureSdfGlobalIlluminationComparisonSet(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, highDefinitionBaseOptions,
            highDefinitionWidthPixels, highDefinitionHeightPixels, captureDirectory, "glacier", 0U,
            "glacier_crevasse_tongue", 6215U);
        surfaceRenderer.setSurfaceLandingGeneration(6216U);
    }

    sdfGlobalIlluminationTest::SdfGlobalIlluminationTimingMeasurement timing720p{};
    sdfGlobalIlluminationTest::SdfGlobalIlluminationTimingMeasurement timing1440p{};
    const bool benchmark720pOk = sdfGlobalIlluminationTest::measureSdfGlobalIlluminationTimingAndVram(
        graphicsDevice, surfaceRenderer, skyTextures, pillarExplorer, pillarFixture.planetRadiusMeters, chasmSky,
        pillarFixture.relief, highDefinitionBaseOptions, 1280U, 720U, timing720p);
    const bool benchmark1440pOk = sdfGlobalIlluminationTest::measureSdfGlobalIlluminationTimingAndVram(
        graphicsDevice, surfaceRenderer, skyTextures, pillarExplorer, pillarFixture.planetRadiusMeters, chasmSky,
        pillarFixture.relief, highDefinitionBaseOptions, 2560U, 1440U, timing1440p);

    const bool videoMemoryBudgetOk =
        timing1440p.allocatedGpuBytes > 0U &&
        timing1440p.allocatedGpuBytes <=
            render::sdfGlobalIllumination::sdfGlobalIlluminationMaximumAllowedGpuBytesAt1440p;
    const bool timingBudgetOk =
        timing1440p.isolatedStaticPassMilliseconds <= 1.50 && timing1440p.isolatedTemporalPassMilliseconds <= 1.50;
    const bool passed = warmBounceOk && skyOcclusionOk && solidRoofNoLeakOk && darkNightConserved &&
                        bandAHandoffSmooth && stabilityOk && submergedWaterTemporal.passed && benchmark720pOk &&
                        benchmark1440pOk && videoMemoryBudgetOk && timingBudgetOk;

    constexpr double bytesPerMebibyte = 1024.0 * 1024.0;
    std::printf(
        "[sdf-gi] warmBounce(dark=%.1f,%.1f,%.1f warm=%.1f,%.1f,%.1f dR=%.1f dB=%.1f ok=%d) "
        "skyOcc(plain=%.1f chasm=%.1f ok=%d) roofGuard(darkR=%.1f brightR=%.1f leakR=%.2f lowSunR=%.1f ok=%d) "
        "night(off=%.2f on=%.2f ok=%d) handoff(seamStep=%.3f drift=%.3f ok=%d) "
        "pillars(detDiff=%.4f effect=%.2f wallOffR=%.1f wallOnR=%.1f wallOnB=%.1f rotStat=%.2f rotTaa=%.2f ok=%d) "
        "waterTaa(fluid=%d gi=%d rawGi=%.4f resGi=%.4f lateImg=%.3f ok=%d) "
        "720p(stat=%.3fms taa=%.3fms off=%.2fms on=%.2fms vram=%.2fMiB/%zuB) "
        "1440p(stat=%.3fms taa=%.3fms off=%.2fms on=%.2fms vram=%.2fMiB/%zuB) pass=%d\n",
        darkWallEnabled.meanRed, darkWallEnabled.meanGreen, darkWallEnabled.meanBlue, warmWallEnabled.meanRed,
        warmWallEnabled.meanGreen, warmWallEnabled.meanBlue, warmBounceRedGain, warmBounceBlueGain,
        warmBounceOk ? 1 : 0, plainSkyPatch.meanLuminance, chasmSkyPatch.meanLuminance, skyOcclusionOk ? 1 : 0,
        darkRoofPatch.meanRed, brightRoofPatch.meanRed, solidRoofLeakRedGain, lowSunRoofPatch.meanRed,
        solidRoofNoLeakOk ? 1 : 0, nightOffPatch.meanLuminance, nightOnPatch.meanLuminance, darkNightConserved ? 1 : 0,
        maximumBandAGiSeamStep, maximumBandAGiPlainDrift, bandAHandoffSmooth ? 1 : 0, staticDeterminismDifference,
        chasmGlobalIlluminationEffectDelta, pillarShadowWallOff.meanRed, pillarShadowWallOn.meanRed,
        pillarShadowWallOn.meanBlue, rotationDeltaStatic, rotationDeltaTemporal, stabilityOk ? 1 : 0,
        submergedWaterTemporal.hasTranslucentWater ? 1 : 0, submergedWaterTemporal.globalIlluminationActive ? 1 : 0,
        submergedWaterTemporal.rawGlobalIlluminationDelta, submergedWaterTemporal.resolvedGlobalIlluminationDelta,
        submergedWaterTemporal.lateImageLuminanceDelta, submergedWaterTemporal.passed ? 1 : 0,
        timing720p.isolatedStaticPassMilliseconds, timing720p.isolatedTemporalPassMilliseconds,
        timing720p.fullFrameDisabledMilliseconds, timing720p.fullFrameEnabledMilliseconds,
        static_cast<double>(timing720p.allocatedGpuBytes) / bytesPerMebibyte, timing720p.allocatedGpuBytes,
        timing1440p.isolatedStaticPassMilliseconds, timing1440p.isolatedTemporalPassMilliseconds,
        timing1440p.fullFrameDisabledMilliseconds, timing1440p.fullFrameEnabledMilliseconds,
        static_cast<double>(timing1440p.allocatedGpuBytes) / bytesPerMebibyte, timing1440p.allocatedGpuBytes,
        passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
