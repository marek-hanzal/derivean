// Cohesive volumetric plume GPU and static-chunk magma crust parity tests (383 lines): verifies zero-leakage idle
// invariance, incandescent impact plasma, sunlit rockfall dust, inside-box right-handed fissure plume rendering,
// cold dry fissure zero-radiance emission, depth occlusion, GPU budget, and static-chunk magma crust seed/dry gating.
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceExplorer;

constexpr double plumeTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] PresentedFrame::Surface renderSurfaceWithPlumes(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const SurfaceExplorer& explorer, const SurfaceRelief& relief,
    const render::world::SpaceSkyLayout& skyLayout, bool daylightEnabled,
    std::span<const VolumetricPlumeInstance> plumes) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = daylightEnabled;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.volumetricPlumes = plumes;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(320U, 200U);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    auto image = readGpuImage(graphicsDevice, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       stream, plumeTestPlanetRadiusMeters, 320.0f / 200.0f, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] std::size_t countDifferingPixels(const SDL_Surface& first, const SDL_Surface& second) noexcept {
    if (first.w != second.w || first.h != second.h) {
        return static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
    }
    std::size_t differingCount = 0U;
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w * 3; column += 3) {
            differingCount += (firstRow[column] != secondRow[column] || firstRow[column + 1] != secondRow[column + 1] ||
                               firstRow[column + 2] != secondRow[column + 2])
                                  ? 1U
                                  : 0U;
        }
    }
    return differingCount;
}

[[nodiscard]] VolumetricPlumeInstance makeTestPlume(const SurfaceExplorer& explorer, double eastOffsetMeters,
                                                    VolumetricPlumeKind plumeKind, float elapsedAgeSeconds,
                                                    float totalLifetimeSeconds, float radiusMeters, float heightMeters,
                                                    float peakTemperatureKelvin, glm::vec3 albedoRgb) noexcept {
    const glm::dvec3 unit =
        glm::normalize(explorer.up + explorer.east * (eastOffsetMeters / plumeTestPlanetRadiusMeters));
    return {unit * plumeTestPlanetRadiusMeters,
            unit,
            explorer.east,
            explorer.south,
            plumeKind,
            elapsedAgeSeconds,
            totalLifetimeSeconds,
            radiusMeters,
            heightMeters,
            peakTemperatureKelvin,
            9.81f,
            0.0f,
            1.0f,
            0.0f,
            albedoRgb,
            12345U};
}

[[nodiscard]] double measureMeanFrameMilliseconds(render::device::GraphicsDevice& graphicsDevice,
                                                  render::world::PlanetSurfaceRenderer& renderer,
                                                  const render::world::SpaceSkyTextures& skyTextures,
                                                  SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                                                  const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                                  const render::world::SpaceSkyLayout& skyLayout,
                                                  std::span<const VolumetricPlumeInstance> plumes, int iterations) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = true;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.volumetricPlumes = plumes;
    const auto submitOne = [&](bool waitFence) {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const bool drawn = renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                         plumeTestPlanetRadiusMeters, 640.0f / 360.0f, skyLayout, &relief, options);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.finishSubmission(false);
        } else if (waitFence) {
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
            renderer.finishSubmission(fence != nullptr);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            }
        } else {
            renderer.finishSubmission(SDL_SubmitGPUCommandBuffer(commands));
        }
    };
    for (int warmup = 0; warmup < 6; ++warmup) {
        submitOne(warmup == 5);
    }
    const auto start = std::chrono::steady_clock::now();
    for (int iteration = 0; iteration < iterations; ++iteration) {
        submitOne(iteration + 1 == iterations);
    }
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() /
           static_cast<double>(std::max(iterations, 1));
}

} // namespace

bool verifyVolumetricPlumeGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[volumetric-plume-gpu] Failed to initialize GPU renderer or sky textures.\n");
        return false;
    }

    const SurfaceExplorer explorer = makeTestSurfaceExplorer(true, 10.0, 0.5 * std::numbers::pi, -0.08);
    const auto buildTestRelief = [&](std::uint64_t revision, bool withWall) {
        return buildSyntheticSurfaceRelief(explorer, plumeTestPlanetRadiusMeters, 2.0, 128U, revision,
                                           [withWall](double eastMeters, double, double& elevationMetersOut,
                                                      float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                               elevationMetersOut =
                                                   (withWall && eastMeters >= 14.0 && eastMeters <= 24.0) ? 28.0 : 0.0;
                                               temperatureKelvinOut = 275.0f;
                                               matteAlbedoOut = {0.16f, 0.15f, 0.14f};
                                           });
    };
    const SurfaceRelief flatRelief = buildTestRelief(501U, false);
    const SurfaceRelief wallRelief = buildTestRelief(502U, true);
    const auto sunlitSky = makeDirectionalSunSkyLayout(glm::normalize(explorer.up * 0.7 + explorer.south * 0.6));

    const auto render = [&](const SurfaceRelief& relief, bool daylight,
                            std::span<const VolumetricPlumeInstance> plumes) {
        return renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitSky, daylight,
                                       plumes);
    };

    // 1. Idle zero-leakage invariance: empty list & expired plume must be bit-exact with baseline.
    const auto idleBaseline = render(flatRelief, true, {});
    const auto idleRepeat = render(flatRelief, true, {});
    const VolumetricPlumeInstance expiredPlume =
        makeTestPlume(explorer, 38.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 9.5f, 4.0f, 12.0f, 26.0f, 2600.0f,
                      {0.26f, 0.24f, 0.22f});
    const auto expiredFrame = render(flatRelief, true, std::span{&expiredPlume, 1U});
    if (!idleBaseline || !idleRepeat || !expiredFrame) {
        return false;
    }
    const std::size_t idleRepeatDiff = countDifferingPixels(*idleBaseline, *idleRepeat);
    const std::size_t expiredDiff = countDifferingPixels(*idleBaseline, *expiredFrame);

    // 2. Active incandescent impact plasma + dust curtain & sunlit rockfall dust cloud.
    const VolumetricPlumeInstance plasmaPlume =
        makeTestPlume(explorer, 38.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.22f, 4.2f, 12.0f, 26.0f, 2800.0f,
                      {0.28f, 0.25f, 0.22f});
    const auto nightIdle = render(flatRelief, false, {});
    const auto nightPlasma = render(flatRelief, false, std::span{&plasmaPlume, 1U});
    const VolumetricPlumeInstance dustPlume = makeTestPlume(explorer, 34.0, VolumetricPlumeKind::RockfallDustCloud,
                                                            1.0f, 5.0f, 11.0f, 18.0f, 275.0f, {0.42f, 0.39f, 0.35f});
    const auto dayDust = render(flatRelief, true, std::span{&dustPlume, 1U});
    if (!nightIdle || !nightPlasma || !dayDust) {
        return false;
    }
    const auto nightIdleCenter = measureSurfacePatchColor(*nightIdle, 110, 60, 100, 90);
    const auto nightPlasmaCenter = measureSurfacePatchColor(*nightPlasma, 110, 60, 100, 90);
    const auto dayIdleCenter = measureSurfacePatchColor(*idleBaseline, 110, 60, 100, 90);
    const auto dayDustCenter = measureSurfacePatchColor(*dayDust, 110, 60, 100, 90);

    // 3. Soft D32_FLOAT depth-clip occlusion behind a +28 m intervening rock ridge.
    const VolumetricPlumeInstance occludedPlume =
        makeTestPlume(explorer, 46.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.22f, 4.2f, 10.0f, 18.0f, 2800.0f,
                      {0.28f, 0.25f, 0.22f});
    const auto wallIdle = render(wallRelief, false, {});
    const auto wallOccluded = render(wallRelief, false, std::span{&occludedPlume, 1U});
    if (!wallIdle || !wallOccluded) {
        return false;
    }
    const auto wallIdleCore = measureSurfacePatchColor(*wallIdle, 130, 85, 60, 60);
    const auto wallOccludedCore = measureSurfacePatchColor(*wallOccluded, 130, 85, 60, 60);

    // 3b. Inside-box camera render test for buildFissureVolumetricPlumeInstance (right-handed basis under
    // SDL_GPU_CULLMODE_FRONT) + cold dry fissure zero-thermal-radiance test at night.
    const SurfaceExplorer insideBoxExplorer = makeTestSurfaceExplorer(true, 1.8, 0.5 * std::numbers::pi, -0.06);
    const glm::dvec3 fissureCenterUnit =
        glm::normalize(insideBoxExplorer.up + insideBoxExplorer.east * (4.0 / plumeTestPlanetRadiusMeters));
    AuthoritativeMeltAvailabilitySample hotFissureMelt{};
    hotFissureMelt.hasAuthoritativeShallowMelt = true;
    hotFissureMelt.meltTemperatureKelvin = 1'950.0;
    hotFissureMelt.availableMeltThicknessMeters = 1.0;
    const PersistentSeismicFissureEdit hotFissureEdit = buildBrittleSeismicFissureEdit(
        9901U, {1'000, 0.0}, fissureCenterUnit, insideBoxExplorer.east, plumeTestPlanetRadiusMeters, 6.4,
        LocalCrustalElasticProperties{}, hotFissureMelt);
    VolumetricPlumeInstance hotFissurePlume =
        buildFissureVolumetricPlumeInstance(hotFissureEdit, fissureCenterUnit * plumeTestPlanetRadiusMeters, 9.81, 0.0);
    hotFissurePlume.elapsedAgeSeconds = 1.2f;
    VolumetricPlumeInstance coldFissurePlume = hotFissurePlume;
    coldFissurePlume.emergentMeltGlowTemperatureKelvin = 0.0f;
    coldFissurePlume.peakTemperatureKelvin = 275.0f;

    const auto insideNightIdle = renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer,
                                                         flatRelief, sunlitSky, false, {});
    const auto insideNightHotFissure =
        renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer, flatRelief, sunlitSky, false,
                                std::span{&hotFissurePlume, 1U});
    const auto insideNightColdFissure =
        renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer, flatRelief, sunlitSky, false,
                                std::span{&coldFissurePlume, 1U});
    if (!insideNightIdle || !insideNightHotFissure || !insideNightColdFissure) {
        return false;
    }
    const auto insideIdlePatch = measureSurfacePatchColor(*insideNightIdle, 90, 75, 140, 85);
    const auto insideHotFissurePatch = measureSurfacePatchColor(*insideNightHotFissure, 90, 75, 140, 85);
    const auto insideColdFissurePatch = measureSurfacePatchColor(*insideNightColdFissure, 90, 75, 140, 85);
    const std::size_t insideHotDiffPixels = countDifferingPixels(*insideNightIdle, *insideNightHotFissure);
    const bool insideBoxFissureVisible =
        glm::dot(glm::cross(hotFissurePlume.localEastUnit, hotFissurePlume.localUpUnit),
                 hotFissurePlume.localSouthUnit) > 0.99 &&
        insideHotDiffPixels > 2'000U && insideHotFissurePatch.meanLuminance > insideIdlePatch.meanLuminance + 2.0 &&
        insideHotFissurePatch.meanLuminance > insideColdFissurePatch.meanLuminance + 2.0 &&
        insideHotFissurePatch.meanRed > insideHotFissurePatch.meanBlue;
    // Cold dry fissure with emergentMeltGlowTemperatureKelvin == 0 must emit zero thermal radiance (night luminance
    // cannot increase above ambient dark dust scattering).
    const bool coldNightFissureZeroGlow = insideColdFissurePatch.meanLuminance <= insideIdlePatch.meanLuminance + 1.0;

    // 3c. Static-chunk magma crust authoritative gating & persistent planetSeed parity (independent of
    // sourceRunIdentity).
    const auto crustGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, plumeTestPlanetRadiusMeters);
    bool staticChunkCrustParity = false;
    if (crustGrid && crustGrid->totalCellCount > 0U) {
        const std::size_t cellCount = crustGrid->totalCellCount;
        const std::vector<double> flatElevations(cellCount, 0.0);
        const std::vector<double> hotDryTemperatures(cellCount, 1'340.0);
        const std::vector<glm::vec3> rockAlbedos(cellCount, glm::vec3{0.22f, 0.20f, 0.18f});
        PlanetarySurfaceRelief dryPlanetary =
            buildPlanetarySurfaceRelief(crustGrid, plumeTestPlanetRadiusMeters, flatElevations, hotDryTemperatures,
                                        rockAlbedos, true, {}, {}, {}, false, 0U, {}, nullptr, nullptr, 1U, 7U, 42U);
        SurfaceRelief dryRelief{};
        dryRelief.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(dryPlanetary);
        const auto dryContext = render::world::makeChunkMagmaCrustContext(dryRelief, dryRelief.planetaryCells.get(),
                                                                          plumeTestPlanetRadiusMeters);
        SurfaceMaterialSample isolatedDrySample{};
        isolatedDrySample.surfaceTemperatureKelvin = 1'340.0f;
        isolatedDrySample.matteAlbedoRgb = {0.22f, 0.20f, 0.18f};
        double isolatedDryElevation = 12.5;
        const bool dryApplied = render::world::applyChunkMagmaCrustToPlanetarySample(
            dryContext, explorer.up, 0.25, isolatedDrySample, isolatedDryElevation);
        const bool isolatedDryUntouched = !dryApplied && isolatedDryElevation == 12.5 &&
                                          isolatedDrySample.surfaceTemperatureKelvin == 1'340.0f &&
                                          isolatedDrySample.matteAlbedoRgb == glm::vec3{0.22f, 0.20f, 0.18f};

        PlanetarySurfaceRelief moltenRunOne = dryPlanetary;
        moltenRunOne.cellSurfaceTemperaturesKelvin.assign(cellCount, 1'950.0f);
        moltenRunOne.cellMobileFluidDepthMeters.assign(cellCount, 20.0f);
        moltenRunOne.cellLiquidMassFractions.assign(cellCount, 0.90f);
        moltenRunOne.cellSolidusTemperaturesKelvin.assign(cellCount, 1'380.0f);
        moltenRunOne.cellLiquidusTemperaturesKelvin.assign(cellCount, 2'050.0f);
        moltenRunOne.cellMeltPercolationThresholds.assign(cellCount, 0.40f);
        moltenRunOne.cellHasNearbyMoltenFluid.assign(cellCount, 1U);
        refreshPlanetarySurfaceReliefBounds(moltenRunOne);

        PlanetarySurfaceRelief moltenRunTwo = moltenRunOne;
        moltenRunTwo.sourceRunIdentity = 999'999U;
        SurfaceRelief reliefRunOne{};
        reliefRunOne.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(moltenRunOne);
        SurfaceRelief reliefRunTwo{};
        reliefRunTwo.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(moltenRunTwo);
        const auto contextRunOne = render::world::makeChunkMagmaCrustContext(
            reliefRunOne, reliefRunOne.planetaryCells.get(), plumeTestPlanetRadiusMeters);
        const auto contextRunTwo = render::world::makeChunkMagmaCrustContext(
            reliefRunTwo, reliefRunTwo.planetaryCells.get(), plumeTestPlanetRadiusMeters);
        SurfaceMaterialSample moltenSampleOne{};
        moltenSampleOne.surfaceTemperatureKelvin = 1'950.0f;
        moltenSampleOne.matteAlbedoRgb = {0.22f, 0.20f, 0.18f};
        moltenSampleOne.mobileFluidDepthMeters = 20.0f;
        moltenSampleOne.liquidMassFraction = 0.90f;
        moltenSampleOne.solidusTemperatureKelvin = 1'380.0f;
        moltenSampleOne.liquidusTemperatureKelvin = 2'050.0f;
        moltenSampleOne.meltPercolationThreshold = 0.40f;
        moltenSampleOne.hasNearbyMoltenFluid = true;
        SurfaceMaterialSample moltenSampleTwo = moltenSampleOne;
        double moltenElevationOne = 0.0;
        double moltenElevationTwo = 0.0;
        const bool appliedOne = render::world::applyChunkMagmaCrustToPlanetarySample(
            contextRunOne, explorer.up, 0.25, moltenSampleOne, moltenElevationOne);
        const bool appliedTwo = render::world::applyChunkMagmaCrustToPlanetarySample(
            contextRunTwo, explorer.up, 0.25, moltenSampleTwo, moltenElevationTwo);
        staticChunkCrustParity = isolatedDryUntouched && appliedOne && appliedTwo &&
                                 contextRunOne.worldCrustSeed == contextRunTwo.worldCrustSeed &&
                                 moltenElevationOne == moltenElevationTwo &&
                                 moltenSampleOne.surfaceTemperatureKelvin == moltenSampleTwo.surfaceTemperatureKelvin &&
                                 moltenSampleOne.matteAlbedoRgb == moltenSampleTwo.matteAlbedoRgb;
    }

    // 4. Incremental GPU render budget for an active impact plume (< 0.5 ms target on warm shared target).
    const VolumetricPlumeInstance benchmarkPlume =
        makeTestPlume(explorer, 58.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.35f, 4.5f, 9.0f, 18.0f, 2400.0f,
                      {0.26f, 0.24f, 0.21f});
    const SDL_GPUTextureCreateInfo benchmarkColorInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = 640U,
        .height = 360U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* benchmarkColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &benchmarkColorInfo);
    SDL_GPUTexture* benchmarkDepth = graphicsDevice.prepareDepthTarget(640U, 360U);
    if (benchmarkColor == nullptr || benchmarkDepth == nullptr) {
        if (benchmarkColor != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkColor);
        }
        return false;
    }
    const auto measureBatch = [&](std::span<const VolumetricPlumeInstance> plumes) {
        return measureMeanFrameMilliseconds(graphicsDevice, renderer, skyTextures, benchmarkColor, benchmarkDepth,
                                            explorer, flatRelief, sunlitSky, plumes, 24);
    };
    const double idleFrameMs = measureBatch({});
    const double activeFrameMs = measureBatch(std::span{&benchmarkPlume, 1U});
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkColor);
    const double incrementalPlumeMs = std::max(0.0, activeFrameMs - idleFrameMs);
    renderer.release();
    skyTextures.release();

    const bool passed = idleRepeatDiff == 0U && expiredDiff == 0U &&
                        nightPlasmaCenter.meanLuminance > nightIdleCenter.meanLuminance + 18.0 &&
                        nightPlasmaCenter.meanRed > nightPlasmaCenter.meanBlue &&
                        std::abs(dayDustCenter.meanLuminance - dayIdleCenter.meanLuminance) > 3.0 &&
                        wallOccludedCore.meanLuminance < wallIdleCore.meanLuminance + 4.0 && insideBoxFissureVisible &&
                        coldNightFissureZeroGlow && staticChunkCrustParity && incrementalPlumeMs < 0.50;
    std::printf("  [volumetric-plume-gpu] idleDiff=%zu expiredDiff=%zu | nightPlasmaLum=%.1f->%.1f (R=%.1f B=%.1f) | "
                "dayDustLum=%.1f->%.1f | wallOccludedLum=%.1f->%.1f | insideFissureLum=%.1f->%.1f(cold=%.1f ok=%d) | "
                "chunkCrustParity=%d | gpuMs=(idle=%.3f active=%.3f delta=%.3f)\n",
                idleRepeatDiff, expiredDiff, nightIdleCenter.meanLuminance, nightPlasmaCenter.meanLuminance,
                nightPlasmaCenter.meanRed, nightPlasmaCenter.meanBlue, dayIdleCenter.meanLuminance,
                dayDustCenter.meanLuminance, wallIdleCore.meanLuminance, wallOccludedCore.meanLuminance,
                insideIdlePatch.meanLuminance, insideHotFissurePatch.meanLuminance,
                insideColdFissurePatch.meanLuminance, (insideBoxFissureVisible && coldNightFissureZeroGlow) ? 1 : 0,
                staticChunkCrustParity ? 1 : 0, idleFrameMs, activeFrameMs, incrementalPlumeMs);
    return passed;
}

} // namespace derivean::application::test
