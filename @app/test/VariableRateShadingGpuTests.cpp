// Cohesive GPU contract test suite for Issue #821 (659 lines, Motion- & Fog-Guided Software VisBuffer VRS):
// verifies 100% 1x1 central 45% fovea and silhouette/emissive/glint/sky-border sharpness invariants, motion-guided 2x2
// activation under camera pan and 120 m/s flight at 2880x1800 Retina with real GPU speedup and PSNR >= 38 dB,
// stationary fog-guided 2x2 activation with PSNR >= 42 dB and real speedup, live PlanetSurfaceRenderer VRS telemetry,
// and DRS 100%/75%/60% zero-steady-allocation invariance under MTL_DEBUG_LAYER=1.
#include "GpuContractTests.hpp"

#include "OffscreenGpuReadbackTarget.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "VariableRateShadingTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace render::temporalSuperResolution;
using namespace render::visibilityBuffer;

[[nodiscard]] DeferredSurfaceShadingBindings makeVariableRateShadingBindings(
    const render::world::PlanetSurfaceRenderer& renderer,
    const render::world::AtmosphereLookupSamplingUniforms& atmosphereLookup, bool includeScreenSpaceAndVirtualTerrain) {
    return DeferredSurfaceShadingBindings{
        .atmosphereLookupUniforms = &atmosphereLookup,
        .surfaceClipmap = &renderer.surfaceLightingClipmap(),
        .volumetricCloudNoise = nullptr,
        .atmosphereLookupTextures = &renderer.atmosphereLookupTextures(),
        .sparseSignedDistanceRenderer = &renderer.sparseSignedDistanceRenderer(),
        .proceduralPbrTextureCache = &renderer.proceduralPbrTextureCache(),
        .virtualShadowMapRenderer = &renderer.virtualShadowMapRenderer(),
        .contactShadowsRenderer =
            (includeScreenSpaceAndVirtualTerrain && renderer.contactShadowsRenderer().outputTexture() != nullptr)
                ? &renderer.contactShadowsRenderer()
                : nullptr,
        .visibilityBitmaskOcclusionRenderer = (includeScreenSpaceAndVirtualTerrain &&
                                               renderer.visibilityBitmaskOcclusionRenderer().outputTexture() != nullptr)
                                                  ? &renderer.visibilityBitmaskOcclusionRenderer()
                                                  : nullptr,
        .virtualTerrainTexturingRenderer = (includeScreenSpaceAndVirtualTerrain &&
                                            renderer.virtualTerrainTexturingRenderer().isActiveForCurrentFrame())
                                               ? &renderer.virtualTerrainTexturingRenderer()
                                               : nullptr,
    };
}

[[nodiscard]] bool verifySyntheticFoveaAndSilhouetteInvariants(
    SDL_GPUDevice* device, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::PlanetSurfaceUniforms& baseSurfaceUniforms,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, const glm::dvec3& viewUp,
    float verticalFieldOfView, float farPlaneMeters) {
    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 384U;
    constexpr std::uint32_t tileGridWidth = widthPixels / deferredShadingTileSizePixels;
    constexpr std::uint32_t tileGridHeight = heightPixels / deferredShadingTileSizePixels;
    auto& visibilityRenderer = const_cast<VisibilityBufferRenderer&>(renderer.visibilityBufferRenderer());
    if (!visibilityRenderer.ensureResources(widthPixels, heightPixels)) {
        return false;
    }

    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    std::vector<std::uint32_t> depthHost(pixelCount, 0U);
    std::vector<ResolvedSurfaceSampleHost> sampleHost(pixelCount);
    const std::uint32_t smoothDepthBits =
        encodeReversedZDepthBits(140.0f, render::world::planetSurfaceCameraNearPlaneMeters, farPlaneMeters);
    const std::uint32_t ridgeNearDepthBits =
        encodeReversedZDepthBits(55.0f, render::world::planetSurfaceCameraNearPlaneMeters, farPlaneMeters);

    for (std::uint32_t pixelY = 0U; pixelY < heightPixels; ++pixelY) {
        const std::uint32_t tileY = pixelY / deferredShadingTileSizePixels;
        for (std::uint32_t pixelX = 0U; pixelX < widthPixels; ++pixelX) {
            const std::uint32_t tileX = pixelX / deferredShadingTileSizePixels;
            const std::size_t linearIndex = static_cast<std::size_t>(pixelY) * widthPixels + pixelX;
            if (tileX == 17U && (pixelX & 31U) < 12U) {
                continue; // Sky-border silhouette tile column.
            }
            std::uint32_t depthBits = smoothDepthBits;
            glm::vec3 normal{0.05f, 0.997f, 0.05f};
            float roughness = 0.86f;
            float wetness = 0.0f;
            float temperatureKelvin = 290.0f;
            bool moltenFlag = false;
            if (tileX == 2U && (pixelX & 31U) >= 16U) {
                depthBits = ridgeNearDepthBits; // Sharp ridge depth silhouette.
            } else if (tileX == 3U && (pixelY & 31U) >= 16U) {
                normal = glm::vec3{0.68f, 0.72f, 0.14f}; // Sharp 45-degree normal ridge crease.
            } else if (tileX == 4U && tileY == 1U) {
                temperatureKelvin = 1480.0f;
                moltenFlag = true; // Thermal emissive tile.
            } else if (tileX == 16U && tileY == 1U) {
                roughness = 0.16f;
                wetness = 0.65f; // Glossy wet specular glint tile.
            }
            depthHost[linearIndex] = depthBits;
            sampleHost[linearIndex] =
                makeSyntheticResolvedSample(normal, {0.26f, 0.25f, 0.23f}, 0.95f, roughness, wetness, 0.0f, 0.0f,
                                            temperatureKelvin, moltenFlag, 1U, 0.18f, 0.18f, 0.0f, 0U, 0U, 0.0f);
        }
    }
    if (!uploadHostBufferToGpu(device, depthHost.data(), depthHost.size() * sizeof(std::uint32_t),
                               visibilityRenderer.visibilityDepthBuffer()) ||
        !uploadHostBufferToGpu(device, sampleHost.data(), sampleHost.size() * sizeof(ResolvedSurfaceSampleHost),
                               visibilityRenderer.resources().resolvedSurfaceBuffer)) {
        return false;
    }

    const SDL_GPUTextureCreateInfo highDynamicRangeTextureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = render::filmicPostProcess::hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const SDL_GPUTextureCreateInfo depthTextureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* highDynamicRangeTarget = SDL_CreateGPUTexture(device, &highDynamicRangeTextureInformation);
    SDL_GPUTexture* depthTarget = SDL_CreateGPUTexture(device, &depthTextureInformation);
    if (highDynamicRangeTarget == nullptr || depthTarget == nullptr) {
        if (highDynamicRangeTarget != nullptr) {
            SDL_ReleaseGPUTexture(device, highDynamicRangeTarget);
        }
        if (depthTarget != nullptr) {
            SDL_ReleaseGPUTexture(device, depthTarget);
        }
        return false;
    }

    const SDL_Rect viewport{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    const auto cameraFrameUniforms = buildVisibilityCameraFrameUniforms(
        explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
        farPlaneMeters, widthPixels, heightPixels, viewport);
    render::world::PlanetSurfaceUniforms uniforms = baseSurfaceUniforms;
    uniforms.regionalGeometry.x = 0U;
    const auto atmosphereLookup = renderer.atmosphereLookupTextures().samplingUniforms();
    const auto bindings = makeVariableRateShadingBindings(renderer, atmosphereLookup, false);

    // Simulate strong lateral camera pan (> 25 px/frame) via rotated previousUnjitteredViewProjection.
    const glm::mat4 panRotation = glm::rotate(glm::mat4{1.0f}, 0.045f, glm::vec3(viewUp));
    const VariableRateShadingClassificationInputs motionInputs{
        .enableVariableRateShading = true,
        .hasValidPreviousCamera = true,
        .previousUnjitteredViewProjection = uniforms.viewProjection * panRotation,
        .cameraDisplacementProjectedMeters = glm::vec3{0.0f},
        .atmosphereLookupUniforms = atmosphereLookup,
    };
    const VariableRateShadingClassificationInputs disabledInputs{
        .enableVariableRateShading = false,
        .atmosphereLookupUniforms = atmosphereLookup,
    };

    std::vector<std::uint16_t> referenceHalfRgba;
    std::vector<std::uint16_t> coarseHalfRgba;
    VariableRateTileDistribution distribution{};
    bool succeeded =
        renderSingleVariableRateDeferredPass(device, visibilityRenderer, cameraFrameUniforms, uniforms, bindings,
                                             disabledInputs, highDynamicRangeTarget, depthTarget) &&
        downloadRgba16FloatTextureToHost(device, highDynamicRangeTarget, widthPixels, heightPixels,
                                         referenceHalfRgba) &&
        renderSingleVariableRateDeferredPass(device, visibilityRenderer, cameraFrameUniforms, uniforms, bindings,
                                             motionInputs, highDynamicRangeTarget, depthTarget) &&
        downloadRgba16FloatTextureToHost(device, highDynamicRangeTarget, widthPixels, heightPixels, coarseHalfRgba) &&
        readbackVariableRateTileDistribution(device, visibilityRenderer, distribution);

    const std::uint32_t capacity = visibilityRenderer.resources().deferredTileCapacityPerBin;
    std::vector<std::uint32_t> allRecordsHost(static_cast<std::size_t>(deferredTileBinCount) * capacity, 0U);
    succeeded &= downloadGpuBufferToHost(device, visibilityRenderer.resources().deferredClassifiedTileRecordsBuffer,
                                         allRecordsHost.size() * sizeof(std::uint32_t), allRecordsHost.data());
    SDL_ReleaseGPUTexture(device, highDynamicRangeTarget);
    SDL_ReleaseGPUTexture(device, depthTarget);
    if (!succeeded) {
        return false;
    }

    std::uint32_t foveaViolations = 0U;
    std::uint32_t silhouetteOrSpecialViolations = 0U;
    const std::size_t compositeBaseOffset = static_cast<std::size_t>(deferredTileBinCoarseVrsComposite) * capacity;
    for (std::uint32_t recordIndex = 0U; recordIndex < distribution.coarseTileCount; ++recordIndex) {
        const std::uint32_t packed = allRecordsHost[compositeBaseOffset + recordIndex];
        const std::uint32_t tileX = packed & 0x3FFU;
        const std::uint32_t tileY = (packed >> 10U) & 0x3FFU;
        if (tileX >= tileGridWidth || tileY >= tileGridHeight) {
            ++silhouetteOrSpecialViolations;
            continue;
        }
        const float minimumTileX = static_cast<float>(tileX * deferredShadingTileSizePixels);
        const float minimumTileY = static_cast<float>(tileY * deferredShadingTileSizePixels);
        const float closestX = std::clamp(0.5f * static_cast<float>(widthPixels), minimumTileX, minimumTileX + 32.0f);
        const float closestY = std::clamp(0.5f * static_cast<float>(heightPixels), minimumTileY, minimumTileY + 32.0f);
        const float normalizedDeviceX = closestX / static_cast<float>(widthPixels) * 2.0f - 1.0f;
        const float normalizedDeviceY = closestY / static_cast<float>(heightPixels) * 2.0f - 1.0f;
        if ((normalizedDeviceX * normalizedDeviceX + normalizedDeviceY * normalizedDeviceY) <
            (variableRateShadingDefaultFoveaNormalizedRadius * variableRateShadingDefaultFoveaNormalizedRadius)) {
            ++foveaViolations;
        }
        if (tileX == 2U || tileX == 3U || tileX == 17U || (tileX == 4U && tileY == 1U) ||
            (tileX == 16U && tileY == 1U)) {
            ++silhouetteOrSpecialViolations;
        }
    }

    const auto quality = evaluateVariableRateHighDynamicRangeQuality(
        referenceHalfRgba, coarseHalfRgba, widthPixels, heightPixels, variableRateShadingDefaultFoveaNormalizedRadius);
    const bool passed = distribution.coarseTileCount > 0U && distribution.coarseCoverageFraction >= 0.25 &&
                        foveaViolations == 0U && silhouetteOrSpecialViolations == 0U &&
                        quality.nonFiniteSampleCount == 0U && quality.maximumFoveaStandardRgbByteDifference == 0 &&
                        quality.fullFramePeakSignalToNoiseRatioDecibels >= 42.0;
    std::printf("[vrs-test] synthetic-invariants (%ux%u): coarse=%u/%u (%.1f%%) foveaViolations=%u "
                "silhouetteViolations=%u foveaMaxDiff=%d fullPsnr=%.2fdB nonFinite=%llu -> %s\n",
                widthPixels, heightPixels, distribution.coarseTileCount,
                distribution.coarseTileCount + distribution.fullRateTileCount,
                distribution.coarseCoverageFraction * 100.0, foveaViolations, silhouetteOrSpecialViolations,
                quality.maximumFoveaStandardRgbByteDifference, quality.fullFramePeakSignalToNoiseRatioDecibels,
                static_cast<unsigned long long>(quality.nonFiniteSampleCount), passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyVariableRateShadingGpu(render::device::GraphicsDevice& graphicsDevice) {
    DesktopScene scene;
    const engine::planetRun::Configuration seed42Configuration = makeFastSandboxTestConfiguration(4U, 42U, 4568U);
    if (!scene.planet.start(seed42Configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[vrs-test] Failed initializing Seed 42 planet.\n");
        return false;
    }
    const auto orbitalPrepared = scene.planet.prepare(false);
    if (!orbitalPrepared || !(*orbitalPrepared)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbitalPrepared)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{sunDirection.x, sunDirection.y, sunDirection.z});
    // Select a sunlit dry lowland/foothill site (20..650 m elevation, well below the cloud deck) so the live
    // FastFroxel + Tile-Binned VRS pipeline and physical ground-fog layer both operate inside their production
    // envelope.
    core::Vector3Double sunlitDryLowlandLanding{sunDirectionUnit.x, sunDirectionUnit.y, sunDirectionUnit.z};
    if (const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(*(*orbitalPrepared)->status.snapshot);
        relief && relief->planetaryCells && relief->planetaryCells->grid) {
        const auto& planetary = *relief->planetaryCells;
        const auto& grid = *planetary.grid;
        double bestScore = -1.0e9;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const bool isDry = cellIndex >= planetary.hydrosphere.cellWaterDepthMeters.size() ||
                               planetary.hydrosphere.cellWaterDepthMeters[cellIndex] <= 0.0f;
            const double elevationMeters = planetary.cellElevationsMeters[cellIndex];
            if (!isDry || elevationMeters < 20.0 || elevationMeters > 650.0) {
                continue;
            }
            const auto& direction = grid.cellDirections[cellIndex];
            const double sunDot = glm::dot(
                glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ}, sunDirectionUnit);
            if (sunDot < 0.45) {
                continue;
            }
            const double score = sunDot * 4.0 - std::abs(elevationMeters - 220.0) * 0.002;
            if (score > bestScore) {
                bestScore = score;
                sunlitDryLowlandLanding = direction;
            }
        }
    }

    if (!scene.planet.enterLocalSurface(sunlitDryLowlandLanding, true, 120.0, 0.35, -0.52).has_value()) {
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        return false;
    }
    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);

    constexpr std::uint32_t retinaWidthPixels = 2880U;
    constexpr std::uint32_t retinaHeightPixels = 1800U;
    const float aspectRatio = static_cast<float>(retinaWidthPixels) / static_cast<float>(retinaHeightPixels);
    constexpr float verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    const render::world::PlanetSurfaceDrawOptions clearAirOptions{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
        .enableVariableRateShading = true,
    };

    // 1. Warm up Retina Seed 42 clear-air mountain-fill scene and verify stationary clear-air center stays 100% 1x1.
    for (int warmup = 0; warmup < 4; ++warmup) {
        const auto rendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
            frame.spaceSky, frame.surface.relief.get(), clearAirOptions, retinaWidthPixels, retinaHeightPixels, false);
        if (!rendered.succeeded) {
            return false;
        }
    }
    const VariableRateShadingTelemetry staticClearTelemetry =
        renderer.readbackVariableRateShadingTelemetrySynchronously();

    const auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(frame.surface.explorer, radiusMeters,
                                                                               frame.surface.relief.get());
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const SDL_Rect retinaViewport{0, 0, static_cast<int>(retinaWidthPixels), static_cast<int>(retinaHeightPixels)};
    const auto cameraFrameUniforms = buildVisibilityCameraFrameUniforms(
        explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
        farPlaneMeters, retinaWidthPixels, retinaHeightPixels, retinaViewport);
    render::world::PlanetSurfaceUniforms clearSurfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        frame.surface.explorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView, frame.spaceSky,
        clearAirOptions, renderer.lastCameraExposureScale());
    clearSurfaceUniforms.surfaceClipmap = renderer.surfaceLightingClipmap().uniforms();
    clearSurfaceUniforms.linearHdrOutput = 1.0f;
    clearSurfaceUniforms.regionalGeometry.x =
        (renderer.contactShadowsRenderer().outputTexture() != nullptr ? 1U : 0U) |
        (renderer.visibilityBitmaskOcclusionRenderer().outputTexture() != nullptr ? 2U : 0U);

    const auto clearAtmosphereLookup = renderer.atmosphereLookupTextures().samplingUniforms();
    const auto clearBindings = makeVariableRateShadingBindings(renderer, clearAtmosphereLookup, true);
    auto& visibilityRenderer = const_cast<VisibilityBufferRenderer&>(renderer.visibilityBufferRenderer());
    SDL_GPUTexture* highDynamicRangeSceneTarget = renderer.filmicPostProcess().hdrSceneTexture();

    bool passed = true;
    // Static clear-air view must keep center & clear mid-range terrain 1x1 (zero spurious motion/fog promotion).
    std::printf("[vrs-test] static-clear-air (%ux%u): full=%u coarse=%u (%.1f%%) vrsPass=%.3fms enabled=%u\n",
                retinaWidthPixels, retinaHeightPixels, staticClearTelemetry.fullRateTileCount,
                staticClearTelemetry.coarseVrsTileCount, staticClearTelemetry.coarseVrsCoverageFraction * 100.0,
                staticClearTelemetry.vrsPassMilliseconds, staticClearTelemetry.variableRateShadingEnabled ? 1U : 0U);
    passed &= staticClearTelemetry.variableRateShadingEnabled && staticClearTelemetry.fullRateTileCount > 0U &&
              staticClearTelemetry.coarseVrsTileCount == 0U;

    // 2. Measure Motion-Guided 2x2 VRS on 2880x1800 Retina: Camera Pan AND 120 m/s Forward Flight.
    const VariableRateShadingClassificationInputs clearDisabledInputs{
        .enableVariableRateShading = false,
        .aerialPerspectiveOpticalDepthTexture = renderer.atmosphereLookupTextures().aerialOpticalDepthTexture(),
        .contactShadowBentNormalTexture = renderer.contactShadowsRenderer().outputTexture(),
        .atmosphereLookupUniforms = clearAtmosphereLookup,
    };
    const double clearVariableRateOffMilliseconds = measureIsolatedVariableRateDeferredMilliseconds(
        graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, clearSurfaceUniforms, clearBindings,
        clearDisabledInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture());
    std::vector<std::uint16_t> clearReferenceHighDynamicRange;
    passed &= renderSingleVariableRateDeferredPass(
                  graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, clearSurfaceUniforms,
                  clearBindings, clearDisabledInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture()) &&
              downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), highDynamicRangeSceneTarget,
                                               retinaWidthPixels, retinaHeightPixels, clearReferenceHighDynamicRange);

    // 2a. Camera Pan (~1.4 deg/frame yaw rotation).
    const glm::mat4 panRotation = glm::rotate(glm::mat4{1.0f}, 0.025f, glm::vec3(viewUp));
    const VariableRateShadingClassificationInputs panMotionInputs{
        .enableVariableRateShading = true,
        .hasValidPreviousCamera = true,
        .previousUnjitteredViewProjection = clearSurfaceUniforms.viewProjection * panRotation,
        .cameraDisplacementProjectedMeters = glm::vec3{0.0f},
        .aerialPerspectiveOpticalDepthTexture = renderer.atmosphereLookupTextures().aerialOpticalDepthTexture(),
        .contactShadowBentNormalTexture = renderer.contactShadowsRenderer().outputTexture(),
        .atmosphereLookupUniforms = clearAtmosphereLookup,
    };
    std::vector<std::uint16_t> panVariableRateHighDynamicRange;
    VariableRateTileDistribution panDistribution{};
    passed &=
        renderSingleVariableRateDeferredPass(graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms,
                                             clearSurfaceUniforms, clearBindings, panMotionInputs,
                                             highDynamicRangeSceneTarget, offscreenTarget.depthTexture()) &&
        downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), highDynamicRangeSceneTarget, retinaWidthPixels,
                                         retinaHeightPixels, panVariableRateHighDynamicRange) &&
        readbackVariableRateTileDistribution(graphicsDevice.deviceHandle(), visibilityRenderer, panDistribution);
    const double panVariableRateOnMilliseconds = measureIsolatedVariableRateDeferredMilliseconds(
        graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, clearSurfaceUniforms, clearBindings,
        panMotionInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture());
    const auto panQuality = evaluateVariableRateHighDynamicRangeQuality(
        clearReferenceHighDynamicRange, panVariableRateHighDynamicRange, retinaWidthPixels, retinaHeightPixels,
        variableRateShadingDefaultFoveaNormalizedRadius);
    const double panSpeedupPercent = clearVariableRateOffMilliseconds > 0.0
                                         ? (100.0 * (clearVariableRateOffMilliseconds - panVariableRateOnMilliseconds) /
                                            clearVariableRateOffMilliseconds)
                                         : 0.0;
    const bool panPassed = panDistribution.coarseCoverageFraction >= 0.25 &&
                           panVariableRateOnMilliseconds < clearVariableRateOffMilliseconds &&
                           panQuality.fullFramePeakSignalToNoiseRatioDecibels >= 38.0 &&
                           panQuality.maximumFoveaStandardRgbByteDifference == 0 &&
                           panQuality.nonFiniteSampleCount == 0U;
    std::printf("[vrs-test] motion-pan (%ux%u): vrsOff=%.3fms -> vrsOn=%.3fms (%+.1f%% faster) | coarse=%u/%u (%.1f%%) "
                "| fullPsnr=%.2fdB foveaMaxDiff=%d nonFinite=%llu -> %s\n",
                retinaWidthPixels, retinaHeightPixels, clearVariableRateOffMilliseconds, panVariableRateOnMilliseconds,
                panSpeedupPercent, panDistribution.coarseTileCount,
                panDistribution.coarseTileCount + panDistribution.fullRateTileCount,
                panDistribution.coarseCoverageFraction * 100.0, panQuality.fullFramePeakSignalToNoiseRatioDecibels,
                panQuality.maximumFoveaStandardRgbByteDifference,
                static_cast<unsigned long long>(panQuality.nonFiniteSampleCount), panPassed ? "PASS" : "FAIL");
    passed &= panPassed;

    // 2b. 120 m/s Forward Flight (2.0 m/frame at 60 Hz along look direction).
    const glm::vec3 flightDisplacementMeters = glm::normalize(glm::vec3(explorerView.look)) * 2.0f;
    const VariableRateShadingClassificationInputs flightMotionInputs{
        .enableVariableRateShading = true,
        .hasValidPreviousCamera = true,
        .previousUnjitteredViewProjection = clearSurfaceUniforms.viewProjection,
        .cameraDisplacementProjectedMeters = flightDisplacementMeters,
        .aerialPerspectiveOpticalDepthTexture = renderer.atmosphereLookupTextures().aerialOpticalDepthTexture(),
        .contactShadowBentNormalTexture = renderer.contactShadowsRenderer().outputTexture(),
        .atmosphereLookupUniforms = clearAtmosphereLookup,
    };
    std::vector<std::uint16_t> flightVariableRateHighDynamicRange;
    VariableRateTileDistribution flightDistribution{};
    passed &=
        renderSingleVariableRateDeferredPass(graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms,
                                             clearSurfaceUniforms, clearBindings, flightMotionInputs,
                                             highDynamicRangeSceneTarget, offscreenTarget.depthTexture()) &&
        downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), highDynamicRangeSceneTarget, retinaWidthPixels,
                                         retinaHeightPixels, flightVariableRateHighDynamicRange) &&
        readbackVariableRateTileDistribution(graphicsDevice.deviceHandle(), visibilityRenderer, flightDistribution);
    const double flightVariableRateOnMilliseconds = measureIsolatedVariableRateDeferredMilliseconds(
        graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, clearSurfaceUniforms, clearBindings,
        flightMotionInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture());
    const auto flightQuality = evaluateVariableRateHighDynamicRangeQuality(
        clearReferenceHighDynamicRange, flightVariableRateHighDynamicRange, retinaWidthPixels, retinaHeightPixels,
        variableRateShadingDefaultFoveaNormalizedRadius);
    const double flightSpeedupPercent =
        clearVariableRateOffMilliseconds > 0.0
            ? (100.0 * (clearVariableRateOffMilliseconds - flightVariableRateOnMilliseconds) /
               clearVariableRateOffMilliseconds)
            : 0.0;
    const bool flightPassed = flightDistribution.coarseCoverageFraction >= 0.25 &&
                              flightVariableRateOnMilliseconds < clearVariableRateOffMilliseconds &&
                              flightQuality.fullFramePeakSignalToNoiseRatioDecibels >= 38.0 &&
                              flightQuality.maximumFoveaStandardRgbByteDifference == 0 &&
                              flightQuality.nonFiniteSampleCount == 0U;
    std::printf("[vrs-test] motion-120ms-flight (%ux%u): vrsOff=%.3fms -> vrsOn=%.3fms (%+.1f%% faster) | "
                "coarse=%u/%u (%.1f%%) | fullPsnr=%.2fdB foveaMaxDiff=%d nonFinite=%llu -> %s\n",
                retinaWidthPixels, retinaHeightPixels, clearVariableRateOffMilliseconds,
                flightVariableRateOnMilliseconds, flightSpeedupPercent, flightDistribution.coarseTileCount,
                flightDistribution.coarseTileCount + flightDistribution.fullRateTileCount,
                flightDistribution.coarseCoverageFraction * 100.0,
                flightQuality.fullFramePeakSignalToNoiseRatioDecibels,
                flightQuality.maximumFoveaStandardRgbByteDifference,
                static_cast<unsigned long long>(flightQuality.nonFiniteSampleCount), flightPassed ? "PASS" : "FAIL");
    passed &= flightPassed;

    // 3. Dense-Fog / Distant-Haze Stationary 2x2 VRS at 2880x1800 Retina (zero motion, PSNR >= 42 dB + speedup!).
    // Physical dense morning ground fog (~200 m visibility, extinction = 0.014 / m, scale height = 1,400 m).
    render::world::PlanetSurfaceDrawOptions denseFogOptions = clearAirOptions;
    denseFogOptions.surfaceAtmosphericPressureScale = std::max(denseFogOptions.surfaceAtmosphericPressureScale, 1.0f);
    denseFogOptions.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w = 0.014f;
    denseFogOptions.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters = glm::vec4{0.78f, 0.82f, 0.88f, 1400.0f};
    for (int warmup = 0; warmup < 2; ++warmup) {
        const auto rendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
            frame.spaceSky, frame.surface.relief.get(), denseFogOptions, retinaWidthPixels, retinaHeightPixels, false);
        if (!rendered.succeeded) {
            return false;
        }
    }
    const VariableRateShadingTelemetry stationaryFogTelemetry =
        renderer.readbackVariableRateShadingTelemetrySynchronously();

    render::world::PlanetSurfaceUniforms fogSurfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        frame.surface.explorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView, frame.spaceSky,
        denseFogOptions, renderer.lastCameraExposureScale());
    fogSurfaceUniforms.surfaceClipmap = renderer.surfaceLightingClipmap().uniforms();
    fogSurfaceUniforms.linearHdrOutput = 1.0f;
    fogSurfaceUniforms.regionalGeometry.x =
        (renderer.contactShadowsRenderer().outputTexture() != nullptr ? 1U : 0U) |
        (renderer.visibilityBitmaskOcclusionRenderer().outputTexture() != nullptr ? 2U : 0U);
    const auto fogAtmosphereLookup = renderer.atmosphereLookupTextures().samplingUniforms();
    const auto fogBindings = makeVariableRateShadingBindings(renderer, fogAtmosphereLookup, true);
    const VariableRateShadingClassificationInputs fogDisabledInputs{
        .enableVariableRateShading = false,
        .aerialPerspectiveOpticalDepthTexture = renderer.atmosphereLookupTextures().aerialOpticalDepthTexture(),
        .contactShadowBentNormalTexture = renderer.contactShadowsRenderer().outputTexture(),
        .atmosphereLookupUniforms = fogAtmosphereLookup,
    };
    const VariableRateShadingClassificationInputs fogStationaryInputs{
        .enableVariableRateShading = true,
        .hasValidPreviousCamera = false,
        .aerialPerspectiveOpticalDepthTexture = renderer.atmosphereLookupTextures().aerialOpticalDepthTexture(),
        .contactShadowBentNormalTexture = renderer.contactShadowsRenderer().outputTexture(),
        .atmosphereLookupUniforms = fogAtmosphereLookup,
    };
    std::vector<std::uint16_t> fogReferenceHighDynamicRange;
    std::vector<std::uint16_t> fogVariableRateHighDynamicRange;
    VariableRateTileDistribution fogDistribution{};
    passed &=
        renderSingleVariableRateDeferredPass(graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms,
                                             fogSurfaceUniforms, fogBindings, fogDisabledInputs,
                                             highDynamicRangeSceneTarget, offscreenTarget.depthTexture()) &&
        downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), highDynamicRangeSceneTarget, retinaWidthPixels,
                                         retinaHeightPixels, fogReferenceHighDynamicRange) &&
        renderSingleVariableRateDeferredPass(graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms,
                                             fogSurfaceUniforms, fogBindings, fogStationaryInputs,
                                             highDynamicRangeSceneTarget, offscreenTarget.depthTexture()) &&
        downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), highDynamicRangeSceneTarget, retinaWidthPixels,
                                         retinaHeightPixels, fogVariableRateHighDynamicRange) &&
        readbackVariableRateTileDistribution(graphicsDevice.deviceHandle(), visibilityRenderer, fogDistribution);
    const double fogVariableRateOffMilliseconds = measureIsolatedVariableRateDeferredMilliseconds(
        graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, fogSurfaceUniforms, fogBindings,
        fogDisabledInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture());
    const double fogVariableRateOnMilliseconds = measureIsolatedVariableRateDeferredMilliseconds(
        graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, fogSurfaceUniforms, fogBindings,
        fogStationaryInputs, highDynamicRangeSceneTarget, offscreenTarget.depthTexture());
    const auto fogQuality = evaluateVariableRateHighDynamicRangeQuality(
        fogReferenceHighDynamicRange, fogVariableRateHighDynamicRange, retinaWidthPixels, retinaHeightPixels,
        variableRateShadingDefaultFoveaNormalizedRadius);
    const double fogSpeedupPercent = fogVariableRateOffMilliseconds > 0.0
                                         ? (100.0 * (fogVariableRateOffMilliseconds - fogVariableRateOnMilliseconds) /
                                            fogVariableRateOffMilliseconds)
                                         : 0.0;
    const bool fogPassed =
        fogDistribution.coarseCoverageFraction >= 0.25 && stationaryFogTelemetry.coarseVrsTileCount > 0U &&
        fogVariableRateOnMilliseconds < fogVariableRateOffMilliseconds &&
        fogQuality.fullFramePeakSignalToNoiseRatioDecibels >= 42.0 &&
        fogQuality.maximumFoveaStandardRgbByteDifference == 0 && fogQuality.nonFiniteSampleCount == 0U;
    std::printf("[vrs-test] fog-stationary (%ux%u): vrsOff=%.3fms -> vrsOn=%.3fms (%+.1f%% faster) | "
                "coarse=%u/%u (%.1f%%) liveTelemetry=%u | fullPsnr=%.2fdB foveaMaxDiff=%d nonFinite=%llu -> %s\n",
                retinaWidthPixels, retinaHeightPixels, fogVariableRateOffMilliseconds, fogVariableRateOnMilliseconds,
                fogSpeedupPercent, fogDistribution.coarseTileCount,
                fogDistribution.coarseTileCount + fogDistribution.fullRateTileCount,
                fogDistribution.coarseCoverageFraction * 100.0, stationaryFogTelemetry.coarseVrsTileCount,
                fogQuality.fullFramePeakSignalToNoiseRatioDecibels, fogQuality.maximumFoveaStandardRgbByteDifference,
                static_cast<unsigned long long>(fogQuality.nonFiniteSampleCount), fogPassed ? "PASS" : "FAIL");
    passed &= fogPassed;

    // 4. Synthetic Fovea & Silhouette / Emissive / Glint / Sky-Border Protection Check.
    passed &= verifySyntheticFoveaAndSilhouetteInvariants(graphicsDevice.deviceHandle(), renderer, clearSurfaceUniforms,
                                                          explorerView, viewUp, verticalFieldOfView, farPlaneMeters);

    // 5. DRS 100% -> 75% -> 60% -> 85% Invariance + Zero Steady Allocations + Live Pan Telemetry under RenderGraph
    // Aliasing.
    renderer.release();
    offscreenTarget.release();
    if (!renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);

    constexpr std::uint32_t dynamicScaleWidthPixels = 1280U;
    constexpr std::uint32_t dynamicScaleHeightPixels = 720U;
    engine::surfaceExplorer::SurfaceExplorer movingExplorer = frame.surface.explorer;
    auto makeDynamicScaleOptions = [&](float renderScale) {
        render::world::PlanetSurfaceDrawOptions options = clearAirOptions;
        options.enableRenderGraphTransientAliasing = true;
        options.enableVariableRateShading = true;
        options.temporalSuperResolution = {
            .mode = TemporalResolutionMode::FixedScale,
            .fixedRenderScale = renderScale,
            .sharpeningStrength = defaultTemporalSharpeningStrength,
        };
        return options;
    };

    // Frame 0 + Frame 1 warmup at 100% with live yaw pan to verify live PlanetSurfaceRenderer telemetry.
    for (int stepIndex = 0; stepIndex < 2; ++stepIndex) {
        if (stepIndex > 0) {
            movingExplorer.yawRadians += 0.03;
        }
        const auto rendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, movingExplorer, radiusMeters, frame.spaceSky,
            frame.surface.relief.get(), makeDynamicScaleOptions(1.00f), dynamicScaleWidthPixels,
            dynamicScaleHeightPixels, false);
        passed &= rendered.succeeded;
    }
    const auto baselinePoolTelemetry = renderer.transientPoolTelemetry();
    const std::uint32_t baselineTemporalSuperResolutionAllocations =
        renderer.temporalSuperResolutionPass().textureAllocationCount();
    const std::size_t baselineVideoMemoryBytes = renderer.allocatedGpuBytes();
    const auto livePanVariableRateTelemetry = renderer.readbackVariableRateShadingTelemetrySynchronously();
    const auto liveRendererTelemetry = renderer.telemetry();

    bool dynamicScaleZeroSteadyAllocations =
        baselinePoolTelemetry.overlapViolationCount == 0U && baselinePoolTelemetry.steadyStatePerFrameAllocations == 0U;
    bool dynamicScaleAllScalesActive =
        livePanVariableRateTelemetry.coarseVrsTileCount > 0U &&
        liveRendererTelemetry.coarseVrsTileCount == livePanVariableRateTelemetry.coarseVrsTileCount &&
        liveRendererTelemetry.variableRateShadingEnabled;
    for (const float scaleValue : {0.75f, 0.60f, 0.85f}) {
        movingExplorer.yawRadians += 0.03;
        const auto rendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, movingExplorer, radiusMeters, frame.spaceSky,
            frame.surface.relief.get(), makeDynamicScaleOptions(scaleValue), dynamicScaleWidthPixels,
            dynamicScaleHeightPixels, false);
        passed &= rendered.succeeded;
        const auto scalePoolTelemetry = renderer.transientPoolTelemetry();
        const auto scaleVariableRateTelemetry = renderer.readbackVariableRateShadingTelemetrySynchronously();
        dynamicScaleZeroSteadyAllocations &=
            scalePoolTelemetry.steadyStatePerFrameAllocations == 0U &&
            scalePoolTelemetry.poolRecompilationCount == baselinePoolTelemetry.poolRecompilationCount &&
            scalePoolTelemetry.totalGpuAllocationEvents == baselinePoolTelemetry.totalGpuAllocationEvents &&
            scalePoolTelemetry.overlapViolationCount == 0U &&
            renderer.temporalSuperResolutionPass().textureAllocationCount() ==
                baselineTemporalSuperResolutionAllocations &&
            renderer.allocatedGpuBytes() == baselineVideoMemoryBytes;
        dynamicScaleAllScalesActive &= scaleVariableRateTelemetry.coarseVrsTileCount > 0U;
    }
    const auto dynamicScaleHighDynamicRangeAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
        renderer.filmicPostProcess().hdrSceneHeightPixels(), "VrsDrsHdr");
    const bool dynamicScalePassed = dynamicScaleZeroSteadyAllocations && dynamicScaleAllScalesActive &&
                                    dynamicScaleHighDynamicRangeAudit.present &&
                                    dynamicScaleHighDynamicRangeAudit.isZeroNotANumberAndInfinity();
    std::printf("[vrs-test] drs-invariance (100/75/60/85%%): steadyAllocs=%u overlap=%u panCoarse=%u (%.1f%%) "
                "hdr(NaN=%zu Inf=%zu) -> %s\n",
                renderer.transientPoolTelemetry().steadyStatePerFrameAllocations,
                renderer.transientPoolTelemetry().overlapViolationCount,
                livePanVariableRateTelemetry.coarseVrsTileCount,
                livePanVariableRateTelemetry.coarseVrsCoverageFraction * 100.0,
                dynamicScaleHighDynamicRangeAudit.notANumberPixelCount,
                dynamicScaleHighDynamicRangeAudit.infinityPixelCount, dynamicScalePassed ? "PASS" : "FAIL");
    passed &= dynamicScalePassed;

    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
