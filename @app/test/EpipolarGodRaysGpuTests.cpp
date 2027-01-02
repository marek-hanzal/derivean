// Cohesion note (646 lines): headless real-GPU contract verification suite for Issues #827 & #738 (Yusov SIGGRAPH
// 2013 Epipolar Sampling Volumetric God Rays & Twilight Anticrepuscular Rays): verifies embedded shader registration,
// fixed VRAM zero-reallocation invariance across 100%/75%/60% DRS, low-sun Seed 42 alpine ridge 3D shadowed
// light-shaft contrast & zero silhouette bleed, < 35% sparse raymarch fraction, off-screen sun, behind-camera daytime
// skip (0.0), twilight antisolar anticrepuscular rays, total solar eclipse dimming, airless/vacuum and clay-mode
// skipping, zero NaN/Inf, and 1280x720 Metal GPU timing (< 0.45 ms).
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double epipolarTestPlanetRadiusMeters = 6'371'000.0;

struct LinearHdrImage {
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::vector<glm::vec3> pixelsRgb{};
    std::uint64_t notANumberCount = 0U;
    std::uint64_t infinityCount = 0U;
};

[[nodiscard]] bool verifyEmbeddedEpipolarShaders() {
    constexpr std::array<engine::stringIdentifier::CompileTimeStringIdentifier, 4U> requiredShaders{{
        "shader/epipolar-god-rays/BuildEpipolarSlices.comp",
        "shader/epipolar-god-rays/RaymarchEpipolarScattering.comp",
        "shader/epipolar-god-rays/InterpolateEpipolarScattering.comp",
        "shader/epipolar-god-rays/CompositeEpipolarGodRays.frag",
    }};
    for (const auto& identifier : requiredShaders) {
        const auto view = render::findEmbeddedRenderResourceByIdentifier(identifier.identifier);
        if (view.isEmpty()) {
            std::fprintf(stderr, "[epipolar-god-rays] Missing embedded shader: %.*s\n",
                         static_cast<int>(identifier.debugTextView().size()), identifier.debugTextView().data());
            return false;
        }
    }
    return true;
}

[[nodiscard]] LinearHdrImage downloadRgba16FloatImage(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* texture,
                                                      std::uint32_t widthPixels, std::uint32_t heightPixels) {
    LinearHdrImage result{};
    if (gpuDevice == nullptr || texture == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return result;
    }
    const std::uint32_t alignedRowPixels = (widthPixels + 31U) & ~31U;
    const std::uint32_t transferBytes = alignedRowPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = transferBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (transferBuffer == nullptr) {
        return result;
    }

    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commands != nullptr ? SDL_BeginGPUCopyPass(commands) : nullptr;
    if (copyPass == nullptr) {
        if (commands != nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return result;
    }
    SDL_GPUTextureRegion sourceRegion{};
    sourceRegion.texture = texture;
    sourceRegion.w = widthPixels;
    sourceRegion.h = heightPixels;
    sourceRegion.d = 1U;
    const SDL_GPUTextureTransferInfo destinationInformation{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = alignedRowPixels,
        .rows_per_layer = heightPixels,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInformation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence == nullptr || !SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U)) {
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return result;
    }
    SDL_ReleaseGPUFence(gpuDevice, fence);

    const auto* halfWords =
        static_cast<const std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, false));
    if (halfWords != nullptr) {
        result.widthPixels = widthPixels;
        result.heightPixels = heightPixels;
        result.pixelsRgb.resize(static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels));
        for (std::uint32_t row = 0U; row < heightPixels; ++row) {
            for (std::uint32_t column = 0U; column < widthPixels; ++column) {
                const std::size_t sourceOffset = (static_cast<std::size_t>(row) * alignedRowPixels + column) * 4U;
                const float red = engine::surfaceExplorer::decodeBinary16ToFloat(halfWords[sourceOffset + 0U]);
                const float green = engine::surfaceExplorer::decodeBinary16ToFloat(halfWords[sourceOffset + 1U]);
                const float blue = engine::surfaceExplorer::decodeBinary16ToFloat(halfWords[sourceOffset + 2U]);
                for (const float channel : {red, green, blue}) {
                    if (std::isnan(channel)) {
                        ++result.notANumberCount;
                    } else if (!std::isfinite(channel)) {
                        ++result.infinityCount;
                    }
                }
                result.pixelsRgb[static_cast<std::size_t>(row) * widthPixels + column] = {red, green, blue};
            }
        }
        SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return result;
}

[[nodiscard]] double computeMeanLuminanceDeltaInBox(const LinearHdrImage& withGodRays,
                                                    const LinearHdrImage& withoutGodRays, std::uint32_t startX,
                                                    std::uint32_t startY, std::uint32_t boxWidth,
                                                    std::uint32_t boxHeight) noexcept {
    if (withGodRays.widthPixels != withoutGodRays.widthPixels ||
        withGodRays.heightPixels != withoutGodRays.heightPixels || withGodRays.pixelsRgb.empty()) {
        return 0.0;
    }
    const std::uint32_t endX = std::min(startX + boxWidth, withGodRays.widthPixels);
    const std::uint32_t endY = std::min(startY + boxHeight, withGodRays.heightPixels);
    double sumDelta = 0.0;
    std::size_t count = 0U;
    for (std::uint32_t row = startY; row < endY; ++row) {
        for (std::uint32_t column = startX; column < endX; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * withGodRays.widthPixels + column;
            const glm::vec3 delta = withGodRays.pixelsRgb[index] - withoutGodRays.pixelsRgb[index];
            sumDelta += 0.2126 * delta.x + 0.7152 * delta.y + 0.0722 * delta.z;
            ++count;
        }
    }
    return count > 0U ? (sumDelta / static_cast<double>(count)) : 0.0;
}

[[nodiscard]] double computeMaximumAbsoluteChannelDelta(const LinearHdrImage& imageA,
                                                        const LinearHdrImage& imageB) noexcept {
    if (imageA.pixelsRgb.size() != imageB.pixelsRgb.size() || imageA.pixelsRgb.empty()) {
        return 1.0e9;
    }
    double maximumDelta = 0.0;
    for (std::size_t index = 0U; index < imageA.pixelsRgb.size(); ++index) {
        const glm::vec3 channelDifference = glm::abs(imageA.pixelsRgb[index] - imageB.pixelsRgb[index]);
        maximumDelta = std::max({maximumDelta, static_cast<double>(channelDifference.x),
                                 static_cast<double>(channelDifference.y), static_cast<double>(channelDifference.z)});
    }
    return maximumDelta;
}

// Builds a deterministic Seed 42 alpine massif relief with a steep dark foreground mountain wall on the North/Left
// side and an open sunlit alpine pass on the South/Right side so low-angle sunbeams carve sharp 3D volumetric shafts.
[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildSeed42AlpinePassRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, epipolarTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 827U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = epipolarTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = false;
    planetary->cellElevationsMeters.resize(cellCount, 300.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 280.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.30f, 0.28f, 0.26f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.42f);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.62f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 380.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 90.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 60.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.88f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.20f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 28.0f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double ridgeMeters = 300.0 + 420.0 * std::sin(direction.coordinateX * 5.0 + direction.coordinateZ * 4.5);
        planetary->cellElevationsMeters[cellIndex] = ridgeMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(ridgeMeters);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(300.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 827U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    const auto anchor = makeTestSurfaceExplorer(true, 360.0, 0.5 * std::numbers::pi, 0.0, {0.0, 0.0});
    const auto alpineOverlay = buildSyntheticSurfaceRelief(
        anchor, epipolarTestPlanetRadiusMeters, 8.0, 256U, revision,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            // Alpine ridge massif on the left (southMeters < -40) rising 200 m above the 300 m valley floor (crest at
            // 500 m) so from a 335 m valley camera its crest splits the left viewport into bright sky above and a deep
            // shadowed mountain wall below, leaving an open sunlit alpine pass on the right (southMeters > +40).
            const double leftForegroundWall =
                200.0 * std::exp(-((eastMeters - 260.0) * (eastMeters - 260.0)) / (2.0 * 70.0 * 70.0)) *
                (1.0 / (1.0 + std::exp((southMeters + 35.0) * 0.045)));
            const double farNorthernPeak =
                260.0 * std::exp(-((eastMeters - 680.0) * (eastMeters - 680.0)) / (2.0 * 110.0 * 110.0)) *
                (1.0 / (1.0 + std::exp((southMeters + 10.0) * 0.035)));
            const double rightLowFoothill =
                35.0 * std::exp(-((eastMeters - 480.0) * (eastMeters - 480.0)) / (2.0 * 140.0 * 140.0)) *
                std::exp(-((southMeters - 320.0) * (southMeters - 320.0)) / (2.0 * 180.0 * 180.0));
            elevationMetersOut = 300.0 + leftForegroundWall + farNorthernPeak + rightLowFoothill;
            temperatureKelvinOut = 278.0f;
            matteAlbedoOut = {0.28f, 0.27f, 0.26f};
        });
    relief.localFlow = alpineOverlay.localFlow;
    return relief;
}

[[nodiscard]] render::world::PlanetSurfaceDrawOptions makeEarthAtmosphereOptions(bool enableGodRays) noexcept {
    render::world::PlanetSurfaceDrawOptions options{};
    options.allowProgressiveChunkStreaming = false;
    options.allowStaggeredClipmapReset = false;
    options.clayGeometryMode = false;
    options.enableEpipolarGodRays = enableGodRays;
    options.surfaceAtmosphericPressureScale = 1.0f;
    options.atmosphericScaleHeightMeters = 8400.0f;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.atmosphericOptics = render::world::resolveAtmosphericOpticalUniforms(1.0f, {});
    options.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight = {0.045f, 0.042f, 0.038f, 0.28f};
    options.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.w = 0.78f;
    return options;
}

[[nodiscard]] bool renderEpipolarFrameAndDownloadHdr(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels,
    LinearHdrImage& hdrOut) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto surface =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                              epipolarTestPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    renderer.finishSubmission(static_cast<bool>(surface));
    if (!surface) {
        return false;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    SDL_GPUTexture* hdrTexture = renderer.filmicPostProcess().hdrSceneTexture();
    hdrOut = downloadRgba16FloatImage(graphicsDevice.deviceHandle(), hdrTexture, widthPixels, heightPixels);
    return hdrOut.widthPixels == widthPixels && hdrOut.heightPixels == heightPixels;
}

[[nodiscard]] double measureEpipolar1280x720GpuMilliseconds(render::device::GraphicsDevice& graphicsDevice,
                                                            render::world::PlanetSurfaceRenderer& renderer,
                                                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                            const engine::surfaceExplorer::SurfaceRelief& relief,
                                                            const render::world::SpaceSkyLayout& skyLayout,
                                                            const render::world::PlanetSurfaceDrawOptions& options) {
    constexpr std::uint32_t benchmarkWidthPixels = 1280U;
    constexpr std::uint32_t benchmarkHeightPixels = 720U;
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    const float aspectRatio = static_cast<float>(benchmarkWidthPixels) / static_cast<float>(benchmarkHeightPixels);

    // Prepare realistic 1280x720 visibility depth, VSM, clipmap, and transmittance LUT once on the live alpine scene.
    render::world::SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return 999.0;
    }
    LinearHdrImage unusedHdr{};
    if (!renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout, options,
                                           benchmarkWidthPixels, benchmarkHeightPixels, unusedHdr)) {
        skyTextures.release();
        return 999.0;
    }

    const auto explorerView =
        engine::surfaceExplorer::readSurfaceExplorerView(explorer, epipolarTestPlanetRadiusMeters, &relief);
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const float verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    render::world::PlanetSurfaceUniforms surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        explorer, explorerView, viewUp, epipolarTestPlanetRadiusMeters, aspectRatio, verticalFieldOfView, skyLayout,
        options, renderer.lastCameraExposureScale());
    surfaceUniforms.linearHdrOutput = 1.0f;
    surfaceUniforms.surfaceClipmap = renderer.surfaceLightingClipmap().uniforms();

    const render::visibilityBuffer::VisibilityCameraFrameUniforms cameraFrame =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, benchmarkWidthPixels, benchmarkHeightPixels, std::nullopt);

    auto& epipolarRenderer = renderer.epipolarGodRaysRenderer();
    const bool virtualShadowActive = renderer.virtualShadowMapRenderer().isActiveForCurrentFrame();
    const bool clipmapActive = renderer.surfaceLightingClipmap().heightEmissionTexture() != nullptr;
    const bool transmittanceActive = renderer.atmosphereLookupTextures().directTransmittanceTexture() != nullptr;

    const auto buildPassInputs = [&](SDL_GPUCommandBuffer* commandBuffer) {
        return render::epipolarGodRays::EpipolarGodRaysPassInputs{
            .commandBuffer = commandBuffer,
            .activeSceneColorTarget = renderer.filmicPostProcess().hdrSceneTexture(),
            .visibilityDepthBuffer = renderer.visibilityBufferRenderer().visibilityDepthBuffer(),
            .virtualShadowPhysicalAtlasTexture =
                virtualShadowActive ? renderer.virtualShadowMapRenderer().physicalPagePoolTexture() : nullptr,
            .virtualShadowPageTableBuffer =
                virtualShadowActive ? renderer.virtualShadowMapRenderer().virtualPageTableBuffer() : nullptr,
            .virtualShadowMapUniforms =
                virtualShadowActive ? &renderer.virtualShadowMapRenderer().currentUniforms() : nullptr,
            .surfaceLightingClipmapHeightTexture =
                clipmapActive ? renderer.surfaceLightingClipmap().heightEmissionTexture() : nullptr,
            .surfaceLightingClipmapSampler = clipmapActive ? renderer.surfaceLightingClipmap().sampler() : nullptr,
            .atmosphereDirectTransmittanceTexture =
                transmittanceActive ? renderer.atmosphereLookupTextures().directTransmittanceTexture() : nullptr,
            .cameraFrameUniforms = &cameraFrame,
            .surfaceUniforms = &surfaceUniforms,
            .activeSceneViewport = std::nullopt,
            .virtualShadowMapActive = virtualShadowActive,
            .surfaceClipmapActive = clipmapActive,
            .atmosphereTransmittanceLookupActive = transmittanceActive,
            .useLinearHdrPipeline = true,
            .clayGeometryMode = false,
            .enqueueAsyncTelemetryReadback = false,
        };
    };

    // Warm up GPU clocks before timing steady-state 1280x720 4-pass execution.
    {
        SDL_GPUCommandBuffer* warmupCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int warmup = 0; warmup < 12; ++warmup) {
            static_cast<void>(epipolarRenderer.recordPass(buildPassInputs(warmupCommands)));
        }
        epipolarRenderer.finishSubmission(true);
        static_cast<void>(SDL_SubmitGPUCommandBuffer(warmupCommands));
        SDL_WaitForGPUIdle(gpuDevice);
    }

    constexpr int iterationCount = 20;
    std::array<double, 3U> burstMilliseconds{999.0, 999.0, 999.0};
    for (double& sampleMilliseconds : burstMilliseconds) {
        SDL_GPUCommandBuffer* benchmarkCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int iteration = 0; iteration < iterationCount; ++iteration) {
            static_cast<void>(epipolarRenderer.recordPass(buildPassInputs(benchmarkCommands)));
        }
        epipolarRenderer.finishSubmission(true);
        const auto started = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(benchmarkCommands);
        if (fence != nullptr) {
            static_cast<void>(SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U));
            SDL_ReleaseGPUFence(gpuDevice, fence);
            sampleMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count() /
                static_cast<double>(iterationCount);
        }
    }
    std::sort(burstMilliseconds.begin(), burstMilliseconds.end());
    skyTextures.release();
    return burstMilliseconds[1U];
}

} // namespace

bool verifyEpipolarGodRaysGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyEmbeddedEpipolarShaders()) {
        return false;
    }

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[epipolar-god-rays] Failed initializing PlanetSurfaceRenderer.\n");
        return false;
    }

    const auto relief = buildSeed42AlpinePassRelief(82701U);
    // Low sun shining from East-slightly-North at ~11 deg elevation across the alpine ridge & sunlit pass.
    const glm::dvec3 lowSunDirectionUnit = glm::normalize(glm::dvec3{0.975, 0.195, -0.105});
    const render::world::SpaceSkyLayout lowSunLayout = makeDirectionalSunSkyLayout(lowSunDirectionUnit);

    // Camera hovers 35 m above the 300 m western valley floor (elevation 335 m) looking East across the shadowed left
    // alpine massif and sunlit right pass.
    const auto alpineExplorer = makeTestSurfaceExplorer(true, 35.0, 0.5 * std::numbers::pi, 0.08, {-140.0, 0.0});
    constexpr std::uint32_t probeWidth = 640U;
    constexpr std::uint32_t probeHeight = 360U;

    const auto godRaysOnOptions = makeEarthAtmosphereOptions(true);
    const auto godRaysOffOptions = makeEarthAtmosphereOptions(false);

    // Warm up clipmap/VSM once so both A/B captures read identical steady-state shadows.
    LinearHdrImage warmupHdr{};
    if (!renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief, lowSunLayout,
                                           godRaysOffOptions, probeWidth, probeHeight, warmupHdr)) {
        std::fprintf(stderr, "[epipolar-god-rays] Warmup frame render failed.\n");
        renderer.release();
        skyTextures.release();
        return false;
    }

    LinearHdrImage hdrWithoutGodRays{};
    LinearHdrImage hdrWithGodRays{};
    if (!renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief, lowSunLayout,
                                           godRaysOffOptions, probeWidth, probeHeight, hdrWithoutGodRays) ||
        !renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief, lowSunLayout,
                                           godRaysOnOptions, probeWidth, probeHeight, hdrWithGodRays)) {
        std::fprintf(stderr, "[epipolar-god-rays] A/B alpine ridge render failed.\n");
        renderer.release();
        skyTextures.release();
        return false;
    }

    const auto onScreenTelemetry = renderer.epipolarGodRaysRenderer().readbackTelemetrySynchronously();
    const std::size_t allocatedBytes = renderer.epipolarGodRaysRenderer().allocatedGpuBytes();
    const std::uint32_t initialAllocationCount = renderer.epipolarGodRaysRenderer().textureAllocationCount();

    const bool zeroNanInfOnScreen = (hdrWithGodRays.notANumberCount == 0U && hdrWithGodRays.infinityCount == 0U);
    // Right-side sunlit pass vs left-side shadowed foreground alpine mountain wall (also tests zero silhouette bleed).
    const double sunlitPassDelta =
        computeMeanLuminanceDeltaInBox(hdrWithGodRays, hdrWithoutGodRays, 390U, 105U, 160U, 110U);
    const double shadowedRidgeDelta =
        computeMeanLuminanceDeltaInBox(hdrWithGodRays, hdrWithoutGodRays, 60U, 160U, 150U, 110U);
    const double skyAboveRidgeDelta =
        computeMeanLuminanceDeltaInBox(hdrWithGodRays, hdrWithoutGodRays, 70U, 20U, 140U, 65U);
    const double shaftContrast = sunlitPassDelta / std::max(shadowedRidgeDelta, 1.0e-4);
    const bool sparseFractionOk = onScreenTelemetry.epipolarGodRaysActive &&
                                  onScreenTelemetry.raymarchedSampleCount > 0U &&
                                  onScreenTelemetry.epipolarRaymarchedSampleFraction > 0.05 &&
                                  onScreenTelemetry.epipolarRaymarchedSampleFraction < 0.35;
    const bool shaftContrastOk = (sunlitPassDelta > 0.005) && (shaftContrast > 1.25);
    const bool zeroSilhouetteBleedOk = (skyAboveRidgeDelta > 0.005) && (shadowedRidgeDelta < skyAboveRidgeDelta * 0.55);

    std::printf("[epipolar-god-rays] alpine-pass: sunlitDelta=%.4f shadowedRidgeDelta=%.4f skyAboveRidge=%.4f "
                "contrast=%.2fx sparse=%.1f%% (%u/%u) vram=%.2fMiB NaN=%llu Inf=%llu\n",
                sunlitPassDelta, shadowedRidgeDelta, skyAboveRidgeDelta, shaftContrast,
                onScreenTelemetry.epipolarRaymarchedSampleFraction * 100.0, onScreenTelemetry.raymarchedSampleCount,
                onScreenTelemetry.totalEpipolarSampleCount, static_cast<double>(allocatedBytes) / (1024.0 * 1024.0),
                static_cast<unsigned long long>(hdrWithGodRays.notANumberCount),
                static_cast<unsigned long long>(hdrWithGodRays.infinityCount));

    // 2. Off-screen sun (~62 deg yaw away from sun: sun is off-screen to the left, rays sweep across viewport).
    const auto offScreenExplorer =
        makeTestSurfaceExplorer(true, 35.0, 0.5 * std::numbers::pi + 1.08, 0.08, {-140.0, 0.0});
    LinearHdrImage offScreenOffHdr{};
    LinearHdrImage offScreenOnHdr{};
    bool offScreenOk =
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, offScreenExplorer, relief,
                                          lowSunLayout, godRaysOffOptions, probeWidth, probeHeight, offScreenOffHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, offScreenExplorer, relief,
                                          lowSunLayout, godRaysOnOptions, probeWidth, probeHeight, offScreenOnHdr);
    const auto offScreenTelemetry = renderer.epipolarGodRaysRenderer().readbackTelemetrySynchronously();
    const double offScreenDelta = computeMeanLuminanceDeltaInBox(offScreenOnHdr, offScreenOffHdr, 80U, 40U, 480U, 200U);
    offScreenOk &= offScreenTelemetry.epipolarGodRaysActive && offScreenOnHdr.notANumberCount == 0U &&
                   offScreenOnHdr.infinityCount == 0U && offScreenDelta > 0.001 &&
                   offScreenTelemetry.epipolarRaymarchedSampleFraction < 0.35;

    // 3. Behind-camera sun skip (looking West while sun is East -> dot(sunDir, forward) < -0.25 => strictly 0.0).
    const auto behindCameraExplorer = makeTestSurfaceExplorer(true, 35.0, -0.5 * std::numbers::pi, 0.08, {-140.0, 0.0});
    LinearHdrImage behindOffHdr{};
    LinearHdrImage behindOnHdr{};
    bool behindCameraOk =
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, behindCameraExplorer, relief,
                                          lowSunLayout, godRaysOffOptions, probeWidth, probeHeight, behindOffHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, behindCameraExplorer, relief,
                                          lowSunLayout, godRaysOnOptions, probeWidth, probeHeight, behindOnHdr);
    const double behindCameraMaximumDelta = computeMaximumAbsoluteChannelDelta(behindOnHdr, behindOffHdr);
    behindCameraOk &= !renderer.telemetry().epipolarGodRaysActive && behindCameraMaximumDelta <= 1.0e-6;

    // 3b. Twilight anticrepuscular rays (Issue #738): Sun at +1.8 deg East behind the alpine massif while camera looks
    // directly West toward the antisolar vanishing point. Confirms antisolar projective epipolar mode activates with
    // sparse raymarching, zero NaN/Inf, and measurable converging backscattered shafts while daytime +11.2 deg stays
    // off.
    const glm::dvec3 twilightSunDirectionUnit = glm::normalize(glm::dvec3{0.9995, 0.0314, 0.0});
    const render::world::SpaceSkyLayout twilightSunLayout = makeDirectionalSunSkyLayout(twilightSunDirectionUnit);
    auto anticrepuscularOnOptions = godRaysOnOptions;
    anticrepuscularOnOptions.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction = {1800.0f, 1200.0f, 0.45f,
                                                                                         0.0018f};
    auto anticrepuscularOffOptions = anticrepuscularOnOptions;
    anticrepuscularOffOptions.enableEpipolarGodRays = false;
    LinearHdrImage anticrepuscularWarmupHdr{};
    LinearHdrImage anticrepuscularOffHdr{};
    LinearHdrImage anticrepuscularOnHdr{};
    bool anticrepuscularOk =
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, behindCameraExplorer, relief,
                                          twilightSunLayout, anticrepuscularOffOptions, probeWidth, probeHeight,
                                          anticrepuscularWarmupHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, behindCameraExplorer, relief,
                                          twilightSunLayout, anticrepuscularOffOptions, probeWidth, probeHeight,
                                          anticrepuscularOffHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, behindCameraExplorer, relief,
                                          twilightSunLayout, anticrepuscularOnOptions, probeWidth, probeHeight,
                                          anticrepuscularOnHdr);
    const auto anticrepuscularTelemetry = renderer.epipolarGodRaysRenderer().readbackTelemetrySynchronously();
    const double anticrepuscularSkyDelta =
        computeMeanLuminanceDeltaInBox(anticrepuscularOnHdr, anticrepuscularOffHdr, 80U, 20U, 480U, 150U);
    anticrepuscularOk &= anticrepuscularTelemetry.epipolarGodRaysActive && anticrepuscularOnHdr.notANumberCount == 0U &&
                         anticrepuscularOnHdr.infinityCount == 0U && anticrepuscularSkyDelta > 0.0005 &&
                         anticrepuscularTelemetry.epipolarRaymarchedSampleFraction > 0.05 &&
                         anticrepuscularTelemetry.epipolarRaymarchedSampleFraction < 0.35;

    // 4. Total solar eclipse dimming (Moon aligned along observer->Sun ray so parallax places observer in full umbra).
    const double inversePlanetRadius = 1.0 / epipolarTestPlanetRadiusMeters;
    const glm::dvec3 observerWorldCenterMeters{0.0, epipolarTestPlanetRadiusMeters + 335.0, 0.0};
    const glm::dvec3 sunCenterWorldMeters = observerWorldCenterMeters + lowSunDirectionUnit * 1.496e11;
    const glm::dvec3 moonCenterWorldMeters = observerWorldCenterMeters + lowSunDirectionUnit * 3.84e8;
    render::world::SpaceSkyLayout totalEclipseLayout = lowSunLayout;
    totalEclipseLayout.solarDiscAndEclipseModes.w = 1.0f;
    totalEclipseLayout.eclipseGeometry.sunCenterAndRadius = {
        static_cast<float>(sunCenterWorldMeters.x * inversePlanetRadius),
        static_cast<float>(sunCenterWorldMeters.y * inversePlanetRadius),
        static_cast<float>(sunCenterWorldMeters.z * inversePlanetRadius),
        static_cast<float>(6.96e8 * inversePlanetRadius),
    };
    totalEclipseLayout.eclipseGeometry.moonCenterAndRadius = {
        static_cast<float>(moonCenterWorldMeters.x * inversePlanetRadius),
        static_cast<float>(moonCenterWorldMeters.y * inversePlanetRadius),
        static_cast<float>(moonCenterWorldMeters.z * inversePlanetRadius),
        static_cast<float>(2.60e6 * inversePlanetRadius),
    };
    LinearHdrImage eclipseOffHdr{};
    LinearHdrImage eclipseOnHdr{};
    bool totalEclipseOk =
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief,
                                          totalEclipseLayout, godRaysOffOptions, probeWidth, probeHeight,
                                          eclipseOffHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief,
                                          totalEclipseLayout, godRaysOnOptions, probeWidth, probeHeight, eclipseOnHdr);
    const double eclipseShaftDelta =
        computeMeanLuminanceDeltaInBox(eclipseOnHdr, eclipseOffHdr, 390U, 105U, 160U, 110U);
    totalEclipseOk &= eclipseOnHdr.notANumberCount == 0U && eclipseOnHdr.infinityCount == 0U &&
                      eclipseShaftDelta <= std::max(sunlitPassDelta * 0.02, 5.0e-4);

    // 5. Airless/vacuum world & clay geometry mode skip cleanly (0.0 contribution, inactive).
    auto vacuumOptions = godRaysOnOptions;
    vacuumOptions.surfaceAtmosphericPressureScale = 0.0f;
    vacuumOptions.atmosphericOptics = {};
    auto vacuumOffOptions = vacuumOptions;
    vacuumOffOptions.enableEpipolarGodRays = false;
    LinearHdrImage vacuumOffHdr{};
    LinearHdrImage vacuumOnHdr{};
    bool vacuumOk =
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief, lowSunLayout,
                                          vacuumOffOptions, probeWidth, probeHeight, vacuumOffHdr) &&
        renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief, lowSunLayout,
                                          vacuumOptions, probeWidth, probeHeight, vacuumOnHdr);
    vacuumOk &= !renderer.telemetry().epipolarGodRaysActive &&
                computeMaximumAbsoluteChannelDelta(vacuumOnHdr, vacuumOffHdr) <= 1.0e-6;

    auto clayOptions = godRaysOnOptions;
    clayOptions.clayGeometryMode = true;
    LinearHdrImage clayHdr{};
    bool clayOk = renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer, relief,
                                                    lowSunLayout, clayOptions, probeWidth, probeHeight, clayHdr);
    clayOk &=
        !renderer.telemetry().epipolarGodRaysActive && clayHdr.notANumberCount == 0U && clayHdr.infinityCount == 0U;

    // 6. DRS 75% and 60% viewports inside 1280x720 backing targets -> strictly zero epipolar texture reallocations!
    bool dynamicScaleZeroReallocationPassed = true;
    for (const float scale : {1.00f, 0.75f, 0.60f}) {
        auto drsOptions = godRaysOnOptions;
        drsOptions.temporalSuperResolution = {
            .mode = render::temporalSuperResolution::TemporalResolutionMode::FixedScale,
            .fixedRenderScale = scale,
            .sharpeningStrength = render::temporalSuperResolution::defaultTemporalSharpeningStrength,
        };
        LinearHdrImage drsHdr{};
        const bool drsDrawn = renderEpipolarFrameAndDownloadHdr(graphicsDevice, renderer, skyTextures, alpineExplorer,
                                                                relief, lowSunLayout, drsOptions, 1280U, 720U, drsHdr);
        dynamicScaleZeroReallocationPassed &=
            drsDrawn && drsHdr.notANumberCount == 0U && drsHdr.infinityCount == 0U &&
            renderer.telemetry().epipolarGodRaysActive &&
            renderer.epipolarGodRaysRenderer().textureAllocationCount() == initialAllocationCount &&
            renderer.epipolarGodRaysRenderer().allocatedGpuBytes() == allocatedBytes;
    }

    // 7. 1280x720 Metal GPU timing check (~0.25 ms target, < 0.45 ms budget; relaxed under MTL_DEBUG_LAYER=1).
    const double gpuMilliseconds = measureEpipolar1280x720GpuMilliseconds(graphicsDevice, renderer, alpineExplorer,
                                                                          relief, lowSunLayout, godRaysOnOptions);
    const char* metalDebugLayerValue = std::getenv("MTL_DEBUG_LAYER");
    const bool metalValidationActive =
        graphicsDevice.gpuValidationEnabled() || (metalDebugLayerValue != nullptr && metalDebugLayerValue[0] == '1');
    const double performanceBudgetMilliseconds = metalValidationActive ? 0.90 : 0.45;
    const bool timingOk = gpuMilliseconds < performanceBudgetMilliseconds;

    std::printf("[epipolar-god-rays] offScreen=%d (delta=%.4f sparse=%.1f%%) behindSkip=%d (maxDiff=%.6f) "
                "anticrepuscular=%d (delta=%.4f sparse=%.1f%%) eclipse=%d (delta=%.5f) vacuum=%d clay=%d "
                "drsZeroRealloc=%d (allocs=%u) gpu1280x720=%.3fms (budget<%.2fms=%d validation=%d)\n",
                offScreenOk ? 1 : 0, offScreenDelta, offScreenTelemetry.epipolarRaymarchedSampleFraction * 100.0,
                behindCameraOk ? 1 : 0, behindCameraMaximumDelta, anticrepuscularOk ? 1 : 0, anticrepuscularSkyDelta,
                anticrepuscularTelemetry.epipolarRaymarchedSampleFraction * 100.0, totalEclipseOk ? 1 : 0,
                eclipseShaftDelta, vacuumOk ? 1 : 0, clayOk ? 1 : 0, dynamicScaleZeroReallocationPassed ? 1 : 0,
                renderer.epipolarGodRaysRenderer().textureAllocationCount(), gpuMilliseconds,
                performanceBudgetMilliseconds, timingOk ? 1 : 0, metalValidationActive ? 1 : 0);

    renderer.release();
    skyTextures.release();
    return zeroNanInfOnScreen && sparseFractionOk && shaftContrastOk && zeroSilhouetteBleedOk && offScreenOk &&
           behindCameraOk && anticrepuscularOk && totalEclipseOk && vacuumOk && clayOk &&
           dynamicScaleZeroReallocationPassed && timingOk;
}

} // namespace derivean::application::test
