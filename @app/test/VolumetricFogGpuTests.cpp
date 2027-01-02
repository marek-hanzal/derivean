// Cohesion note (680 lines): headless real-GPU contract verification suite for Issue #622 (Frostbite / Wronski
// Exponential-Depth 160x90x64 RGBA16F 3D Froxel Volumetric Fog & God Rays): verifies embedded shaders, STBN 64^3
// spatiotemporal stratification, Jendersie & d'Eon HG+Draine phase normalization, Alduchov & Eskridge Magnus dew point,
// zero-VRAM/zero-cost vacuum & clay skip, DRS-invariant 14.3 MiB VRAM, river-canyon dew-point fog & wind-advected
// wisps, sunlit & moonlight god rays, local dynamic lights (red flare, flashlight cone, lightning segment), STBN
// temporal reprojection & teleport invalidation, GPU histogram auto-exposure in fog, zero NaN/Inf, and 1280x720 GPU
// frame-time measurement.
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/fn/BuildSpatiotemporalBlueNoiseVolume.hpp"
#include "volumetric-fog/service/VolumetricFogRenderer.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double volumetricFogTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] bool verifyEmbeddedVolumetricFogShaders() {
    constexpr std::array<engine::stringIdentifier::CompileTimeStringIdentifier, 3U> requiredShaders{{
        "shader/volumetric-fog/InjectVolumetricFogFroxels.comp",
        "shader/volumetric-fog/IntegrateVolumetricFogFroxels.comp",
        "shader/volumetric-fog/ApplyVolumetricFog.frag",
    }};
    for (const auto& identifier : requiredShaders) {
        if (render::findEmbeddedRenderResourceByIdentifier(identifier.identifier).isEmpty()) {
            std::fprintf(stderr, "[volumetric-fog] Missing embedded shader: %.*s\n",
                         static_cast<int>(identifier.debugTextView().size()), identifier.debugTextView().data());
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyAnalyticalPhaseAndDewPointAndSpatiotemporalBlueNoiseContracts() {
    using namespace render::volumetricFog;

    const auto evaluateDraine = [](double cosineAngle, double asymmetry, double shape) noexcept -> double {
        const double squaredAsymmetry = asymmetry * asymmetry;
        const double base = std::max(1.0 + squaredAsymmetry - 2.0 * asymmetry * cosineAngle, 1.0e-9);
        const double normalization = 1.0 + shape * (1.0 + 2.0 * squaredAsymmetry) / 3.0;
        return (1.0 / (4.0 * std::numbers::pi)) * ((1.0 - squaredAsymmetry) / (base * std::sqrt(base))) *
               ((1.0 + shape * cosineAngle * cosineAngle) / normalization);
    };
    const auto evaluateHenyeyGreensteinDraine = [&](double cosineAngle, double diameterMicrometers) noexcept -> double {
        const double henyeyGreensteinAsymmetry = std::exp(-0.0990567 / (diameterMicrometers - 1.67154));
        const double draineAsymmetry =
            std::clamp(std::exp(-2.20679 / (diameterMicrometers + 3.91029)) - 0.428934, -0.95, 0.95);
        const double draineShape = std::max(std::exp(3.62489 - 8.29288 / (diameterMicrometers + 5.52825)), 0.0);
        const double draineWeight =
            std::clamp(std::exp(-0.599085 / (diameterMicrometers - 0.641583)) - 0.665888, 0.0, 1.0);
        return (1.0 - draineWeight) * evaluateDraine(cosineAngle, henyeyGreensteinAsymmetry, 0.0) +
               draineWeight * evaluateDraine(cosineAngle, draineAsymmetry, draineShape);
    };
    bool phaseNormalized = true;
    for (const double diameter : {6.0, 10.0, 20.0, 40.0}) {
        // Use cosine substitution mu = cos(theta) (theta in [0, pi]) so sharp forward diffraction peaks near mu = 1
        // are resolved with high angular density (sin(theta) dtheta = -dmu).
        constexpr int quadratureBins = 32768;
        double solidAngleIntegral = 0.0;
        const double deltaTheta = std::numbers::pi / static_cast<double>(quadratureBins);
        for (int index = 0; index < quadratureBins; ++index) {
            const double theta = (static_cast<double>(index) + 0.5) * deltaTheta;
            solidAngleIntegral += evaluateHenyeyGreensteinDraine(std::cos(theta), diameter) *
                                  (2.0 * std::numbers::pi * std::sin(theta) * deltaTheta);
        }
        const double forwardPeak = evaluateHenyeyGreensteinDraine(0.99, diameter);
        const double sideScatter = evaluateHenyeyGreensteinDraine(0.0, diameter);
        phaseNormalized &= std::abs(solidAngleIntegral - 1.0) < 1.0e-4 && forwardPeak > sideScatter * 12.0;
    }

    const auto dewPointCelsius = [](double temperatureCelsius, double relativeHumidity) noexcept -> double {
        const double clampedTemperatureCelsius = std::clamp(temperatureCelsius, -40.0, 50.0);
        const double gamma =
            std::log(relativeHumidity) + (17.625 * clampedTemperatureCelsius) / (243.04 + clampedTemperatureCelsius);
        return (243.04 * gamma) / (17.625 - gamma);
    };
    const double cryogenicAirCelsius = -53.0;
    const double cryogenicClampedCelsius = std::clamp(cryogenicAirCelsius, -40.0, 50.0);
    const double cryogenicDewPointDepression = cryogenicClampedCelsius - dewPointCelsius(cryogenicAirCelsius, 0.25);
    const double cryogenicTaperArgument = std::clamp((cryogenicAirCelsius - (-42.0)) / ((-34.0) - (-42.0)), 0.0, 1.0);
    const double cryogenicCondensationTaper =
        cryogenicTaperArgument * cryogenicTaperArgument * (3.0 - 2.0 * cryogenicTaperArgument);
    const bool dewPointValid =
        std::abs(dewPointCelsius(20.0, 0.50) - 9.27) < 0.08 && std::abs(dewPointCelsius(10.0, 1.00) - 10.0) < 1.0e-5 &&
        dewPointCelsius(12.0, 0.96) > 11.0 && cryogenicDewPointDepression > 10.0 && cryogenicCondensationTaper == 0.0;

    const std::vector<std::uint8_t> blueNoiseBytes = buildSpatiotemporalBlueNoiseVolumeBytes();
    double sumNormalized = 0.0;
    double consecutiveDifferenceSum = 0.0;
    std::uint8_t minimumValue = 255U;
    std::uint8_t maximumValue = 0U;
    for (const std::uint8_t value : blueNoiseBytes) {
        sumNormalized += static_cast<double>(value) / 255.0;
        minimumValue = std::min(minimumValue, value);
        maximumValue = std::max(maximumValue, value);
    }
    constexpr std::size_t sliceSize = spatiotemporalBlueNoiseDimension * spatiotemporalBlueNoiseDimension;
    for (std::size_t texel = 0U; texel < sliceSize; ++texel) {
        consecutiveDifferenceSum += std::abs(static_cast<double>(blueNoiseBytes[texel]) -
                                             static_cast<double>(blueNoiseBytes[sliceSize + texel])) /
                                    255.0;
    }
    const double meanValue = sumNormalized / static_cast<double>(blueNoiseBytes.size());
    const double meanTemporalStep = consecutiveDifferenceSum / static_cast<double>(sliceSize);
    const bool spatiotemporalBlueNoiseValid = blueNoiseBytes.size() == spatiotemporalBlueNoiseVolumeBytes &&
                                              minimumValue == 0U && maximumValue == 255U &&
                                              std::abs(meanValue - 0.5) < 0.015 && meanTemporalStep > 0.35;
    if (!phaseNormalized || !dewPointValid || !spatiotemporalBlueNoiseValid) {
        std::fprintf(stderr,
                     "[volumetric-fog] analytical check failed: phase=%d dewPoint=%d blueNoise=%d (mean=%.4f "
                     "step=%.4f)\n",
                     phaseNormalized ? 1 : 0, dewPointValid ? 1 : 0, spatiotemporalBlueNoiseValid ? 1 : 0, meanValue,
                     meanTemporalStep);
    }
    return phaseNormalized && dewPointValid && spatiotemporalBlueNoiseValid;
}

struct CapturedFogSurfaceStatistics {
    PatchColorStatistics patchColor{};
    std::uint64_t notANumberCount = 0U;
    std::uint64_t infinityCount = 0U;
    std::vector<std::uint8_t> rgbPixels{};
};

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildFoggyRiverCanyonRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, volumetricFogTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 622U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = volumetricFogTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = true;
    planetary->cellElevationsMeters.resize(cellCount, 292.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 276.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.34f, 0.27f, 0.21f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.45f);
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 6.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 290.0);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.58f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.35f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(292.0);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(292.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 622U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    const auto anchor = makeTestSurfaceExplorer(true, 322.0, 0.5 * std::numbers::pi, 0.0, {0.0, 0.0});
    auto canyonOverlay = buildSyntheticSurfaceRelief(
        anchor, volumetricFogTestPlanetRadiusMeters, 8.0, 256U, revision,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double canyonWallLeft =
                180.0 * std::exp(-((eastMeters - 180.0) * (eastMeters - 180.0)) / (2.0 * 60.0 * 60.0)) *
                (1.0 / (1.0 + std::exp((southMeters + 34.0) * 0.05)));
            const double canyonWallRight =
                155.0 * std::exp(-((eastMeters - 310.0) * (eastMeters - 310.0)) / (2.0 * 75.0 * 75.0)) *
                (1.0 / (1.0 + std::exp((-southMeters + 46.0) * 0.05)));
            const double riverTrough = 14.0 * std::exp(-(southMeters * southMeters) / (2.0 * 24.0 * 24.0));
            elevationMetersOut = 296.0 - riverTrough + canyonWallLeft + canyonWallRight;
            temperatureKelvinOut = 276.0f;
            matteAlbedoOut = {0.34f, 0.27f, 0.21f};
        });
    if (canyonOverlay.localFlow != nullptr) {
        auto mutableFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*canyonOverlay.localFlow);
        mutableFlow->fluidKind = SurfaceFlowFluidKind::Water;
        mutableFlow->ambientOnly = false;
        mutableFlow->hasActiveMobileFlow = true;
        const std::uint32_t side = mutableFlow->gridSideCells;
        const std::size_t totalCells = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        mutableFlow->mobileDepthMeters.assign(totalCells, 0.0f);
        mutableFlow->bulkTemperatureKelvin.assign(totalCells, 289.0f);
        mutableFlow->liquidMassFraction.assign(totalCells, 1.0f);
        mutableFlow->initialWaterMask.assign(totalCells, 0U);
        for (std::uint32_t row = 0U; row < side; ++row) {
            const double southMeters =
                (static_cast<double>(row) + 0.5) * mutableFlow->cellSpacingMeters - mutableFlow->halfExtentMeters;
            if (std::abs(southMeters) <= 28.0) {
                for (std::uint32_t column = 0U; column < side; ++column) {
                    const std::size_t index = static_cast<std::size_t>(row) * side + column;
                    mutableFlow->mobileDepthMeters[index] = 4.2f;
                    mutableFlow->temperatureKelvin[index] = 277.0f;
                    mutableFlow->initialWaterMask[index] = 1U;
                }
            }
        }
        relief.localFlow = std::move(mutableFlow);
    }
    return relief;
}

[[nodiscard]] render::world::PlanetSurfaceDrawOptions makeFogAtmosphereOptions(bool enableFog) noexcept {
    render::world::PlanetSurfaceDrawOptions options{};
    options.allowProgressiveChunkStreaming = false;
    options.allowStaggeredClipmapReset = false;
    options.clayGeometryMode = false;
    options.enableVolumetricFroxelFog = enableFog;
    options.enableEpipolarGodRays = false;
    options.volumetricFogDensityMultiplier = 1.8f;
    options.surfaceAtmosphericPressureScale = 1.0f;
    options.atmosphericScaleHeightMeters = 8400.0f;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.localWindAndShelterParameters = {4.8f, 1.4f, 0.90f, 0.92f};
    options.atmosphericOptics = render::world::resolveAtmosphericOpticalUniforms(1.0f, {});
    options.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight = {0.038f, 0.035f, 0.032f, 0.25f};
    options.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.w = 0.78f;
    return options;
}

[[nodiscard]] bool renderFogFrame(render::device::GraphicsDevice& graphicsDevice,
                                  render::world::PlanetSurfaceRenderer& renderer,
                                  const render::world::SpaceSkyTextures& skyTextures,
                                  const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                  const engine::surfaceExplorer::SurfaceRelief& relief,
                                  const render::world::SpaceSkyLayout& skyLayout,
                                  const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels,
                                  std::uint32_t heightPixels, CapturedFogSurfaceStatistics& statisticsOut) {
    statisticsOut = {};
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto surface = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                    return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                         volumetricFogTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                         &relief, options);
                                });
    renderer.finishSubmission(static_cast<bool>(surface));
    if (!surface) {
        return false;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    const auto highDynamicRangeAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), widthPixels, heightPixels, "volumetricFogHighDynamicRange");
    statisticsOut.notANumberCount = highDynamicRangeAudit.notANumberPixelCount;
    statisticsOut.infinityCount = highDynamicRangeAudit.infinityPixelCount;
    statisticsOut.patchColor =
        measureSurfacePatchColor(*surface, 0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels));
    const std::size_t rowByteCount = static_cast<std::size_t>(widthPixels) * 3U;
    statisticsOut.rgbPixels.resize(rowByteCount * static_cast<std::size_t>(heightPixels));
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        const auto* sourceRow =
            static_cast<const std::uint8_t*>(surface->pixels) + static_cast<std::size_t>(row) * surface->pitch;
        std::copy_n(sourceRow, rowByteCount,
                    statisticsOut.rgbPixels.data() + static_cast<std::size_t>(row) * rowByteCount);
    }
    return true;
}

[[nodiscard]] double computeMeanAbsoluteRgbDelta(const CapturedFogSurfaceStatistics& first,
                                                 const CapturedFogSurfaceStatistics& second) noexcept {
    if (first.rgbPixels.size() != second.rgbPixels.size() || first.rgbPixels.empty()) {
        return 1.0;
    }
    double totalDelta = 0.0;
    for (std::size_t index = 0U; index < first.rgbPixels.size(); ++index) {
        totalDelta +=
            std::abs(static_cast<double>(first.rgbPixels[index]) - static_cast<double>(second.rgbPixels[index]));
    }
    return totalDelta / (255.0 * static_cast<double>(first.rgbPixels.size()));
}

[[nodiscard]] double measureVolumetricFog1280x720GpuMilliseconds(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options) {
    constexpr std::uint32_t benchmarkWidth = 1280U;
    constexpr std::uint32_t benchmarkHeight = 720U;
    CapturedFogSurfaceStatistics warmupStatistics{};
    if (!renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout, options, benchmarkWidth,
                        benchmarkHeight, warmupStatistics)) {
        return 999.0;
    }

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    const float aspectRatio = static_cast<float>(benchmarkWidth) / static_cast<float>(benchmarkHeight);
    const auto explorerView =
        engine::surfaceExplorer::readSurfaceExplorerView(explorer, volumetricFogTestPlanetRadiusMeters, &relief);
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const float verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    render::world::PlanetSurfaceUniforms surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        explorer, explorerView, viewUp, volumetricFogTestPlanetRadiusMeters, aspectRatio, verticalFieldOfView,
        skyLayout, options, renderer.lastCameraExposureScale());
    surfaceUniforms.linearHdrOutput = 1.0f;
    surfaceUniforms.surfaceClipmap = renderer.surfaceLightingClipmap().uniforms();
    const render::visibilityBuffer::VisibilityCameraFrameUniforms cameraFrame =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, benchmarkWidth, benchmarkHeight, std::nullopt);
    const glm::vec3 forwardChartUnit = glm::normalize(glm::vec3(explorerView.look));
    const std::array<render::volumetricFog::VolumetricFogLocalLight, 1U> benchmarkLocalLights{{
        render::volumetricFog::VolumetricFogLocalLight{
            .positionStartAndRangeMeters = {forwardChartUnit * 18.0f + glm::vec3{0.0f, 1.0f, 0.0f}, 48.0f},
            .positionEndAndCoreRadiusMeters = {forwardChartUnit * 18.0f + glm::vec3{0.0f, 1.0f, 0.0f}, 0.6f},
            .radianceColorAndLightKind = {420.0f, 180.0f, 75.0f,
                                          render::volumetricFog::volumetricFogLocalLightKindPoint},
            .spotDirectionAndInnerCosine = {0.0f, 1.0f, 0.0f, 0.0f},
            .spotOuterCosineAndScatteringParameters = {0.0f, 8.0f, 1.4f, 0.0f},
        },
    }};
    auto& fogRenderer = renderer.volumetricFogRenderer();
    const auto buildInputs = [&](SDL_GPUCommandBuffer* commandBuffer) {
        return render::volumetricFog::VolumetricFogPassInputs{
            .commandBuffer = commandBuffer,
            .activeSceneColorTarget = renderer.filmicPostProcess().hdrSceneTexture(),
            .sceneDepthTexture = graphicsDevice.depthTexture(),
            .destinationColorFormat = renderer.filmicPostProcess().hdrSceneFormat(),
            .targetWidthPixels = benchmarkWidth,
            .targetHeightPixels = benchmarkHeight,
            .cameraFrameUniforms = &cameraFrame,
            .unjitteredSurfaceUniforms = &surfaceUniforms,
            .virtualShadowMapUniforms = renderer.virtualShadowMapRenderer().isActiveForCurrentFrame()
                                            ? &renderer.virtualShadowMapRenderer().currentUniforms()
                                            : nullptr,
            .explorer = &explorer,
            .explorerView = &explorerView,
            .planetRadiusMeters = volumetricFogTestPlanetRadiusMeters,
            .frameIdentity = renderer.sparseSignedDistanceRenderer().activeFrameIdentity(),
            .volumetricCloudShapeTexture = renderer.volumetricCloudNoiseTextures().shapeVolumeTexture(),
            .volumetricCloudDetailTexture = renderer.volumetricCloudNoiseTextures().detailVolumeTexture(),
            .volumetricCloudNoiseSampler = renderer.volumetricCloudNoiseTextures().volumeSampler(),
            .sparseSignedDistanceBrickAtlasTexture = renderer.sparseSignedDistanceRenderer().brickAtlasTexture(),
            .sparseSignedDistanceIndirectionTexture =
                renderer.sparseSignedDistanceRenderer().indirectionClipmapTexture(),
            .columnContextClipmapBuffer = renderer.sparseSignedDistanceRenderer().columnContextClipmapBuffer(),
            .sparseSignedDistanceGridStateBuffer = renderer.sparseSignedDistanceRenderer().gridStateStorageBuffer(),
            .virtualShadowPhysicalAtlasTexture = renderer.virtualShadowMapRenderer().physicalPagePoolTexture(),
            .virtualShadowPageTableBuffer = renderer.virtualShadowMapRenderer().virtualPageTableBuffer(),
            .surfaceLightingClipmapHeightTexture = renderer.surfaceLightingClipmap().heightEmissionTexture(),
            .surfaceLightingClipmapIndirectTexture = renderer.surfaceLightingClipmap().indirectIrradianceTexture(),
            .surfaceLightingClipmapSampler = renderer.surfaceLightingClipmap().sampler(),
            .atmosphereDirectTransmittanceTexture = renderer.atmosphereLookupTextures().directTransmittanceTexture(),
            .radianceCascadesIndirectTexture = renderer.radianceCascadesRenderer().outputTexture(),
            .hierarchicalDepthPyramidTexture = renderer.visibilityBufferRenderer().hiZPyramidTexture(),
            .hierarchicalDepthPyramidMipCount = renderer.visibilityBufferRenderer().hiZPyramidMipCount(),
            .auroraAmbientIrradianceBuffer = renderer.auroraAirglowRenderer().ambientIrradianceLobesBufferOrFallback(),
            .volumetricBeerShadowBuffer = renderer.volumetricShadowMapRenderer().shadowMapStorageBuffer(),
            .explicitLocalLights = benchmarkLocalLights,
            .densityMultiplier = options.volumetricFogDensityMultiplier,
            .sparseSignedDistanceActive = renderer.sparseSignedDistanceRenderer().isActiveForCurrentFrame(),
            .columnContextClipmapActive = renderer.sparseSignedDistanceRenderer().hasValidColumnContextClipmap(),
            .virtualShadowMapActive = renderer.virtualShadowMapRenderer().isActiveForCurrentFrame(),
            .surfaceClipmapActive = renderer.surfaceLightingClipmap().heightEmissionTexture() != nullptr &&
                                    renderer.surfaceLightingClipmap().indirectIrradianceTexture() != nullptr,
            .atmosphereTransmittanceLookupActive =
                renderer.atmosphereLookupTextures().directTransmittanceTexture() != nullptr,
            .radianceCascadesActive = renderer.radianceCascadesRenderer().outputTexture() != nullptr,
            .auroraAmbientActive = renderer.auroraAirglowRenderer().isActiveForCurrentFrame(),
            .useLinearHdrPipeline = true,
            .clayGeometryMode = false,
            .enableVolumetricFog = true,
        };
    };

    {
        SDL_GPUCommandBuffer* warmupCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int index = 0; index < 8; ++index) {
            const auto passInputs = buildInputs(warmupCommands);
            static_cast<void>(fogRenderer.prepareAndRecordInjectPass(passInputs));
            static_cast<void>(fogRenderer.recordIntegratePass(warmupCommands));
            static_cast<void>(fogRenderer.recordApplyPass(passInputs));
            fogRenderer.finishSubmission(true);
        }
        static_cast<void>(SDL_SubmitGPUCommandBuffer(warmupCommands));
        SDL_WaitForGPUIdle(gpuDevice);
    }

    constexpr int iterationCount = 16;
    std::array<double, 3U> burstMilliseconds{999.0, 999.0, 999.0};
    for (double& sampleMilliseconds : burstMilliseconds) {
        SDL_GPUCommandBuffer* benchmarkCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int index = 0; index < iterationCount; ++index) {
            const auto passInputs = buildInputs(benchmarkCommands);
            static_cast<void>(fogRenderer.prepareAndRecordInjectPass(passInputs));
            static_cast<void>(fogRenderer.recordIntegratePass(benchmarkCommands));
            static_cast<void>(fogRenderer.recordApplyPass(passInputs));
            fogRenderer.finishSubmission(true);
        }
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
    return burstMilliseconds[1U];
}

} // namespace

bool verifyVolumetricFogGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyEmbeddedVolumetricFogShaders() ||
        !verifyAnalyticalPhaseAndDewPointAndSpatiotemporalBlueNoiseContracts()) {
        return false;
    }

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    const engine::surfaceExplorer::SurfaceRelief relief = buildFoggyRiverCanyonRelief(1ULL);
    const engine::surfaceExplorer::SurfaceExplorer explorer =
        makeTestSurfaceExplorer(true, 10.0, 0.5 * std::numbers::pi, -0.02, {0.0, 0.0});
    const auto explorerView =
        engine::surfaceExplorer::readSurfaceExplorerView(explorer, volumetricFogTestPlanetRadiusMeters, &relief);
    const glm::vec3 forwardChartUnit = glm::normalize(glm::vec3(explorerView.look));
    const glm::dvec3 lowSunWorld =
        glm::normalize(explorer.east * static_cast<double>(forwardChartUnit.x) * 0.96 + explorer.up * 0.24 +
                       explorer.south * (static_cast<double>(forwardChartUnit.z) * 0.96 - 0.14));
    const render::world::SpaceSkyLayout sunlitLayout = makeDirectionalSunSkyLayout(lowSunWorld);

    constexpr std::uint32_t probeWidth = 640U;
    constexpr std::uint32_t probeHeight = 360U;

    // 1. Vacuum world MUST allocate 0 B working VRAM, stay inactive, and match fog-disabled bit-for-bit.
    // Warm up one vacuum frame first so multi-frame Radiance Cascades / VBAO previous-color history is steady across
    // A/B.
    auto vacuumOnOptions = makeFogAtmosphereOptions(true);
    vacuumOnOptions.surfaceAtmosphericPressureScale = 0.0f;
    vacuumOnOptions.atmosphericOptics = {};
    vacuumOnOptions.blueNoiseDitherFrameIndexOverride = 0U;
    auto vacuumOffOptions = vacuumOnOptions;
    vacuumOffOptions.enableVolumetricFroxelFog = false;
    CapturedFogSurfaceStatistics vacuumWarmupStatistics{};
    CapturedFogSurfaceStatistics vacuumOffStatistics{};
    CapturedFogSurfaceStatistics vacuumOnStatistics{};
    bool vacuumPassed = renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                       vacuumOffOptions, probeWidth, probeHeight, vacuumWarmupStatistics) &&
                        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                       vacuumOffOptions, probeWidth, probeHeight, vacuumOffStatistics) &&
                        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                       vacuumOnOptions, probeWidth, probeHeight, vacuumOnStatistics);
    const double vacuumRgbDelta = computeMeanAbsoluteRgbDelta(vacuumOnStatistics, vacuumOffStatistics);
    vacuumPassed &=
        !renderer.telemetry().volumetricFogActive && renderer.volumetricFogRenderer().allocatedGpuBytes() == 0U &&
        renderer.volumetricFogRenderer().telemetry().volumeAllocationCount == 0U && vacuumRgbDelta <= 1.0e-4 &&
        vacuumOnStatistics.notANumberCount == 0U && vacuumOnStatistics.infinityCount == 0U;

    // 2. Atmospheric foggy canyon: allocates canonical ~14.32 MiB once, visibly scatters directional sunlight, 0 NaN.
    const auto fogOffOptions = makeFogAtmosphereOptions(false);
    const auto fogOnOptions = makeFogAtmosphereOptions(true);
    CapturedFogSurfaceStatistics fogOffStatistics{};
    CapturedFogSurfaceStatistics fogOnFrameZeroStatistics{};
    CapturedFogSurfaceStatistics fogOnFrameTwoStatistics{};
    bool fogSunlitPassed = renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                          fogOffOptions, probeWidth, probeHeight, fogOffStatistics) &&
                           renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                          fogOnOptions, probeWidth, probeHeight, fogOnFrameZeroStatistics);
    const bool frameZeroNotReprojected = !renderer.telemetry().volumetricFogTemporalReprojected;
    fogSunlitPassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                      fogOnOptions, probeWidth, probeHeight, fogOnFrameTwoStatistics);
    const bool frameTwoReprojected = renderer.telemetry().volumetricFogTemporalReprojected;
    const std::size_t activeAllocatedBytes = renderer.volumetricFogRenderer().allocatedGpuBytes();
    const double fogSunlitDelta = computeMeanAbsoluteRgbDelta(fogOnFrameTwoStatistics, fogOffStatistics);
    auto tallGroundFogOptions = fogOnOptions;
    tallGroundFogOptions.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w = 0.0080f;
    tallGroundFogOptions.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters = {0.92f, 0.84f, 0.72f, 1200.0f};
    auto shallowGroundFogOptions = tallGroundFogOptions;
    shallowGroundFogOptions.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters.w = 120.0f;
    CapturedFogSurfaceStatistics tallGroundFogStatistics{};
    CapturedFogSurfaceStatistics shallowGroundFogStatistics{};
    renderer.volumetricFogRenderer().invalidateHistory();
    fogSunlitPassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                      tallGroundFogOptions, probeWidth, probeHeight, tallGroundFogStatistics);
    renderer.volumetricFogRenderer().invalidateHistory();
    fogSunlitPassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                      shallowGroundFogOptions, probeWidth, probeHeight, shallowGroundFogStatistics);
    const double groundFogScaleHeightDelta =
        computeMeanAbsoluteRgbDelta(tallGroundFogStatistics, shallowGroundFogStatistics);
    fogSunlitPassed &= renderer.telemetry().volumetricFogActive && frameZeroNotReprojected && frameTwoReprojected &&
                       activeAllocatedBytes >= 14U * 1024U * 1024U && activeAllocatedBytes <= 16U * 1024U * 1024U &&
                       fogSunlitDelta > 0.006 && groundFogScaleHeightDelta > 0.002 &&
                       fogOnFrameTwoStatistics.notANumberCount == 0U && fogOnFrameTwoStatistics.infinityCount == 0U &&
                       tallGroundFogStatistics.notANumberCount == 0U &&
                       shallowGroundFogStatistics.notANumberCount == 0U;

    // 3. Teleport (> 30 m) cleanly invalidates temporal reprojection (zero ghosting).
    engine::surfaceExplorer::SurfaceExplorer teleportedExplorer = explorer;
    teleportedExplorer.chartMeters += glm::dvec2{42.0, 0.0};
    CapturedFogSurfaceStatistics teleportStatistics{};
    bool teleportInvalidationPassed =
        renderFogFrame(graphicsDevice, renderer, skyTextures, teleportedExplorer, relief, sunlitLayout, fogOnOptions,
                       probeWidth, probeHeight, teleportStatistics);
    teleportInvalidationPassed &= !renderer.telemetry().volumetricFogTemporalReprojected &&
                                  teleportStatistics.notANumberCount == 0U && teleportStatistics.infinityCount == 0U;

    // 4. Moonlight God Rays (#785) + Local Dynamic Volumetric Lights (red flare #762, flashlight cone, lightning #742).
    const render::world::SpaceSkyLayout darkNightLayout = makeDirectionalSunSkyLayout({0.0, -1.0, 0.0});
    const glm::dvec3 fullMoonDirection =
        glm::normalize(explorer.east * static_cast<double>(forwardChartUnit.x) * 0.90 + explorer.up * 0.42 +
                       explorer.south * static_cast<double>(forwardChartUnit.z) * 0.90);
    const render::world::SpaceSkyLayout moonlightLayout =
        makeNightMoonSkyLayout(fullMoonDirection, -fullMoonDirection, 384'400'000.0, 1.0f);
    auto nightFogOptions = makeFogAtmosphereOptions(true);
    nightFogOptions.volumetricFogDensityMultiplier = 2.6f;

    CapturedFogSurfaceStatistics nightBaseStatistics{};
    CapturedFogSurfaceStatistics moonlightFogStatistics{};
    renderer.volumetricFogRenderer().invalidateHistory();
    bool moonlightAndLightsPassed =
        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, darkNightLayout, nightFogOptions,
                       probeWidth, probeHeight, nightBaseStatistics);
    renderer.volumetricFogRenderer().invalidateHistory();
    moonlightAndLightsPassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, moonlightLayout,
                                               nightFogOptions, probeWidth, probeHeight, moonlightFogStatistics);
    const double moonlightBlueGain =
        (moonlightFogStatistics.patchColor.meanBlue - nightBaseStatistics.patchColor.meanBlue) / 255.0;

    const glm::vec3 flarePosition = forwardChartUnit * 14.0f + glm::vec3{0.0f, 0.5f, 0.0f};
    const glm::vec3 lightningBottom = forwardChartUnit * 32.0f + glm::vec3{0.0f, -2.0f, 0.0f};
    const glm::vec3 lightningTop = forwardChartUnit * 32.0f + glm::vec3{0.0f, 36.0f, 0.0f};
    const render::volumetricFog::VolumetricFogLocalLight redFlare{
        .positionStartAndRangeMeters = {flarePosition, 52.0f},
        .positionEndAndCoreRadiusMeters = {flarePosition, 0.7f},
        .radianceColorAndLightKind = {950.0f, 55.0f, 20.0f, render::volumetricFog::volumetricFogLocalLightKindPoint},
        .spotDirectionAndInnerCosine = {0.0f, 1.0f, 0.0f, 0.0f},
        .spotOuterCosineAndScatteringParameters = {0.0f, 12.0f, 1.6f, 0.0f},
    };
    const render::volumetricFog::VolumetricFogLocalLight lightningSegment{
        .positionStartAndRangeMeters = {lightningBottom, 95.0f},
        .positionEndAndCoreRadiusMeters = {lightningTop, 1.0f},
        .radianceColorAndLightKind = {280.0f, 420.0f, 1050.0f,
                                      render::volumetricFog::volumetricFogLocalLightKindLineSegment},
        .spotDirectionAndInnerCosine = {0.0f, 1.0f, 0.0f, 0.0f},
        .spotOuterCosineAndScatteringParameters = {0.0f, 10.0f, 1.6f, 0.0f},
    };
    const std::array<render::volumetricFog::VolumetricFogLocalLight, 1U> flareList{redFlare};
    const std::array<render::volumetricFog::VolumetricFogLocalLight, 1U> lightningList{lightningSegment};
    auto nightFlareOptions = nightFogOptions;
    nightFlareOptions.volumetricLocalLights = flareList;
    auto nightLightningOptions = nightFogOptions;
    nightLightningOptions.volumetricLocalLights = lightningList;
    auto nightFlashlightOptions = nightFogOptions;
    nightFlashlightOptions.flashlightMode = render::world::SurfaceFlashlightMode::Searchlight;

    CapturedFogSurfaceStatistics nightFlareStatistics{};
    CapturedFogSurfaceStatistics nightLightningStatistics{};
    CapturedFogSurfaceStatistics nightFlashlightStatistics{};
    renderer.volumetricFogRenderer().invalidateHistory();
    moonlightAndLightsPassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, darkNightLayout,
                                               nightFlareOptions, probeWidth, probeHeight, nightFlareStatistics);
    const bool flareCountMatched = renderer.telemetry().volumetricFogActiveLocalLightCount == 1U;
    renderer.volumetricFogRenderer().invalidateHistory();
    moonlightAndLightsPassed &=
        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, darkNightLayout, nightLightningOptions,
                       probeWidth, probeHeight, nightLightningStatistics);
    renderer.volumetricFogRenderer().invalidateHistory();
    moonlightAndLightsPassed &=
        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, darkNightLayout, nightFlashlightOptions,
                       probeWidth, probeHeight, nightFlashlightStatistics);

    const double flareRedGain =
        (nightFlareStatistics.patchColor.meanRed - nightBaseStatistics.patchColor.meanRed) / 255.0;
    const double flareBlueGain =
        (nightFlareStatistics.patchColor.meanBlue - nightBaseStatistics.patchColor.meanBlue) / 255.0;
    const double lightningBlueGain =
        (nightLightningStatistics.patchColor.meanBlue - nightBaseStatistics.patchColor.meanBlue) / 255.0;
    const double flashlightLuminanceGain =
        (nightFlashlightStatistics.patchColor.meanLuminance - nightBaseStatistics.patchColor.meanLuminance) / 255.0;
    moonlightAndLightsPassed &=
        flareCountMatched && moonlightBlueGain > 0.002 && flareRedGain > 0.006 && flareRedGain > flareBlueGain * 2.0 &&
        lightningBlueGain > 0.004 && flashlightLuminanceGain > 0.003 && moonlightFogStatistics.notANumberCount == 0U &&
        nightFlareStatistics.notANumberCount == 0U && nightLightningStatistics.notANumberCount == 0U &&
        nightFlashlightStatistics.notANumberCount == 0U;

    // 5. Clay geometry mode skips fog cleanly; DRS 100%/75%/60% triggers zero 3D volume reallocations.
    auto clayOptions = fogOnOptions;
    clayOptions.clayGeometryMode = true;
    CapturedFogSurfaceStatistics clayStatistics{};
    bool clayAndDynamicResolutionPassed =
        renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout, clayOptions, probeWidth,
                       probeHeight, clayStatistics);
    clayAndDynamicResolutionPassed &= !renderer.telemetry().volumetricFogActive;
    for (const float scale : {1.0f, 0.75f, 0.60f}) {
        auto dynamicResolutionOptions = fogOnOptions;
        dynamicResolutionOptions.temporalSuperResolution.mode =
            render::temporalSuperResolution::TemporalResolutionMode::FixedScale;
        dynamicResolutionOptions.temporalSuperResolution.fixedRenderScale = scale;
        CapturedFogSurfaceStatistics dynamicResolutionStatistics{};
        clayAndDynamicResolutionPassed &=
            renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                           dynamicResolutionOptions, probeWidth, probeHeight, dynamicResolutionStatistics);
        clayAndDynamicResolutionPassed &=
            dynamicResolutionStatistics.notANumberCount == 0U && dynamicResolutionStatistics.infinityCount == 0U;
    }
    clayAndDynamicResolutionPassed &= renderer.volumetricFogRenderer().telemetry().volumeAllocationCount == 1U &&
                                      renderer.volumetricFogRenderer().allocatedGpuBytes() == activeAllocatedBytes;

    // 6. GPU histogram auto-exposure in foggy shadowed canyon adapts cleanly without NaN/Inf.
    auto autoExposureOptions = fogOnOptions;
    autoExposureOptions.enableGpuHistogramAutoExposure = true;
    autoExposureOptions.exposureAdaptationDeltaSeconds = 0.25f;
    CapturedFogSurfaceStatistics autoExposureStatistics{};
    bool autoExposurePassed = true;
    for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
        autoExposurePassed &= renderFogFrame(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout,
                                             autoExposureOptions, probeWidth, probeHeight, autoExposureStatistics);
        autoExposurePassed &=
            autoExposureStatistics.notANumberCount == 0U && autoExposureStatistics.infinityCount == 0U;
    }

    // 7. 1280x720 steady-state 3-pass Metal GPU timing gate.
    const double medianGpuMilliseconds = measureVolumetricFog1280x720GpuMilliseconds(
        graphicsDevice, renderer, skyTextures, explorer, relief, sunlitLayout, fogOnOptions);
    const bool timingPassed = std::isfinite(medianGpuMilliseconds) && medianGpuMilliseconds <= 1.25;

    std::printf(
        "[volumetric-fog] vacuum=%d sunlitFog=%d (delta=%.4f scaleHeightDelta=%.4f vram=%.2fMiB) teleportReset=%d "
        "moonAndLights=%d (moonBlue=%.4f flareRed=%.4f lightningBlue=%.4f flashlightLuminance=%.4f) "
        "clayDynamicResolution=%d (allocations=%u) autoExposure=%d gpu1280x720=%.3fms\n",
        vacuumPassed ? 1 : 0, fogSunlitPassed ? 1 : 0, fogSunlitDelta, groundFogScaleHeightDelta,
        static_cast<double>(activeAllocatedBytes) / (1024.0 * 1024.0), teleportInvalidationPassed ? 1 : 0,
        moonlightAndLightsPassed ? 1 : 0, moonlightBlueGain, flareRedGain, lightningBlueGain, flashlightLuminanceGain,
        clayAndDynamicResolutionPassed ? 1 : 0, renderer.volumetricFogRenderer().telemetry().volumeAllocationCount,
        autoExposurePassed ? 1 : 0, medianGpuMilliseconds);

    renderer.release();
    skyTextures.release();
    return vacuumPassed && fogSunlitPassed && teleportInvalidationPassed && moonlightAndLightsPassed &&
           clayAndDynamicResolutionPassed && autoExposurePassed && timingPassed;
}

} // namespace derivean::application::test
