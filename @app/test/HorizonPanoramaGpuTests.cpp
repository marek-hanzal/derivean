// Cohesive GPU contract suite for Issue #711 (Horizon Panoramic Cache 50-250 km; 633 lines): verifies authoritative
// Seed 42 mountain summit silhouettes with zero NaN/Inf, amortized 1/12-slice GPU budget (<0.15 ms) and bit-exact
// 12-frame convergence, seamless 45-55 km live-terrain handoff (zero black band / inverted depth), and
// ocean/night/eclipse.
#include "GpuContractTests.hpp"

#include "HorizonPanoramaGpuTestHelpers.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/fn/BuildHorizonPanoramaUniforms.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/service/PlanetControl.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr std::uint32_t testFrameWidthPixels = 320U;
constexpr std::uint32_t testFrameHeightPixels = 200U;

[[nodiscard]] render::world::PlanetSurfaceDrawOptions makeEarthClearAtmosphereOptions(
    bool allowProgressiveStreaming) noexcept {
    using namespace simulation::columnAtmosphere;
    const double surfaceArea = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (surfaceArea / gravity);
    PlanetAtmosphereState atmosphere{};
    atmosphere.atmosphericNitrogenMassKilograms = 0.78 * massPerBar;
    atmosphere.atmosphericCarbonDioxideMassKilograms = 0.22 * massPerBar;
    atmosphere.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(atmosphere, gravity, surfaceArea, 288.0, 0.08);
    auto optics = render::world::computeAtmosphericOpticalUniformsFromPlanet(atmosphere, gravity, 288.0);
    optics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    render::world::PlanetSurfaceDrawOptions options{};
    options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale =
        static_cast<float>(atmosphere.surfacePressurePascals / standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphere.scaleHeightMeters);
    options.atmosphericOptics = optics;
    return options;
}

[[nodiscard]] PresentedFrame::Surface renderHorizonTestFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, const render::world::PlanetSurfaceDrawOptions& options,
    std::uint32_t widthPixels = testFrameWidthPixels, std::uint32_t heightPixels = testFrameHeightPixels) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] bool verifySyntheticFiftyKilometerHandoffContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options, double planetRadiusMeters) {
    using namespace render::horizonPanorama;
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    OffscreenGpuReadbackTarget target{};
    if (!target.initialize(graphicsDevice, testFrameWidthPixels, testFrameHeightPixels, true)) {
        return false;
    }

    const float aspectRatio = static_cast<float>(testFrameWidthPixels) / static_cast<float>(testFrameHeightPixels);
    const auto verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, nullptr);
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const float nearPlaneMeters = render::world::planetSurfaceCameraNearPlaneMeters;
    render::world::PlanetSurfaceUniforms surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        explorer, explorerView, viewUp, planetRadiusMeters, aspectRatio, verticalFieldOfView, skyLayout, options, 1.0f);
    surfaceUniforms.linearHdrOutput = 0.0f;
    const auto cameraFrameUniforms = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
        explorerView, viewUp, verticalFieldOfView, aspectRatio, nearPlaneMeters, farPlaneMeters, testFrameWidthPixels,
        testFrameHeightPixels, std::nullopt);

    // Build a synthetic live visibility depth buffer whose exact radial distance sweeps from 50 km at row 110 down to
    // 20 km at row 199 (converting radial distance -> perspective linear view-Z per pixel via rayLength), and cuts off
    // cleanly to 0.0 (sky) above row 110, matching the #717 0-50 km live terrain handoff boundary.
    const std::size_t pixelCount = static_cast<std::size_t>(testFrameWidthPixels) * testFrameHeightPixels;
    std::vector<std::uint32_t> syntheticDepthBits(pixelCount, 0U);
    const auto pixelRayLength = [&](std::uint32_t column, std::uint32_t row) noexcept {
        const float normalizedDeviceX =
            ((static_cast<float>(column) + 0.5f) / static_cast<float>(testFrameWidthPixels)) * 2.0f - 1.0f;
        const float normalizedDeviceY =
            1.0f - ((static_cast<float>(row) + 0.5f) / static_cast<float>(testFrameHeightPixels)) * 2.0f;
        const glm::vec3 eyeRay = glm::vec3(cameraFrameUniforms.viewLookAndNearPlaneMeters) +
                                 glm::vec3(cameraFrameUniforms.viewRightScaledAndFarPlaneMeters) * normalizedDeviceX +
                                 glm::vec3(cameraFrameUniforms.viewUpScaledAndReserved) * normalizedDeviceY;
        return std::max(glm::length(eyeRay), 1.0f);
    };
    const auto encodeReversedZBits = [&](float linearViewDepthMeters) noexcept {
        const float deviceDepth = (nearPlaneMeters * (farPlaneMeters - linearViewDepthMeters)) /
                                  (linearViewDepthMeters * (farPlaneMeters - nearPlaneMeters));
        std::uint32_t bits = 0U;
        std::memcpy(&bits, &deviceDepth, sizeof(bits));
        return bits;
    };
    for (std::uint32_t row = 110U; row < testFrameHeightPixels; ++row) {
        const float fraction = static_cast<float>(row - 110U) / static_cast<float>(testFrameHeightPixels - 111U);
        const float radialDistanceMeters = 50'000.0f - fraction * 30'000.0f;
        for (std::uint32_t column = 0U; column < testFrameWidthPixels; ++column) {
            const float linearViewDepthMeters = radialDistanceMeters / pixelRayLength(column, row);
            syntheticDepthBits[static_cast<std::size_t>(row) * testFrameWidthPixels + column] =
                encodeReversedZBits(linearViewDepthMeters);
        }
    }

    const std::uint32_t depthBufferBytes = static_cast<std::uint32_t>(pixelCount * sizeof(std::uint32_t));
    const SDL_GPUBufferCreateInfo depthBufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = depthBufferBytes,
        .props = 0U,
    };
    SDL_GPUBuffer* depthStorageBuffer = SDL_CreateGPUBuffer(device, &depthBufferInfo);
    const SDL_GPUTransferBufferCreateInfo uploadInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = depthBufferBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* uploadBuffer = SDL_CreateGPUTransferBuffer(device, &uploadInfo);
    if (depthStorageBuffer == nullptr || uploadBuffer == nullptr) {
        if (depthStorageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, depthStorageBuffer);
        }
        if (uploadBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadBuffer);
        }
        return false;
    }
    void* mapped = SDL_MapGPUTransferBuffer(device, uploadBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUBuffer(device, depthStorageBuffer);
        SDL_ReleaseGPUTransferBuffer(device, uploadBuffer);
        return false;
    }
    std::memcpy(mapped, syntheticDepthBits.data(), depthBufferBytes);
    SDL_UnmapGPUTransferBuffer(device, uploadBuffer);

    // Measure pure GPU composite pass latency across 16 draws inside one render pass, then capture color + Reverse-Z
    // depth.
    double measuredCompositeGpuMilliseconds = 999.0;
    bool compositePassSucceeded = false;
    {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer != nullptr) {
            SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
            if (copyPass != nullptr) {
                const SDL_GPUTransferBufferLocation source{uploadBuffer, 0U};
                const SDL_GPUBufferRegion destination{depthStorageBuffer, 0U, depthBufferBytes};
                SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
                SDL_EndGPUCopyPass(copyPass);
            }
            const SDL_GPUColorTargetInfo colorTarget{
                .texture = target.colorTexture(),
                .clear_color = SDL_FColor{0.32f, 0.54f, 0.86f, 1.0f},
                .load_op = SDL_GPU_LOADOP_CLEAR,
                .store_op = SDL_GPU_STOREOP_STORE,
            };
            const SDL_GPUDepthStencilTargetInfo depthTarget{
                .texture = target.depthTexture(),
                .clear_depth = 0.0f,
                .load_op = SDL_GPU_LOADOP_CLEAR,
                .store_op = SDL_GPU_STOREOP_STORE,
            };
            constexpr std::uint32_t compositeIterations = 16U;
            SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);
            if (renderPass != nullptr) {
                for (std::uint32_t iteration = 0U; iteration < compositeIterations; ++iteration) {
                    renderer.horizonPanoramaRenderer().drawComposite(renderPass, commandBuffer, cameraFrameUniforms,
                                                                     surfaceUniforms, glm::vec3(explorerView.look),
                                                                     depthStorageBuffer, true, false);
                }
                SDL_EndGPURenderPass(renderPass);
            }
            double totalMilliseconds = 0.0;
            compositePassSucceeded = target.submitAndWait(commandBuffer, &totalMilliseconds);
            if (compositePassSucceeded) {
                measuredCompositeGpuMilliseconds = totalMilliseconds / static_cast<double>(compositeIterations);
            }
        }
    }

    const std::uint8_t* pixels = compositePassSucceeded ? target.downloadAndMapPixels() : nullptr;
    std::vector<float> hardwareDepths;
    const bool depthDownloaded =
        compositePassSucceeded && downloadFloatDepthTexture(device, target.depthTexture(), testFrameWidthPixels,
                                                            testFrameHeightPixels, hardwareDepths);
    bool handoffPassed = false;
    std::uint32_t horizonTerrainScreenPixels = 0U;
    std::uint32_t invertedDepthCount = 0U;
    double minimumHorizonLuminance = 255.0;
    if (pixels != nullptr && depthDownloaded) {
        for (std::uint32_t row = 20U; row < 110U; ++row) {
            for (std::uint32_t column = 0U; column < testFrameWidthPixels; ++column) {
                const float depthValue = hardwareDepths[static_cast<std::size_t>(row) * testFrameWidthPixels + column];
                if (!std::isfinite(depthValue) || depthValue < 0.0f || depthValue > 1.0f) {
                    ++invertedDepthCount;
                    continue;
                }
                if (depthValue > 0.0f) {
                    const float linearViewDepthMeters =
                        (nearPlaneMeters * farPlaneMeters) /
                        std::max(nearPlaneMeters + depthValue * (farPlaneMeters - nearPlaneMeters), 1.0e-6f);
                    const float radialDistanceMeters = linearViewDepthMeters * pixelRayLength(column, row);
                    if (radialDistanceMeters < 43'000.0f || radialDistanceMeters > 255'000.0f) {
                        ++invertedDepthCount;
                    }
                    ++horizonTerrainScreenPixels;
                    const auto rgb = target.readRgb(pixels, column, row);
                    const double luminance = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2];
                    minimumHorizonLuminance = std::min(minimumHorizonLuminance, luminance);
                }
            }
        }
        // Rows strictly inside the <45 km near-terrain zone (row >= 135 -> radial < 41.6 km) must never receive
        // panorama depth.
        for (std::uint32_t row = 135U; row < testFrameHeightPixels; ++row) {
            for (std::uint32_t column = 0U; column < testFrameWidthPixels; ++column) {
                const float depthValue = hardwareDepths[static_cast<std::size_t>(row) * testFrameWidthPixels + column];
                if (depthValue != 0.0f) {
                    ++invertedDepthCount;
                }
            }
        }
        handoffPassed =
            (horizonTerrainScreenPixels > 800U) && (invertedDepthCount == 0U) && (minimumHorizonLuminance > 15.0);
        target.unmapPixels();
    } else if (pixels != nullptr) {
        target.unmapPixels();
    }

    SDL_ReleaseGPUBuffer(device, depthStorageBuffer);
    SDL_ReleaseGPUTransferBuffer(device, uploadBuffer);
    std::printf("[horizon-panorama] handoff screenHitPx=%u invertedDepth=%u minHorizonLum=%.2f compositeGpu=%.4f ms "
                "pass=%d\n",
                horizonTerrainScreenPixels, invertedDepthCount, minimumHorizonLuminance,
                measuredCompositeGpuMilliseconds, handoffPassed ? 1 : 0);
    return handoffPassed;
}

} // namespace

bool verifyHorizonPanoramaGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::horizonPanorama;

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[horizon-panorama] Failed initializing SpaceSkyTextures or PlanetSurfaceRenderer.\n");
        return false;
    }

    // 1. Load real Seed 42 L6 planet (4.568 Gyr SandboxShowcase) and resolve its highest dry alpine peak and deepest
    // ocean basin directly from authoritative PlanetColumns state (zero synthetic topography).
    PlanetControl control;
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42ULL;
    configuration.surfaceRefinements = 6U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4568U;
    configuration.potentialTemperatureKelvin = 1620.0;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    bool planetReady = static_cast<bool>(control.start(configuration));
    if (planetReady) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        planetReady = false;
        while (std::chrono::steady_clock::now() < deadline) {
            static_cast<void>(control.pollBackgroundState());
            const auto status = control.read();
            if (status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
                planetReady = true;
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    const auto snapshot = planetReady ? control.read().snapshot : decltype(control.read().snapshot){};
    const auto* columns = snapshot != nullptr ? snapshot->columns() : nullptr;
    if (!planetReady || columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        std::fprintf(stderr, "[horizon-panorama] Failed initializing Seed 42 SandboxShowcase planet.\n");
        renderer.release();
        skyTextures.release();
        return false;
    }
    std::uint32_t highestPeakColumn = 0U;
    double highestPeakElevationMeters = -1.0e9;
    std::uint32_t deepestOceanColumn = 0U;
    double deepestOceanWaterMassKilograms = -1.0;
    const auto& waterMasses = columns->waterMassKilograms;
    for (std::uint32_t columnIndex = 0U; columnIndex < columns->columnCount(); ++columnIndex) {
        const double waterMass = columnIndex < waterMasses.size() ? waterMasses[columnIndex] : 0.0;
        const double elevation = columns->elevationMeters[columnIndex];
        if (waterMass <= 0.0 && elevation > highestPeakElevationMeters) {
            highestPeakElevationMeters = elevation;
            highestPeakColumn = columnIndex;
        }
        if (waterMass > deepestOceanWaterMassKilograms && elevation < -500.0) {
            deepestOceanWaterMassKilograms = waterMass;
            deepestOceanColumn = columnIndex;
        }
    }
    const auto peakDirection = columns->grid->cellDirections[highestPeakColumn];
    const auto oceanDirection = columns->grid->cellDirections[deepestOceanColumn];
    const bool enteredSite = static_cast<bool>(control.enterLocalSurface(
        core::Vector3Double{peakDirection.coordinateX, peakDirection.coordinateY, peakDirection.coordinateZ}, true,
        1500.0));
    const auto relief = enteredSite ? control.surfaceState().relief : decltype(control.surfaceState().relief){};
    if (!enteredSite || relief == nullptr || relief->planetaryCells == nullptr) {
        std::fprintf(stderr, "[horizon-panorama] Failed preparing Seed 42 alpine summit site.\n");
        renderer.release();
        skyTextures.release();
        return false;
    }

    auto summitExplorer = control.surfaceState().explorer;
    summitExplorer.flying = true;
    summitExplorer.altitudeMeters = 1500.0;
    summitExplorer.yawRadians = 0.0;
    summitExplorer.pitchRadians = -0.025;
    const double planetRadiusMeters = std::max(relief->planetaryCells->referenceRadiusMeters, 1.0);
    const render::world::SpaceSkyLayout daylightSky = makeDirectionalSunSkyLayout(
        glm::normalize(summitExplorer.up * 0.55 + summitExplorer.east * 0.72 + summitExplorer.south * 0.42));
    const render::world::PlanetSurfaceDrawOptions fullWarmupOptions = makeEarthClearAtmosphereOptions(false);
    const render::world::PlanetSurfaceDrawOptions progressiveOptions = makeEarthClearAtmosphereOptions(true);

    const auto warmupImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                    planetRadiusMeters, daylightSky, fullWarmupOptions);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    renderer.pollCompletedReadbacks();
    HorizonPanoramaReadbackData warmupReadback{};
    const bool warmupDownloaded =
        warmupImage != nullptr && downloadHorizonPanoramaTextures(graphicsDevice.deviceHandle(),
                                                                  renderer.horizonPanoramaRenderer(), warmupReadback);
    const HorizonPanoramaReadbackSummary warmupSummary = summarizeHorizonPanoramaReadback(warmupReadback);
    const render::world::PlanetSurfaceRendererTelemetry warmupTelemetry = renderer.telemetry();
    const bool silhouettePassed =
        warmupDownloaded && warmupSummary.nonFiniteCount == 0U && warmupSummary.activeTerrainTexelCount >= 15'000U &&
        warmupSummary.columnsWithTerrainCount >= 1800U &&
        warmupSummary.minimumHitDistanceMeters >= horizonPanoramaInnerMarchStartMeters - 100.0f &&
        warmupSummary.maximumHitDistanceMeters > 120'000.0f && warmupSummary.meanActiveLuminance > 0.01 &&
        (warmupSummary.maximumSilhouetteRow >= warmupSummary.minimumSilhouetteRow + 4U) &&
        warmupTelemetry.horizonPanoramaCompletedSlices == horizonPanoramaSliceCount &&
        warmupTelemetry.horizonPanoramaActivePixelCount == warmupSummary.activeTerrainTexelCount;
    std::printf("[horizon-panorama] summit activePx=%u telemetryPx=%u cols=%u silRows=[%u..%u] dist=[%.0f..%.0f]m "
                "meanLum=%.4f nonFinite=%u slices=%u pass=%d\n",
                warmupSummary.activeTerrainTexelCount, warmupTelemetry.horizonPanoramaActivePixelCount,
                warmupSummary.columnsWithTerrainCount, warmupSummary.minimumSilhouetteRow,
                warmupSummary.maximumSilhouetteRow, warmupSummary.minimumHitDistanceMeters,
                warmupSummary.maximumHitDistanceMeters, warmupSummary.meanActiveLuminance, warmupSummary.nonFiniteCount,
                warmupTelemetry.horizonPanoramaCompletedSlices, silhouettePassed ? 1 : 0);

    // 2. Verify amortized 1/12-slice progression, bit-exact 12-frame convergence, idle 360-deg rotation, and GPU
    // timing.
    renderer.horizonPanoramaRenderer().invalidateForAmortizedSweep();
    bool sliceProgressionMonotonic = true;
    for (std::uint32_t frameIndex = 0U; frameIndex < horizonPanoramaSliceCount; ++frameIndex) {
        const auto sliceImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                       planetRadiusMeters, daylightSky, progressiveOptions);
        const auto frameTelemetry = renderer.telemetry();
        sliceProgressionMonotonic &=
            (sliceImage != nullptr) && (frameTelemetry.horizonPanoramaCompletedSlices == frameIndex + 1U);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    HorizonPanoramaReadbackData amortizedReadback{};
    const bool amortizedDownloaded = downloadHorizonPanoramaTextures(
        graphicsDevice.deviceHandle(), renderer.horizonPanoramaRenderer(), amortizedReadback);
    const bool exactConvergence = amortizedDownloaded &&
                                  (amortizedReadback.halfRadianceRgba == warmupReadback.halfRadianceRgba) &&
                                  (amortizedReadback.radialDistancesMeters == warmupReadback.radialDistancesMeters);

    // Verify 360-degree stationary camera rotation dispatches zero slice compute work.
    bool rotationZeroWork = true;
    for (std::uint32_t yawStep = 1U; yawStep <= 4U; ++yawStep) {
        auto rotatedExplorer = summitExplorer;
        rotatedExplorer.yawRadians = static_cast<double>(yawStep) * (0.5 * std::numbers::pi);
        const auto rotatedImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, rotatedExplorer,
                                                         *relief, planetRadiusMeters, daylightSky, progressiveOptions);
        rotationZeroWork &=
            (rotatedImage != nullptr) && (renderer.telemetry().horizonPanoramaSlicePassMilliseconds == 0.0);
    }

    // Measure pure GPU execution latency of 1/12-azimuth slice updates (24 consecutive slices encoded into ONE command
    // buffer with real 256x64 direct transmittance lookup, matching steady in-frame GPU cost without submit stalls).
    double measuredSliceGpuMilliseconds = 999.0;
    {
        SDL_GPUDevice* device = graphicsDevice.deviceHandle();
        const auto& sparseSignedDistance = renderer.sparseSignedDistanceRenderer();
        const auto& atmosphereLookup = renderer.atmosphereLookupTextures();
        const auto explorerView =
            engine::surfaceExplorer::readSurfaceExplorerView(summitExplorer, planetRadiusMeters, relief.get());
        const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
        const auto surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
            summitExplorer, explorerView, viewUp, planetRadiusMeters,
            static_cast<float>(testFrameWidthPixels) / static_cast<float>(testFrameHeightPixels),
            static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians), daylightSky,
            progressiveOptions, 1.0f);
        constexpr std::uint32_t timingDispatches = 24U;
        SDL_WaitForGPUIdle(device);
        renderer.pollCompletedReadbacks();
        renderer.horizonPanoramaRenderer().invalidateForAmortizedSweep();
        SDL_GPUCommandBuffer* sliceCommands = SDL_AcquireGPUCommandBuffer(device);
        bool encodedAll = sliceCommands != nullptr;
        for (std::uint32_t dispatchIndex = 0U; dispatchIndex < timingDispatches && encodedAll; ++dispatchIndex) {
            if (dispatchIndex == horizonPanoramaSliceCount) {
                renderer.horizonPanoramaRenderer().invalidateForAmortizedSweep();
            }
            encodedAll = renderer.horizonPanoramaRenderer().prepareAndUpdateSlices(
                sliceCommands, surfaceUniforms, sparseSignedDistance.activeGridUniforms(),
                sparseSignedDistance.columnContextClipmapBuffer(), atmosphereLookup.directTransmittanceTexture(),
                atmosphereLookup.samplingUniforms(), sparseSignedDistance.activeFrameIdentity(), 0U, true);
            if (encodedAll) {
                // Commit slice cursor synchronously in C++ state without spawning extra readback command buffers.
                renderer.horizonPanoramaRenderer().finishSubmission(true);
            }
        }
        if (encodedAll) {
            const auto gpuStarted = std::chrono::steady_clock::now();
            SDL_GPUFence* finalFence = SDL_SubmitGPUCommandBufferAndAcquireFence(sliceCommands);
            if (finalFence != nullptr && SDL_WaitForGPUFences(device, true, &finalFence, 1U)) {
                const double totalMilliseconds =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuStarted).count();
                measuredSliceGpuMilliseconds = totalMilliseconds / static_cast<double>(timingDispatches);
            }
            if (finalFence != nullptr) {
                SDL_ReleaseGPUFence(device, finalFence);
            }
        } else if (sliceCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(sliceCommands);
            renderer.horizonPanoramaRenderer().finishSubmission(false);
        }
        SDL_WaitForGPUIdle(device);
        renderer.pollCompletedReadbacks();
    }
    const bool amortizedPassed =
        sliceProgressionMonotonic && exactConvergence && rotationZeroWork && (measuredSliceGpuMilliseconds < 0.15);
    std::printf("[horizon-panorama] amortized monotonic=%d exactConvergence=%d rotationZeroWork=%d "
                "sliceGpu=%.4f ms (<0.15 ms) pass=%d\n",
                sliceProgressionMonotonic ? 1 : 0, exactConvergence ? 1 : 0, rotationZeroWork ? 1 : 0,
                measuredSliceGpuMilliseconds, amortizedPassed ? 1 : 0);

    // 2b. Verify atmosphericOptics and ambientMoltenSkinParameters changes invalidate the panorama cache and trigger
    // a clean full rebake even when pressure, scale height, observer, and sun direction stay unchanged.
    bool opticsAndMoltenInvalidationPassed = false;
    {
        render::world::PlanetSurfaceDrawOptions hazyOptions = progressiveOptions;
        hazyOptions.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight = {0.42f, 0.38f, 0.35f, 0.55f};
        hazyOptions.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w = 1.2e-4f;
        const auto hazyImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                      planetRadiusMeters, daylightSky, hazyOptions);
        const bool atmosphericRebakeDispatched =
            (hazyImage != nullptr) &&
            (renderer.horizonPanoramaRenderer().cacheState().lastDispatchedColumnCount == horizonPanoramaWidthTexels);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        HorizonPanoramaReadbackData hazyReadback{};
        const bool hazyDownloaded = atmosphericRebakeDispatched &&
                                    downloadHorizonPanoramaTextures(graphicsDevice.deviceHandle(),
                                                                    renderer.horizonPanoramaRenderer(), hazyReadback);
        const HorizonPanoramaReadbackSummary hazySummary = summarizeHorizonPanoramaReadback(hazyReadback);
        const bool atmosphericRadianceChanged = hazyDownloaded && hazySummary.nonFiniteCount == 0U &&
                                                (hazyReadback.halfRadianceRgba != warmupReadback.halfRadianceRgba);

        const auto& sparseSignedDistance = renderer.sparseSignedDistanceRenderer();
        const auto& atmosphereLookup = renderer.atmosphereLookupTextures();
        const auto explorerView =
            engine::surfaceExplorer::readSurfaceExplorerView(summitExplorer, planetRadiusMeters, relief.get());
        const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
        render::world::PlanetSurfaceUniforms moltenUniforms = render::world::buildPlanetSurfaceUniforms(
            summitExplorer, explorerView, viewUp, planetRadiusMeters,
            static_cast<float>(testFrameWidthPixels) / static_cast<float>(testFrameHeightPixels),
            static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians), daylightSky,
            hazyOptions, 1.0f);
        const HorizonPanoramaCacheState settledState = renderer.horizonPanoramaRenderer().cacheState();
        const bool unchangedStillCached =
            !requiresHorizonPanoramaFullRefresh(settledState, extractHorizonPanoramaObserverFrame(moltenUniforms),
                                                sparseSignedDistance.activeFrameIdentity());

        moltenUniforms.ambientMoltenSkinParameters = {1450.0f, 1180.0f, 1020.0f, 1320.0f};
        const bool moltenInvalidatesCache =
            requiresHorizonPanoramaFullRefresh(settledState, extractHorizonPanoramaObserverFrame(moltenUniforms),
                                               sparseSignedDistance.activeFrameIdentity());
        bool moltenRebakeDispatched = false;
        if (SDL_GPUCommandBuffer* moltenCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            moltenCommands != nullptr) {
            const bool encoded = renderer.horizonPanoramaRenderer().prepareAndUpdateSlices(
                moltenCommands, moltenUniforms, sparseSignedDistance.activeGridUniforms(),
                sparseSignedDistance.columnContextClipmapBuffer(), atmosphereLookup.directTransmittanceTexture(),
                atmosphereLookup.samplingUniforms(), sparseSignedDistance.activeFrameIdentity(), 0U, true);
            SDL_GPUFence* const moltenFence =
                encoded ? SDL_SubmitGPUCommandBufferAndAcquireFence(moltenCommands) : nullptr;
            if (!encoded) {
                SDL_CancelGPUCommandBuffer(moltenCommands);
            }
            renderer.horizonPanoramaRenderer().finishSubmission(moltenFence != nullptr);
            if (moltenFence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &moltenFence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), moltenFence);
                moltenRebakeDispatched = (renderer.horizonPanoramaRenderer().cacheState().lastDispatchedColumnCount ==
                                          horizonPanoramaWidthTexels);
            }
        }
        opticsAndMoltenInvalidationPassed = atmosphericRebakeDispatched && atmosphericRadianceChanged &&
                                            unchangedStillCached && moltenInvalidatesCache && moltenRebakeDispatched;
        std::printf("[horizon-panorama] optics+molten-invalidation atmoRebake=%d atmoDiff=%d unchangedCached=%d "
                    "moltenInvalidated=%d moltenRebake=%d pass=%d\n",
                    atmosphericRebakeDispatched ? 1 : 0, atmosphericRadianceChanged ? 1 : 0,
                    unchangedStillCached ? 1 : 0, moltenInvalidatesCache ? 1 : 0, moltenRebakeDispatched ? 1 : 0,
                    opticsAndMoltenInvalidationPassed ? 1 : 0);
    }

    // 3. Re-warm summit panorama and verify seamless 45-55 km handoff + exact Reverse-Z depth against 0-50 km cutoff.
    const auto rewarmImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                    planetRadiusMeters, daylightSky, fullWarmupOptions);
    const bool handoffPassed = rewarmImage != nullptr && verifySyntheticFiftyKilometerHandoffContract(
                                                             graphicsDevice, renderer, summitExplorer, daylightSky,
                                                             fullWarmupOptions, planetRadiusMeters);

    // 4. Verify zero regressions across low-altitude, local night, total solar eclipse, and real Seed 42 ocean.
    auto lowAltitudeExplorer = summitExplorer;
    lowAltitudeExplorer.altitudeMeters = 15.0;
    const auto lowAltitudeImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, lowAltitudeExplorer,
                                                         *relief, planetRadiusMeters, daylightSky, fullWarmupOptions);
    const glm::dvec3 moonUnit = glm::normalize(summitExplorer.up * 0.45 + summitExplorer.east * 0.89);
    render::world::SpaceSkyLayout nightSky = makeNightMoonSkyLayout(moonUnit, -moonUnit, 384'400'000.0);
    const glm::dvec3 nadirSun = -glm::normalize(summitExplorer.up);
    nightSky.sunDirectionAndIrradianceScale = {static_cast<float>(nadirSun.x), static_cast<float>(nadirSun.y),
                                               static_cast<float>(nadirSun.z), 1.0f};
    const auto nightImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                   planetRadiusMeters, nightSky, fullWarmupOptions);
    HorizonPanoramaReadbackData nightReadback{};
    const bool nightDownloaded =
        nightImage != nullptr && downloadHorizonPanoramaTextures(graphicsDevice.deviceHandle(),
                                                                 renderer.horizonPanoramaRenderer(), nightReadback);
    const HorizonPanoramaReadbackSummary nightSummary = summarizeHorizonPanoramaReadback(nightReadback);

    render::world::SpaceSkyLayout eclipseSky = daylightSky;
    const glm::dvec3 observerUnit = glm::normalize(summitExplorer.up);
    const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{daylightSky.sunDirectionAndIrradianceScale});
    const glm::dvec3 eclipseSunCenter = observerUnit + sunUnit * 23500.0;
    const glm::dvec3 eclipseMoonCenter = observerUnit + sunUnit * 58.0;
    eclipseSky.solarDiscAndEclipseModes.w = 1.0f;
    eclipseSky.eclipseGeometry.sunCenterAndRadius = {static_cast<float>(eclipseSunCenter.x),
                                                     static_cast<float>(eclipseSunCenter.y),
                                                     static_cast<float>(eclipseSunCenter.z), 109.2f};
    eclipseSky.eclipseGeometry.moonCenterAndRadius = {static_cast<float>(eclipseMoonCenter.x),
                                                      static_cast<float>(eclipseMoonCenter.y),
                                                      static_cast<float>(eclipseMoonCenter.z), 0.2727f};
    const auto eclipseImage = renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, summitExplorer, *relief,
                                                     planetRadiusMeters, eclipseSky, fullWarmupOptions);
    HorizonPanoramaReadbackData eclipseReadback{};
    const bool eclipseDownloaded =
        eclipseImage != nullptr && downloadHorizonPanoramaTextures(graphicsDevice.deviceHandle(),
                                                                   renderer.horizonPanoramaRenderer(), eclipseReadback);
    const HorizonPanoramaReadbackSummary eclipseSummary = summarizeHorizonPanoramaReadback(eclipseReadback);

    const bool enteredOcean = static_cast<bool>(control.enterLocalSurface(
        core::Vector3Double{oceanDirection.coordinateX, oceanDirection.coordinateY, oceanDirection.coordinateZ}, true,
        1200.0));
    const auto oceanRelief = enteredOcean ? control.surfaceState().relief : decltype(control.surfaceState().relief){};
    HorizonPanoramaReadbackData oceanReadback{};
    bool oceanDownloaded = false;
    if (enteredOcean && oceanRelief != nullptr) {
        auto oceanExplorer = control.surfaceState().explorer;
        oceanExplorer.flying = true;
        oceanExplorer.altitudeMeters = 1200.0;
        oceanExplorer.yawRadians = 0.5 * std::numbers::pi;
        oceanExplorer.pitchRadians = -0.04;
        const render::world::SpaceSkyLayout oceanDaySky = makeDirectionalSunSkyLayout(
            glm::normalize(oceanExplorer.up * 0.55 + oceanExplorer.east * 0.72 + oceanExplorer.south * 0.42));
        const auto oceanImage =
            renderHorizonTestFrame(graphicsDevice, renderer, skyTextures, oceanExplorer, *oceanRelief,
                                   planetRadiusMeters, oceanDaySky, fullWarmupOptions);
        oceanDownloaded =
            oceanImage != nullptr && downloadHorizonPanoramaTextures(graphicsDevice.deviceHandle(),
                                                                     renderer.horizonPanoramaRenderer(), oceanReadback);
    }
    const HorizonPanoramaReadbackSummary oceanSummary = summarizeHorizonPanoramaReadback(oceanReadback);

    const bool regimesPassed = (lowAltitudeImage != nullptr) && nightDownloaded && nightSummary.nonFiniteCount == 0U &&
                               (nightSummary.meanActiveLuminance < warmupSummary.meanActiveLuminance * 0.20) &&
                               eclipseDownloaded && eclipseSummary.nonFiniteCount == 0U &&
                               (eclipseSummary.meanActiveLuminance < warmupSummary.meanActiveLuminance * 0.65) &&
                               oceanDownloaded && oceanSummary.nonFiniteCount == 0U &&
                               (oceanSummary.activeTerrainTexelCount > 5000U);
    std::printf("[horizon-panorama] regimes lowAlt=%d nightLum=%.5f eclipseLum=%.5f dayLum=%.5f oceanPx=%u "
                "nonFinite=(%u,%u,%u) pass=%d\n",
                lowAltitudeImage != nullptr ? 1 : 0, nightSummary.meanActiveLuminance,
                eclipseSummary.meanActiveLuminance, warmupSummary.meanActiveLuminance,
                oceanSummary.activeTerrainTexelCount, nightSummary.nonFiniteCount, eclipseSummary.nonFiniteCount,
                oceanSummary.nonFiniteCount, regimesPassed ? 1 : 0);

    renderer.release();
    skyTextures.release();
    return silhouettePassed && amortizedPassed && opticsAndMoltenInvalidationPassed && handoffPassed && regimesPassed;
}

} // namespace derivean::application::test
