// Cohesive Metal GPU verification for Issue #126: physical 1 AU Sun disc with Eddington limb darkening,
// Reversed-Z terrain and planet occlusion, pressure-gated Rayleigh/Mie sky dome and illuminated limb
// and pressure-coupled terrain/orbital lighting (0 Pa vacuum vs 101,325 Pa 1-bar across grazing Sun,
// cast shadows, and deep night), and deterministic sidereal starfield rotating with planetary spin phase
// from evaluatePlanetaryAstronomy (1244 lines).
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sky/fn/BuildSkyDomeUniforms.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_timer.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <string>
#include <vector>

namespace derivean::application::test {

namespace {

struct RegionLuminanceStatistics {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double meanLuminance = 0.0;
    double peakLuminance = 0.0;
    std::uint32_t brightPixelCount = 0U;
    std::uint32_t sampleCount = 0U;
};

RegionLuminanceStatistics measureRegionStatistics(
    const std::uint8_t* pixelBuffer,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    bool isBlueGreenRedAlpha,
    std::uint32_t minimumX,
    std::uint32_t minimumY,
    std::uint32_t maximumX,
    std::uint32_t maximumY,
    double brightThresholdLuminance
) noexcept {
    RegionLuminanceStatistics statistics{};
    const std::uint32_t clampedMinimumX = std::min(minimumX, imageWidth);
    const std::uint32_t clampedMaximumX = std::min(maximumX, imageWidth);
    const std::uint32_t clampedMinimumY = std::min(minimumY, imageHeight);
    const std::uint32_t clampedMaximumY = std::min(maximumY, imageHeight);
    for (std::uint32_t row = clampedMinimumY; row < clampedMaximumY; ++row) {
        for (std::uint32_t column = clampedMinimumX; column < clampedMaximumX; ++column) {
            const std::size_t pixelByteOffset = (static_cast<std::size_t>(row) * imageWidth + column) * 4U;
            const double sampleRed =
                static_cast<double>(isBlueGreenRedAlpha ? pixelBuffer[pixelByteOffset + 2U] : pixelBuffer[pixelByteOffset + 0U]);
            const double sampleGreen = static_cast<double>(pixelBuffer[pixelByteOffset + 1U]);
            const double sampleBlue =
                static_cast<double>(isBlueGreenRedAlpha ? pixelBuffer[pixelByteOffset + 0U] : pixelBuffer[pixelByteOffset + 2U]);
            const double sampleLuminance = 0.2126 * sampleRed + 0.7152 * sampleGreen + 0.0722 * sampleBlue;
            statistics.meanRed += sampleRed;
            statistics.meanGreen += sampleGreen;
            statistics.meanBlue += sampleBlue;
            statistics.meanLuminance += sampleLuminance;
            statistics.peakLuminance = std::max(statistics.peakLuminance, sampleLuminance);
            if (sampleLuminance >= brightThresholdLuminance) {
                ++statistics.brightPixelCount;
            }
            ++statistics.sampleCount;
        }
    }
    if (statistics.sampleCount > 0U) {
        const double reciprocalCount = 1.0 / static_cast<double>(statistics.sampleCount);
        statistics.meanRed *= reciprocalCount;
        statistics.meanGreen *= reciprocalCount;
        statistics.meanBlue *= reciprocalCount;
        statistics.meanLuminance *= reciprocalCount;
    }
    return statistics;
}

void writeOptionalPreviewImage(
    const char* fileName,
    const std::uint8_t* pixelBuffer,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    bool isBlueGreenRedAlpha
) {
    const char* previewDirectory = std::getenv("DERIVEAN_PREVIEW_DIR");
    if (previewDirectory == nullptr || previewDirectory[0] == '\0' || fileName == nullptr) {
        return;
    }
    const std::string outputPath = std::string(previewDirectory) + "/" + fileName;
    std::ofstream outputFile(outputPath, std::ios::binary);
    if (!outputFile) {
        return;
    }
    outputFile << "P6\n" << imageWidth << ' ' << imageHeight << "\n255\n";
    for (std::uint32_t pixelIndex = 0U; pixelIndex < imageWidth * imageHeight; ++pixelIndex) {
        const std::size_t pixelByteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
        const char redGreenBlueBytes[3] = {
            static_cast<char>(isBlueGreenRedAlpha ? pixelBuffer[pixelByteOffset + 2U] : pixelBuffer[pixelByteOffset + 0U]),
            static_cast<char>(pixelBuffer[pixelByteOffset + 1U]),
            static_cast<char>(isBlueGreenRedAlpha ? pixelBuffer[pixelByteOffset + 0U] : pixelBuffer[pixelByteOffset + 2U]),
        };
        outputFile.write(redGreenBlueBytes, 3);
    }
}

glm::vec3 projectSunDirectionToSurfaceLocal(
    const simulation::math::Vector3Double& sunDirectionEarthCentered,
    const engine::voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    const double localEast = simulation::math::computeDotProduct(sunDirectionEarthCentered, surfaceAnchor.eastAxis);
    const double localUp = simulation::math::computeDotProduct(sunDirectionEarthCentered, surfaceAnchor.upAxis);
    const double localNorth = simulation::math::computeDotProduct(sunDirectionEarthCentered, surfaceAnchor.northAxis);
    return glm::normalize(glm::vec3{
        static_cast<float>(localEast),
        static_cast<float>(localUp),
        static_cast<float>(-localNorth),
    });
}

} // namespace

bool verifySkyDomeAndPhysicalSun126(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer worldRenderer;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !worldRenderer.initialize(graphicsDevice)) {
        worldRenderer.shutdown();
        simulationEngine.shutdown();
        return false;
    }

    // Cool the crust solidly so zero volcanic thermal glow confounds solar disc / sky / occlusion measurements.
    {
        SDL_GPUCommandBuffer* coolingCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchRadiativeTimeJump(coolingCommandBuffer, worldState, 150.0 * 365.25 * 86400.0);
        SDL_SubmitGPUCommandBuffer(coolingCommandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    constexpr std::uint32_t renderWidth = 640U;
    constexpr std::uint32_t renderHeight = 360U;
    SDL_GPUTextureCreateInfo colorTextureInfo{};
    colorTextureInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorTextureInfo.format = graphicsDevice.swapchainFormat();
    colorTextureInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorTextureInfo.width = renderWidth;
    colorTextureInfo.height = renderHeight;
    colorTextureInfo.layer_count_or_depth = 1U;
    colorTextureInfo.num_levels = 1U;
    colorTextureInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTextureCreateInfo depthTextureInfo = colorTextureInfo;
    depthTextureInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthTextureInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

    SDL_GPUTexture* colorTargetTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorTextureInfo);
    SDL_GPUTexture* depthTargetTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthTextureInfo);
    SDL_GPUTransferBufferCreateInfo transferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        renderWidth * renderHeight * 4U,
        0U,
    };
    SDL_GPUTransferBuffer* downloadTransferBuffer =
        SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &transferInfo);
    if (colorTargetTexture == nullptr || depthTargetTexture == nullptr || downloadTransferBuffer == nullptr) {
        if (downloadTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
        }
        if (depthTargetTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTargetTexture);
        }
        if (colorTargetTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTargetTexture);
        }
        worldRenderer.shutdown();
        simulationEngine.shutdown();
        return false;
    }

    const bool isBlueGreenRedAlpha =
        (graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
         graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

    std::vector<engine::gpu::GpuSurfaceCellState> baseSurfaceStates;
    if (!simulationEngine.downloadActiveSurfaceStates(baseSurfaceStates) ||
        baseSurfaceStates.size() != 4U * 512U * 512U) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTargetTexture);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTargetTexture);
        worldRenderer.shutdown();
        simulationEngine.shutdown();
        return false;
    }

    const float basaltMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(simulation::material::MaterialIdentifier::Basalt)
    );
    const float planetReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);

    auto uploadFlatSurfaceWithOptionalWall = [&](bool enableBlockingWall, const glm::vec3& wallDirectionHorizontal) -> bool {
        std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates = baseSurfaceStates;
        for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
            const float cellSpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
            const float referenceFluidDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            const float domainHalfSpanMeters = 256.0f * cellSpacingMeters;
            for (std::uint32_t northIndex = 0U; northIndex < 512U; ++northIndex) {
                const float northMeters = (static_cast<float>(northIndex) + 0.5f) * cellSpacingMeters - domainHalfSpanMeters;
                for (std::uint32_t eastIndex = 0U; eastIndex < 512U; ++eastIndex) {
                    const float eastMeters = (static_cast<float>(eastIndex) + 0.5f) * cellSpacingMeters - domainHalfSpanMeters;
                    auto& cellState = surfaceStates[domainIndex * 512U * 512U + northIndex * 512U + eastIndex];
                    float bedrockElevation = 0.0f;
                    if (enableBlockingWall) {
                        const float alongRayMeters =
                            eastMeters * wallDirectionHorizontal.x + (-northMeters) * wallDirectionHorizontal.z;
                        const float acrossRayMeters =
                            -eastMeters * wallDirectionHorizontal.z + (-northMeters) * wallDirectionHorizontal.x;
                        if (alongRayMeters >= 10.0f && alongRayMeters <= 22.0f && std::abs(acrossRayMeters) <= 24.0f) {
                            bedrockElevation = 65.0f;
                        }
                    }
                    cellState.fluidDepthMeters = referenceFluidDepthMeters;
                    cellState.bedrockElevationMeters = bedrockElevation;
                    cellState.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    cellState.temperatureKelvin = 320.0f;
                    cellState.solidFraction = 1.0f;
                    cellState.gpuMaterialIndex = basaltMaterialIndex;
                }
            }
        }
        return simulationEngine.uploadSurfaceStatesBlocking(surfaceStates);
    };

    std::uint64_t lastOffscreenRenderNanoseconds = 0;
    auto renderOffscreenFrame = [&](
        const glm::mat4& viewProjectionMatrix,
        const glm::vec3& cameraPositionMeters,
        const glm::vec3& shadingDirectionUnit,
        const char* previewFileName,
        std::vector<std::uint8_t>& outputPixels
    ) -> bool {
        const std::uint64_t renderStartNanoseconds = SDL_GetTicksNS();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        worldRenderer.drawWorld(
            commandBuffer,
            colorTargetTexture,
            depthTargetTexture,
            {renderWidth, renderHeight},
            simulationEngine,
            worldState,
            viewProjectionMatrix,
            cameraPositionMeters,
            shadingDirectionUnit
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        SDL_GPUTextureRegion sourceRegion{colorTargetTexture, 0U, 0U, 0U, 0U, 0U, renderWidth, renderHeight, 1U};
        SDL_GPUTextureTransferInfo destinationInfo{downloadTransferBuffer, 0U, renderWidth, renderHeight};
        SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
        SDL_EndGPUCopyPass(copyPass);
        worldRenderer.resolveHorizonSubmission(commandBuffer, SDL_SubmitGPUCommandBuffer(commandBuffer));
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        lastOffscreenRenderNanoseconds = SDL_GetTicksNS() - renderStartNanoseconds;

        const auto* mappedPixels = static_cast<const std::uint8_t*>(
            SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer, false)
        );
        if (mappedPixels == nullptr) {
            return false;
        }
        outputPixels.assign(mappedPixels, mappedPixels + renderWidth * renderHeight * 4U);
        writeOptionalPreviewImage(previewFileName, mappedPixels, renderWidth, renderHeight, isBlueGreenRedAlpha);
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
        return true;
    };

    // Locate authoritative daytime (sunElevationSine > 0.55), grazing ~3.84 deg low-Sun
    // (sin(3.84 deg) ~= 0.06697), and deep nighttime (sunElevationSine ~= -0.540459) timestamps
    // directly from evaluatePlanetaryAstronomy at the active surface anchor.
    double daytimeTimestampSeconds = 0.0;
    double nighttimeTimestampSeconds = 0.0;
    double lowSunTimestampSeconds = 0.0;
    double deepNightTimestampSeconds = 0.0;
    double bestLowSunElevationError = 10.0;
    double bestDeepNightElevationError = 10.0;
    bool foundDaytime = false;
    bool foundNighttime = false;
    constexpr double kTargetLowSunSine = 0.066969;
    constexpr double kTargetDeepNightSine = -0.540459;
    for (int sampleStep = 0; sampleStep < 4500; ++sampleStep) {
        const double candidateTimeSeconds = static_cast<double>(sampleStep) * 5.0;
        const auto candidateAstronomy = simulation::astronomy::evaluatePlanetaryAstronomy(
            worldState.planetConfiguration.astronomyConfiguration,
            candidateTimeSeconds
        );
        const glm::vec3 localSun = projectSunDirectionToSurfaceLocal(
            candidateAstronomy.sunDirectionUnit,
            worldState.surfaceAnchor
        );
        if (!foundDaytime && localSun.y > 0.55f && localSun.y < 0.80f) {
            daytimeTimestampSeconds = candidateTimeSeconds;
            foundDaytime = true;
        }
        if (!foundNighttime && localSun.y < -0.50f) {
            nighttimeTimestampSeconds = candidateTimeSeconds;
            foundNighttime = true;
        }
        const double lowSunError = std::abs(static_cast<double>(localSun.y) - kTargetLowSunSine);
        if (lowSunError < bestLowSunElevationError) {
            bestLowSunElevationError = lowSunError;
            lowSunTimestampSeconds = candidateTimeSeconds;
        }
        const double deepNightError = std::abs(static_cast<double>(localSun.y) - kTargetDeepNightSine);
        if (deepNightError < bestDeepNightElevationError) {
            bestDeepNightElevationError = deepNightError;
            deepNightTimestampSeconds = candidateTimeSeconds;
        }
    }

    const glm::mat4 perspectiveProjection = engine::camera::computeReversedZProjectionMatrix(
        0.95f,
        static_cast<float>(renderWidth) / static_cast<float>(renderHeight),
        0.12f,
        20000000.0f
    );

    // 1. Surface view aiming directly at the authoritative Sun on airless Hadean world (0 Pa vacuum).
    worldState.elapsedSimulationSeconds = daytimeTimestampSeconds;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    const auto daytimeAstronomy = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        worldState.elapsedSimulationSeconds
    );
    const glm::vec3 daytimeSunSurface =
        projectSunDirectionToSurfaceLocal(daytimeAstronomy.sunDirectionUnit, worldState.surfaceAnchor);
    const glm::vec3 horizontalSunDirection =
        glm::normalize(glm::vec3{daytimeSunSurface.x, 0.0f, daytimeSunSurface.z});
    const glm::vec3 surfaceCameraPosition{0.0f, 15.0f, 0.0f};
    const glm::mat4 lookAtSunView = glm::lookAtRH(
        surfaceCameraPosition,
        surfaceCameraPosition + daytimeSunSurface * 100.0f,
        glm::vec3{0.0f, 1.0f, 0.0f}
    );

    std::vector<std::uint8_t> surfaceSunPixels;
    const bool flatUploadOk = uploadFlatSurfaceWithOptionalWall(false, horizontalSunDirection);
    const bool surfaceSunOk =
        flatUploadOk &&
        renderOffscreenFrame(
            perspectiveProjection * lookAtSunView,
            surfaceCameraPosition,
            daytimeSunSurface,
            "sky_hadean_surface_sun.ppm",
            surfaceSunPixels
        );
    const RegionLuminanceStatistics sunDiscCenterStatistics = measureRegionStatistics(
        surfaceSunPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 317U, 177U, 323U, 183U, 200.0
    );
    const RegionLuminanceStatistics surroundingVacuumStatistics = measureRegionStatistics(
        surfaceSunPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 40U, 20U, 220U, 140U, 25.0
    );

    // 1b. Terrain occlusion: sculpt a 65 m basalt cliff directly in front of the Sun along the exact same camera ray.
    std::vector<std::uint8_t> occludedSunPixels;
    const bool wallUploadOk = uploadFlatSurfaceWithOptionalWall(true, horizontalSunDirection);
    const bool occludedSunOk =
        wallUploadOk &&
        renderOffscreenFrame(
            perspectiveProjection * lookAtSunView,
            surfaceCameraPosition,
            daytimeSunSurface,
            "sky_hadean_surface_sun_occluded.ppm",
            occludedSunPixels
        );
    const RegionLuminanceStatistics occludedCenterStatistics = measureRegionStatistics(
        occludedSunPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 317U, 177U, 323U, 183U, 200.0
    );

    // Restore flat terrain for night sky, starfield rotation, and 1-bar Rayleigh sky checks.
    const bool restoreFlatOk = uploadFlatSurfaceWithOptionalWall(false, horizontalSunDirection);

    // 2. Surface anti-solar night sky: dark vacuum space with subtle sparse stars and zero ambient boost.
    worldState.elapsedSimulationSeconds = nighttimeTimestampSeconds;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    const auto nightAstronomyBefore = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        worldState.elapsedSimulationSeconds
    );
    const glm::vec3 nightSunSurface =
        projectSunDirectionToSurfaceLocal(nightAstronomyBefore.sunDirectionUnit, worldState.surfaceAnchor);
    const glm::vec3 antiSolarSkyDirection = glm::normalize(glm::vec3{-nightSunSurface.x, 0.72f, -nightSunSurface.z});
    const glm::mat4 nightSkyView = glm::lookAtRH(
        surfaceCameraPosition,
        surfaceCameraPosition + antiSolarSkyDirection * 100.0f,
        glm::vec3{0.0f, 1.0f, 0.0f}
    );

    std::vector<std::uint8_t> nightSkyPixelsBefore;
    const bool nightBeforeOk =
        restoreFlatOk &&
        renderOffscreenFrame(
            perspectiveProjection * nightSkyView,
            surfaceCameraPosition,
            nightSunSurface,
            "sky_hadean_night_before.ppm",
            nightSkyPixelsBefore
        );
    const RegionLuminanceStatistics nightSkyStatisticsBefore = measureRegionStatistics(
        nightSkyPixelsBefore.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 20U, 20U, 620U, 260U, 25.0
    );
    const render::world::SkyDomeUniforms uniformsBefore = render::world::buildSkyDomeUniforms(
        worldState, perspectiveProjection * nightSkyView, surfaceCameraPosition, nightSunSurface, 1.48f, false
    );

    // 3. Sidereal starfield rotation: advance elapsedSimulationSeconds by 1 hour and verify rotation matches spinPhaseRadians.
    worldState.elapsedSimulationSeconds = nighttimeTimestampSeconds + 3600.0;
    const auto nightAstronomyAfter = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        worldState.elapsedSimulationSeconds
    );
    const glm::vec3 nightSunSurfaceAfter =
        projectSunDirectionToSurfaceLocal(nightAstronomyAfter.sunDirectionUnit, worldState.surfaceAnchor);
    const render::world::SkyDomeUniforms uniformsAfter = render::world::buildSkyDomeUniforms(
        worldState, perspectiveProjection * nightSkyView, surfaceCameraPosition, nightSunSurfaceAfter, 1.48f, false
    );

    std::vector<std::uint8_t> nightSkyPixelsAfter;
    const bool nightAfterOk = renderOffscreenFrame(
        perspectiveProjection * nightSkyView,
        surfaceCameraPosition,
        nightSunSurfaceAfter,
        "sky_hadean_night_after_1h.ppm",
        nightSkyPixelsAfter
    );
    const RegionLuminanceStatistics nightSkyStatisticsAfter = measureRegionStatistics(
        nightSkyPixelsAfter.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 20U, 20U, 620U, 260U, 25.0
    );

    std::uint32_t rotatedStarPixelCount = 0U;
    if (nightSkyPixelsBefore.size() == nightSkyPixelsAfter.size()) {
        for (std::uint32_t row = 20U; row < 260U; ++row) {
            for (std::uint32_t column = 20U; column < 620U; ++column) {
                const std::size_t pixelByteOffset = (static_cast<std::size_t>(row) * renderWidth + column) * 4U;
                const int redDelta = std::abs(
                    static_cast<int>(nightSkyPixelsAfter[pixelByteOffset + 0U]) -
                    static_cast<int>(nightSkyPixelsBefore[pixelByteOffset + 0U])
                );
                const int greenDelta = std::abs(
                    static_cast<int>(nightSkyPixelsAfter[pixelByteOffset + 1U]) -
                    static_cast<int>(nightSkyPixelsBefore[pixelByteOffset + 1U])
                );
                const int blueDelta = std::abs(
                    static_cast<int>(nightSkyPixelsAfter[pixelByteOffset + 2U]) -
                    static_cast<int>(nightSkyPixelsBefore[pixelByteOffset + 2U])
                );
                if (redDelta + greenDelta + blueDelta >= 45) {
                    ++rotatedStarPixelCount;
                }
            }
        }
    }

    // Verify exact spin-angle rotation of the inertial celestial basis in the equatorial (X, Z) plane.
    const double expectedSpinDeltaRadians =
        nightAstronomyAfter.integratedSpinAngleRadians - nightAstronomyBefore.integratedSpinAngleRadians;
    const glm::vec2 basisBeforeEquatorial{uniformsBefore.celestialBasisUpOrAxisY.x, uniformsBefore.celestialBasisUpOrAxisY.z};
    const glm::vec2 basisAfterEquatorial{uniformsAfter.celestialBasisUpOrAxisY.x, uniformsAfter.celestialBasisUpOrAxisY.z};
    const double measuredCross =
        static_cast<double>(basisBeforeEquatorial.x) * static_cast<double>(basisAfterEquatorial.y) -
        static_cast<double>(basisBeforeEquatorial.y) * static_cast<double>(basisAfterEquatorial.x);
    const double measuredDot =
        static_cast<double>(basisBeforeEquatorial.x) * static_cast<double>(basisAfterEquatorial.x) +
        static_cast<double>(basisBeforeEquatorial.y) * static_cast<double>(basisAfterEquatorial.y);
    const double measuredBasisRotationRadians = std::atan2(-measuredCross, measuredDot);
    const double spinRotationAngleErrorRadians = std::abs(measuredBasisRotationRadians - expectedSpinDeltaRadians);

    // 4. Atmospheric Rayleigh optical-depth gating check: 0 Pa vacuum black sky vs 101,325 Pa 1-bar blue sky.
    worldState.elapsedSimulationSeconds = daytimeTimestampSeconds;
    const glm::vec3 awayFromSunViewDirection =
        glm::normalize(glm::vec3{-daytimeSunSurface.x, 0.52f, -daytimeSunSurface.z});
    const glm::mat4 awayFromSunView = glm::lookAtRH(
        surfaceCameraPosition,
        surfaceCameraPosition + awayFromSunViewDirection * 100.0f,
        glm::vec3{0.0f, 1.0f, 0.0f}
    );

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> vacuumAwaySkyPixels;
    const bool vacuumAwayOk = renderOffscreenFrame(
        perspectiveProjection * awayFromSunView,
        surfaceCameraPosition,
        daytimeSunSurface,
        "sky_vacuum_0pa_away.ppm",
        vacuumAwaySkyPixels
    );
    const RegionLuminanceStatistics vacuumAwayStatistics = measureRegionStatistics(
        vacuumAwaySkyPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 120U, 20U, 520U, 160U, 25.0
    );

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> oneBarAwaySkyPixels;
    const bool oneBarAwayOk = renderOffscreenFrame(
        perspectiveProjection * awayFromSunView,
        surfaceCameraPosition,
        daytimeSunSurface,
        "sky_earth_1bar_blue.ppm",
        oneBarAwaySkyPixels
    );
    const RegionLuminanceStatistics oneBarAwayStatistics = measureRegionStatistics(
        oneBarAwaySkyPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 120U, 20U, 520U, 160U, 25.0
    );

    // 4b. Terrain lighting pressure coupling (Bruneton & Neyret 2008): verify that switching authoritative
    // surfaceAtmosphericPressurePascals from 0 Pa (vacuum) to 101,325 Pa (1 bar) governs BOTH sky dome
    // and terrain shading on flat 320 K basalt from 15 m altitude:
    //   - Low ~3.84 deg Sun: 0 Pa has zero Beer-Lambert attenuation/reddening (brighter, higher B/R) than 1 bar.
    //   - Cast shadow plain: 0 Pa loses atmospheric Rayleigh blue sky bounce vs cool-blue shadow fill at 1 bar.
    //   - Deep night side (sin(elevation) ~= -0.540459): 0 Pa cold basalt gets exact 0.0 atmospheric fill
    //     while 1 bar retains atmospheric night-sky fill.
    const glm::mat4 terrainDownwardView = glm::lookAtRH(
        surfaceCameraPosition,
        glm::vec3{0.0f, 0.0f, -2.0f},
        glm::vec3{0.0f, 0.0f, -1.0f}
    );

    worldState.elapsedSimulationSeconds = lowSunTimestampSeconds;
    const auto lowSunAstronomy = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        worldState.elapsedSimulationSeconds
    );
    const glm::vec3 lowSunSurfaceDirection =
        projectSunDirectionToSurfaceLocal(lowSunAstronomy.sunDirectionUnit, worldState.surfaceAnchor);

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> lowSunTerrainVacuumPixels;
    const bool lowSunTerrainVacuumOk = renderOffscreenFrame(
        perspectiveProjection * terrainDownwardView,
        surfaceCameraPosition,
        lowSunSurfaceDirection,
        "terrain_lowsun_0pa.ppm",
        lowSunTerrainVacuumPixels
    );
    const RegionLuminanceStatistics lowSunTerrainVacuumStatistics = measureRegionStatistics(
        lowSunTerrainVacuumPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 200U, 110U, 440U, 250U, 25.0
    );

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> lowSunTerrainOneBarPixels;
    const bool lowSunTerrainOneBarOk = renderOffscreenFrame(
        perspectiveProjection * terrainDownwardView,
        surfaceCameraPosition,
        lowSunSurfaceDirection,
        "terrain_lowsun_1bar.ppm",
        lowSunTerrainOneBarPixels
    );
    const RegionLuminanceStatistics lowSunTerrainOneBarStatistics = measureRegionStatistics(
        lowSunTerrainOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 200U, 110U, 440U, 250U, 25.0
    );

    // Deep night side (sin(elevation) ~= -0.540459) on identical flat 320 K basalt.
    worldState.elapsedSimulationSeconds = deepNightTimestampSeconds;
    const auto deepNightAstronomy = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        worldState.elapsedSimulationSeconds
    );
    const glm::vec3 deepNightSunSurfaceDirection =
        projectSunDirectionToSurfaceLocal(deepNightAstronomy.sunDirectionUnit, worldState.surfaceAnchor);

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> deepNightTerrainVacuumPixels;
    const bool deepNightTerrainVacuumOk = renderOffscreenFrame(
        perspectiveProjection * terrainDownwardView,
        surfaceCameraPosition,
        deepNightSunSurfaceDirection,
        "terrain_deepnight_0pa.ppm",
        deepNightTerrainVacuumPixels
    );
    const RegionLuminanceStatistics deepNightTerrainVacuumStatistics = measureRegionStatistics(
        deepNightTerrainVacuumPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 200U, 110U, 440U, 250U, 1.0
    );

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> deepNightTerrainOneBarPixels;
    const bool deepNightTerrainOneBarOk = renderOffscreenFrame(
        perspectiveProjection * terrainDownwardView,
        surfaceCameraPosition,
        deepNightSunSurfaceDirection,
        "terrain_deepnight_1bar.ppm",
        deepNightTerrainOneBarPixels
    );
    const RegionLuminanceStatistics deepNightTerrainOneBarStatistics = measureRegionStatistics(
        deepNightTerrainOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 200U, 110U, 440U, 250U, 1.0
    );

    // Cast shadow behind the 65 m cliff wall under daytime Sun: camera sits on the shadowed flat basalt plain
    // at origin (0, 15, 0) while the wall sits at +10..+22 m along horizontalSunDirection casting a sharp
    // shadow across (0, 0, 0). At 0 Pa vacuum, shadow loses atmospheric Rayleigh blue bounce; at 1 bar it retains it.
    worldState.elapsedSimulationSeconds = daytimeTimestampSeconds;
    const bool shadowWallUploadOk = uploadFlatSurfaceWithOptionalWall(true, horizontalSunDirection);
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> shadowPlainVacuumPixels;
    const bool shadowPlainVacuumOk =
        shadowWallUploadOk &&
        renderOffscreenFrame(
            perspectiveProjection * terrainDownwardView,
            surfaceCameraPosition,
            daytimeSunSurface,
            "terrain_shadow_0pa.ppm",
            shadowPlainVacuumPixels
        );
    const RegionLuminanceStatistics shadowPlainVacuumStatistics = measureRegionStatistics(
        shadowPlainVacuumPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 240U, 140U, 400U, 220U, 1.0
    );

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> shadowPlainOneBarPixels;
    const bool shadowPlainOneBarOk = renderOffscreenFrame(
        perspectiveProjection * terrainDownwardView,
        surfaceCameraPosition,
        daytimeSunSurface,
        "terrain_shadow_1bar.ppm",
        shadowPlainOneBarPixels
    );
    const RegionLuminanceStatistics shadowPlainOneBarStatistics = measureRegionStatistics(
        shadowPlainOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 240U, 140U, 400U, 220U, 1.0
    );

    // Restore flat terrain before Orbital Globe checks.
    const bool restoreFlatAfterShadowOk = uploadFlatSurfaceWithOptionalWall(false, horizontalSunDirection);

    // 5. Orbital Globe view: Sun disc rendered at exact subsolarDirectionEcef past the limb and occluded by the planet.
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.cameraState.orbitalUnlitEnabled = false;
    worldState.cameraState.orbitalFlatMapEnabled = false;

    const glm::vec3 sunDirectionEarthCentered = glm::normalize(glm::vec3{
        static_cast<float>(daytimeAstronomy.sunDirectionUnit.coordinateX),
        static_cast<float>(daytimeAstronomy.sunDirectionUnit.coordinateY),
        static_cast<float>(daytimeAstronomy.sunDirectionUnit.coordinateZ),
    });
    const glm::vec3 orbitalReferenceUp =
        (std::abs(sunDirectionEarthCentered.y) < 0.9f) ? glm::vec3{0.0f, 1.0f, 0.0f} : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 orbitalSideAxis = glm::normalize(glm::cross(orbitalReferenceUp, sunDirectionEarthCentered));

    // Unoccluded Sun past the limb: eye offset 20 units to the side of the radius-10 globe, looking along +sunDirectionEarthCentered.
    const glm::vec3 orbitalPastLimbEye = orbitalSideAxis * 20.0f - sunDirectionEarthCentered * 12.0f;
    const glm::mat4 orbitalPastLimbView = glm::lookAtRH(
        orbitalPastLimbEye,
        orbitalPastLimbEye + sunDirectionEarthCentered * 30.0f,
        orbitalReferenceUp
    );
    std::vector<std::uint8_t> orbitalSunVisiblePixels;
    const bool orbitalSunVisibleOk = renderOffscreenFrame(
        perspectiveProjection * orbitalPastLimbView,
        orbitalPastLimbEye,
        sunDirectionEarthCentered,
        "sky_orbital_sun_visible.ppm",
        orbitalSunVisiblePixels
    );
    const RegionLuminanceStatistics orbitalSunCenterStatistics = measureRegionStatistics(
        orbitalSunVisiblePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 317U, 177U, 323U, 183U, 200.0
    );

    // Eclipsed Sun behind the planet globe: eye at -22 * sunDirectionEarthCentered looking straight through origin toward Sun.
    const glm::vec3 orbitalEclipseEye = -sunDirectionEarthCentered * 22.0f;
    const glm::mat4 orbitalEclipseView = glm::lookAtRH(
        orbitalEclipseEye,
        glm::vec3{0.0f, 0.0f, 0.0f},
        orbitalReferenceUp
    );
    std::vector<std::uint8_t> orbitalSunEclipsedPixels;
    const bool orbitalSunEclipsedOk = renderOffscreenFrame(
        perspectiveProjection * orbitalEclipseView,
        orbitalEclipseEye,
        sunDirectionEarthCentered,
        "sky_orbital_sun_eclipsed.ppm",
        orbitalSunEclipsedPixels
    );
    const RegionLuminanceStatistics orbitalEclipseCenterStatistics = measureRegionStatistics(
        orbitalSunEclipsedPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 317U, 177U, 323U, 183U, 200.0
    );

    // 5b. Orbital Globe night hemisphere pressure coupling: at 101,325 Pa the same eclipsed cold dark side
    // receives subtle 1-bar atmospheric night fill, whereas at 0 Pa vacuum it is exact zero.
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> orbitalSunEclipsedOneBarPixels;
    const bool orbitalSunEclipsedOneBarOk = renderOffscreenFrame(
        perspectiveProjection * orbitalEclipseView,
        orbitalEclipseEye,
        sunDirectionEarthCentered,
        "sky_orbital_sun_eclipsed_1bar.ppm",
        orbitalSunEclipsedOneBarPixels
    );
    const RegionLuminanceStatistics orbitalEclipseOneBarCenterStatistics = measureRegionStatistics(
        orbitalSunEclipsedOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 317U, 177U, 323U, 183U, 1.0
    );

    // 10. #126 P2 review regression 1: High-altitude Surface/Fly (1,000 km above atmosphere) looking at
    //     low-elevation Sun (+0.23012 deg, vFov = 0.14 rad): changing surface pressure 0 Pa -> 101,325 Pa
    //     and switching Surface/Fly -> Orbital must keep the Sun disc at the exact same geometric screen Y.
    auto measureSunDiscCentroidY = [&](const std::vector<std::uint8_t>& pixelBuffer) -> double {
        double weightedRowSum = 0.0;
        double weightSum = 0.0;
        for (std::uint32_t row = 0U; row < renderHeight; ++row) {
            for (std::uint32_t column = 0U; column < renderWidth; ++column) {
                const std::size_t byteOffset = (static_cast<std::size_t>(row) * renderWidth + column) * 4U;
                const double red = static_cast<double>(isBlueGreenRedAlpha ? pixelBuffer[byteOffset + 2U] : pixelBuffer[byteOffset + 0U]);
                const double green = static_cast<double>(pixelBuffer[byteOffset + 1U]);
                const double blue = static_cast<double>(isBlueGreenRedAlpha ? pixelBuffer[byteOffset + 0U] : pixelBuffer[byteOffset + 2U]);
                const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                if (luminance >= 160.0) {
                    weightedRowSum += static_cast<double>(row) * luminance;
                    weightSum += luminance;
                }
            }
        }
        return (weightSum > 0.0) ? (weightedRowSum / weightSum) : -1.0;
    };

    constexpr float kHighAltitudeMeters = 1000000.0f;
    constexpr float kHighAltitudeSunElevationRadians = 0.23012f * (3.14159265358979323846f / 180.0f);
    const glm::vec3 highAltitudeSunDirectionEnu = glm::normalize(glm::vec3{
        std::cos(kHighAltitudeSunElevationRadians),
        std::sin(kHighAltitudeSunElevationRadians),
        0.0f,
    });
    const glm::vec3 highAltitudeSunDirectionEcef = glm::normalize(
        glm::vec3{
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateZ),
        } * highAltitudeSunDirectionEnu.x +
        glm::vec3{
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
        } * highAltitudeSunDirectionEnu.y
    );

    const float renderAspectRatio = static_cast<float>(renderWidth) / static_cast<float>(renderHeight);
    const float savedVerticalFieldOfViewRadians = worldState.cameraState.verticalFieldOfViewRadians;
    const bool savedWalkModeEnabled = worldState.cameraState.isWalkModeEnabled;
    worldState.cameraState.isWalkModeEnabled = false;
    worldState.cameraState.verticalFieldOfViewRadians = 0.14f;
    worldState.cameraState.surfaceYawRadians = 0.5f * 3.14159265358979323846f; // East (+X)
    worldState.cameraState.surfacePitchRadians = kHighAltitudeSunElevationRadians;
    worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, kHighAltitudeMeters, 0.0f};
    const glm::mat4 highAltitudeSurfaceViewProjection =
        engine::camera::computeReversedZProjectionMatrix(0.14f, renderAspectRatio, 0.08f, 50000000.0f) *
        engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);

    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> highAltitudeVacuumPixels;
    const bool highAltitudeVacuumOk = renderOffscreenFrame(
        highAltitudeSurfaceViewProjection,
        worldState.cameraState.surfacePositionMeters,
        highAltitudeSunDirectionEnu,
        "sky_1000km_0pa.ppm",
        highAltitudeVacuumPixels
    );
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> highAltitudeOneBarPixels;
    const bool highAltitudeOneBarOk = renderOffscreenFrame(
        highAltitudeSurfaceViewProjection,
        worldState.cameraState.surfacePositionMeters,
        highAltitudeSunDirectionEnu,
        "sky_1000km_1bar.ppm",
        highAltitudeOneBarPixels
    );

    // Same geometric viewing ray from Orbital mode looking strictly along highAltitudeSunDirectionEcef away from globe.
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    const glm::vec3 highAltitudeOrbitalUp = glm::normalize(glm::vec3{
        static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
        static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
        static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
    });
    const glm::vec3 highAltitudeOrbitalEye = highAltitudeOrbitalUp * 18.0f;
    const glm::mat4 highAltitudeOrbitalViewProjection =
        engine::camera::computeReversedZProjectionMatrix(0.14f, renderAspectRatio, 0.1f, 500.0f) *
        glm::lookAt(highAltitudeOrbitalEye, highAltitudeOrbitalEye + highAltitudeSunDirectionEcef, highAltitudeOrbitalUp);
    std::vector<std::uint8_t> highAltitudeOrbitalPixels;
    const bool highAltitudeOrbitalOk = renderOffscreenFrame(
        highAltitudeOrbitalViewProjection,
        highAltitudeOrbitalEye,
        highAltitudeSunDirectionEcef,
        "sky_1000km_orbital.ppm",
        highAltitudeOrbitalPixels
    );

    const double sunCentroidVacuumY = measureSunDiscCentroidY(highAltitudeVacuumPixels);
    const double sunCentroidOneBarY = measureSunDiscCentroidY(highAltitudeOneBarPixels);
    const double sunCentroidOrbitalY = measureSunDiscCentroidY(highAltitudeOrbitalPixels);
    const bool highAltitudeRefractionZeroShift =
        highAltitudeVacuumOk && highAltitudeOneBarOk && highAltitudeOrbitalOk &&
        (sunCentroidVacuumY > 170.0 && sunCentroidVacuumY < 190.0) &&
        (std::abs(sunCentroidOneBarY - sunCentroidVacuumY) < 0.25) &&
        (std::abs(sunCentroidOrbitalY - sunCentroidVacuumY) < 0.50);

    // Compare the unsaturated solar corona outside the disc. Its optical depth and incident radiance
    // match beyond the atmosphere, so a change in display brightness would reveal an exposure jump.
    bool highAltitudeExposureContinuous = false;
    if (highAltitudeOneBarOk && highAltitudeOrbitalOk) {
        const auto flyCorona = measureRegionStatistics(
            highAltitudeOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 340U, 174U, 350U, 186U, 1.0
        );
        const auto orbitalCorona = measureRegionStatistics(
            highAltitudeOrbitalPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 340U, 174U, 350U, 186U, 1.0
        );
        const double maximumChannelDifference = std::max({
            std::abs(flyCorona.meanRed - orbitalCorona.meanRed),
            std::abs(flyCorona.meanGreen - orbitalCorona.meanGreen),
            std::abs(flyCorona.meanBlue - orbitalCorona.meanBlue),
        });
        // One 8-bit display code accommodates projection and rasterization rounding between coordinate frames.
        highAltitudeExposureContinuous = orbitalCorona.meanLuminance > 10.0 && maximumChannelDifference <= 1.0;
        std::printf(
            "[test-gpu] Fly/Orbital solar corona: flyLuma=%.2f orbitLuma=%.2f maxDelta=%.2f/255\n",
            flyCorona.meanLuminance, orbitalCorona.meanLuminance, maximumChannelDifference
        );
    }

    // 11. #126 P2 review regression 2: Authoritative zero solar irradiance (0 W/m^2) darkens cold terrain
    //     in BOTH Surface and Orbital modes at BOTH 0 Pa vacuum AND 101,325 Pa 1-bar pressure (no unpowered
    //     atmospheric airglow at 0 W/m^2), whereas positive irradiance lights both.
    worldState.cameraState.verticalFieldOfViewRadians = savedVerticalFieldOfViewRadians;
    worldState.cameraState.isWalkModeEnabled = savedWalkModeEnabled;
    const double savedPresentSolarConstant =
        worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;

    // 11a. Surface mode looking straight down at cold flat basalt under overhead Sun: 0 W/m^2 (0 Pa & 1 bar) vs positive.
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, 18.0f, 0.0f};
    worldState.cameraState.surfaceYawRadians = 0.0f;
    worldState.cameraState.surfacePitchRadians = -1.45f;
    const glm::mat4 downwardTerrainViewProjection =
        engine::camera::computeReversedZProjectionMatrix(
            worldState.cameraState.verticalFieldOfViewRadians, renderAspectRatio, 0.08f, 5000000.0f
        ) *
        engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);
    const glm::vec3 overheadSunEnu = glm::normalize(glm::vec3{0.15f, 0.96f, 0.22f});

    worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = 0.0;
    std::vector<std::uint8_t> surfaceZeroIrradiancePixels;
    const bool surfaceZeroIrradianceOk = renderOffscreenFrame(
        downwardTerrainViewProjection,
        worldState.cameraState.surfacePositionMeters,
        overheadSunEnu,
        "sky_surface_0wm2.ppm",
        surfaceZeroIrradiancePixels
    );
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> surfaceZeroIrradianceOneBarPixels;
    const bool surfaceZeroIrradianceOneBarOk = renderOffscreenFrame(
        downwardTerrainViewProjection,
        worldState.cameraState.surfacePositionMeters,
        deepNightSunSurfaceDirection,
        "sky_surface_0wm2_1bar.ppm",
        surfaceZeroIrradianceOneBarPixels
    );
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = savedPresentSolarConstant;
    std::vector<std::uint8_t> surfacePositiveIrradiancePixels;
    const bool surfacePositiveIrradianceOk = renderOffscreenFrame(
        downwardTerrainViewProjection,
        worldState.cameraState.surfacePositionMeters,
        overheadSunEnu,
        "sky_surface_poswm2.ppm",
        surfacePositiveIrradiancePixels
    );
    const RegionLuminanceStatistics surfaceZeroIrradianceStats = measureRegionStatistics(
        surfaceZeroIrradiancePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 240U, 140U, 400U, 220U, 1.0
    );
    const RegionLuminanceStatistics surfaceZeroIrradianceOneBarStats = measureRegionStatistics(
        surfaceZeroIrradianceOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 240U, 140U, 400U, 220U, 1.0
    );
    const RegionLuminanceStatistics surfacePositiveIrradianceStats = measureRegionStatistics(
        surfacePositiveIrradiancePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 240U, 140U, 400U, 220U, 1.0
    );

    // 11b. Orbital mode looking at the sunlit hemisphere of the cold globe: 0 W/m^2 (0 Pa & 1 bar) vs positive.
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    const glm::vec3 orbitalSunlitEye = sunDirectionEarthCentered * 26.0f;
    const glm::mat4 orbitalSunlitViewProjection =
        engine::camera::computeReversedZProjectionMatrix(
            worldState.cameraState.verticalFieldOfViewRadians, renderAspectRatio, 0.1f, 500.0f
        ) *
        glm::lookAt(orbitalSunlitEye, glm::vec3{0.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 1.0f, 0.0f});

    worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = 0.0;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    std::vector<std::uint8_t> orbitalZeroIrradiancePixels;
    const bool orbitalZeroIrradianceOk = renderOffscreenFrame(
        orbitalSunlitViewProjection,
        orbitalSunlitEye,
        sunDirectionEarthCentered,
        "sky_orbital_0wm2.ppm",
        orbitalZeroIrradiancePixels
    );
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    std::vector<std::uint8_t> orbitalZeroIrradianceOneBarPixels;
    const bool orbitalZeroIrradianceOneBarOk = renderOffscreenFrame(
        orbitalSunlitViewProjection,
        orbitalSunlitEye,
        sunDirectionEarthCentered,
        "sky_orbital_0wm2_1bar.ppm",
        orbitalZeroIrradianceOneBarPixels
    );
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = savedPresentSolarConstant;
    std::vector<std::uint8_t> orbitalPositiveIrradiancePixels;
    const bool orbitalPositiveIrradianceOk = renderOffscreenFrame(
        orbitalSunlitViewProjection,
        orbitalSunlitEye,
        sunDirectionEarthCentered,
        "sky_orbital_poswm2.ppm",
        orbitalPositiveIrradiancePixels
    );
    const RegionLuminanceStatistics orbitalZeroIrradianceStats = measureRegionStatistics(
        orbitalZeroIrradiancePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 290U, 150U, 350U, 210U, 1.0
    );
    const RegionLuminanceStatistics orbitalZeroIrradianceOneBarStats = measureRegionStatistics(
        orbitalZeroIrradianceOneBarPixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 290U, 150U, 350U, 210U, 1.0
    );
    const RegionLuminanceStatistics orbitalPositiveIrradianceStats = measureRegionStatistics(
        orbitalPositiveIrradiancePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, 290U, 150U, 350U, 210U, 1.0
    );

    const bool authoritativeSolarIrradianceCoupled =
        surfaceZeroIrradianceOk && surfaceZeroIrradianceOneBarOk && surfacePositiveIrradianceOk &&
        orbitalZeroIrradianceOk && orbitalZeroIrradianceOneBarOk && orbitalPositiveIrradianceOk &&
        (surfaceZeroIrradianceStats.peakLuminance == 0.0) &&
        (surfaceZeroIrradianceOneBarStats.peakLuminance == 0.0) &&
        (surfacePositiveIrradianceStats.meanLuminance > 40.0) &&
        (orbitalZeroIrradianceStats.peakLuminance == 0.0) &&
        (orbitalZeroIrradianceOneBarStats.peakLuminance == 0.0) &&
        (orbitalPositiveIrradianceStats.meanLuminance > 30.0);

    // Look past the reference sphere from the same physical height in both render coordinate systems.
    // The center ray's impact parameter is radius + 8 km. The upper image includes rays above the atmosphere.
    const auto verifyAtmosphericLimb = [&](bool orbitalView) {
        const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
        constexpr double cameraHeightMeters = 125000.0;
        constexpr double tangentHeightMeters = 8000.0;
        constexpr float verticalFieldOfViewRadians = 0.21f;
        const double cosineElevation = (planetRadiusMeters + tangentHeightMeters) /
            (planetRadiusMeters + cameraHeightMeters);
        const glm::vec3 viewDirection{
            static_cast<float>(cosineElevation),
            static_cast<float>(-std::sqrt(1.0 - cosineElevation * cosineElevation)),
            0.0f,
        };
        engine::world::switchActiveViewMode(worldState, orbitalView
            ? engine::camera::ViewMode::OrbitalGlobe : engine::camera::ViewMode::SurfaceVoxels);
        const glm::vec3 cameraPosition{0.0f, orbitalView
            ? static_cast<float>(engine::globe::orbitalGlobeRenderRadius *
                (planetRadiusMeters + cameraHeightMeters) / planetRadiusMeters)
            : static_cast<float>(cameraHeightMeters), 0.0f};
        const glm::mat4 viewProjection = engine::camera::computeReversedZProjectionMatrix(
            verticalFieldOfViewRadians, renderAspectRatio, orbitalView ? 0.1f : 0.08f,
            orbitalView ? 500.0f : 20000000.0f
        ) * glm::lookAtRH(
            cameraPosition, cameraPosition + viewDirection * (orbitalView ? 1.0f : 1000.0f),
            glm::vec3{0.0f, 1.0f, 0.0f}
        );

        worldState.cameraState.isWalkModeEnabled = false;
        const glm::vec3 daySunDirection{0.0f, 1.0f, 0.0f};
        worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
        std::vector<std::uint8_t> vacuumPixels;
        const bool vacuumRendered = renderOffscreenFrame(
            viewProjection, cameraPosition, daySunDirection,
            orbitalView ? "limb_orbit_vacuum.ppm" : "limb_fly_vacuum.ppm", vacuumPixels
        );
        const double vacuumFrameMilliseconds = static_cast<double>(lastOffscreenRenderNanoseconds) * 1.0e-6;
        worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
        std::vector<std::uint8_t> dayPixels;
        const bool dayRendered = renderOffscreenFrame(
            viewProjection, cameraPosition, daySunDirection,
            orbitalView ? "limb_orbit_day.ppm" : "limb_fly_day.ppm", dayPixels
        );
        const double dayFrameMilliseconds = static_cast<double>(lastOffscreenRenderNanoseconds) * 1.0e-6;
        std::vector<std::uint8_t> nightPixels;
        const bool nightRendered = renderOffscreenFrame(
            viewProjection, cameraPosition, -daySunDirection,
            orbitalView ? "limb_orbit_night.ppm" : "limb_fly_night.ppm", nightPixels
        );
        if (!vacuumRendered || !dayRendered || !nightRendered) {
            return false;
        }

        const auto bandLuminance = [&](const std::vector<std::uint8_t>& pixels, std::uint32_t centerRow) {
            return measureRegionStatistics(
                pixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha, renderWidth / 2U - 8U,
                centerRow - 2U, renderWidth / 2U + 8U, centerRow + 2U, 0.0
            ).meanLuminance;
        };
        const double vacuumLimb = bandLuminance(vacuumPixels, renderHeight / 2U);
        if (orbitalView) {
            worldState.cameraState.orbitalUnlitEnabled = true;
            std::vector<std::uint8_t> unlitPixels;
            const bool unlitRendered = renderOffscreenFrame(
                viewProjection, cameraPosition, daySunDirection, nullptr, unlitPixels
            );
            worldState.cameraState.orbitalUnlitEnabled = false;
            if (!unlitRendered || std::abs(bandLuminance(unlitPixels, renderHeight / 2U) - vacuumLimb) >= 1.0) {
                std::fprintf(stderr, "[test-gpu] FAILED (#272 unlit orbital limb)\n");
                return false;
            }
        }
        const double dayLimb = bandLuminance(dayPixels, renderHeight / 2U);
        const double nightLimb = bandLuminance(nightPixels, renderHeight / 2U);
        const double spacePressureDifference = std::abs(bandLuminance(dayPixels, 8U) - bandLuminance(vacuumPixels, 8U));
        double maximumAdjacentBandChange = 0.0;
        double previousBand = dayLimb - vacuumLimb;
        for (std::uint32_t row = renderHeight / 2U - 4U; row >= 8U; row -= 4U) {
            const double pressureDifference = bandLuminance(dayPixels, row) - bandLuminance(vacuumPixels, row);
            maximumAdjacentBandChange = std::max(maximumAdjacentBandChange, std::abs(previousBand - pressureDifference));
            previousBand = pressureDifference;
        }
        bool smoothSunrise = true;
        if (orbitalView) {
            // Sweep a sunrise across the tangent point. Use 0.1 bar to keep transmitted light measurable
            // even near a grazing solar path. A narrow central band samples the same ray for every frame.
            worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 10132.5;
            const glm::vec3 tangentNormal = glm::normalize(glm::vec3{0.0f, 1.0f, 0.0f} -
                viewDirection.y * viewDirection);
            const float tangentHorizonRadians = static_cast<float>(
                -std::acos(planetRadiusMeters / (planetRadiusMeters + tangentHeightMeters))
            );
            constexpr std::size_t sunriseSampleCount = 49U;
            double firstLuminance = 0.0;
            double previousLuminance = 0.0;
            double maximumSunriseStep = 0.0;
            for (std::size_t sampleIndex = 0U; sampleIndex < sunriseSampleCount; ++sampleIndex) {
                const float solarElevationRadians = tangentHorizonRadians +
                    (static_cast<float>(sampleIndex) - 24.0f) * 0.0005f;
                const glm::vec3 risingSunDirection = tangentNormal * std::sin(solarElevationRadians) +
                    glm::vec3{0.0f, 0.0f, std::cos(solarElevationRadians)};
                std::vector<std::uint8_t> sunrisePixels;
                if (!renderOffscreenFrame(viewProjection, cameraPosition, risingSunDirection, nullptr, sunrisePixels)) {
                    return false;
                }
                const double luminance = measureRegionStatistics(
                    sunrisePixels.data(), renderWidth, renderHeight, isBlueGreenRedAlpha,
                    renderWidth / 2U - 1U, renderHeight / 2U - 1U,
                    renderWidth / 2U + 1U, renderHeight / 2U + 1U, 0.0
                ).meanLuminance;
                if (sampleIndex == 0U) {
                    firstLuminance = luminance;
                } else {
                    maximumSunriseStep = std::max(maximumSunriseStep, std::abs(luminance - previousLuminance));
                }
                previousLuminance = luminance;
            }
            const double sunriseRange = previousLuminance - firstLuminance;
            // Each increment is about one tenth of the solar radius. Allow several display codes
            // of change per increment, including quantization and tone mapping.
            smoothSunrise = sunriseRange > 5.0 && maximumSunriseStep < 6.0;
            std::printf(
                "[test-gpu] #272 0.1 bar limb sunrise: luma %.2f -> %.2f, maxStep=%.2f (%s)\n",
                firstLuminance, previousLuminance, maximumSunriseStep, smoothSunrise ? "PASS" : "FAIL"
            );
        }
        const bool passed = smoothSunrise && dayLimb > vacuumLimb + 20.0 && dayLimb > nightLimb + 20.0 &&
            spacePressureDifference < 1.0 && maximumAdjacentBandChange < 18.0;
        std::printf(
            "[test-gpu] #272 %s limb luma: vacuum=%.2f day=%.2f night=%.2f outerDelta=%.2f bandStep=%.2f frameMs(vacuum/day)=%.2f/%.2f (%s)\n",
            orbitalView ? "orbit" : "fly", vacuumLimb, dayLimb, nightLimb,
            spacePressureDifference, maximumAdjacentBandChange, vacuumFrameMilliseconds, dayFrameMilliseconds,
            passed ? "PASS" : "FAIL"
        );
        return passed;
    };
    const bool flyAtmosphericLimb = verifyAtmosphericLimb(false);
    const bool orbitalAtmosphericLimb = verifyAtmosphericLimb(true);

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTargetTexture);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTargetTexture);
    worldRenderer.shutdown();
    simulationEngine.shutdown();

    const bool surfaceSunVisibleAndVacuumDark =
        (sunDiscCenterStatistics.peakLuminance > 200.0) &&
        (sunDiscCenterStatistics.brightPixelCount >= 4U) &&
        (surroundingVacuumStatistics.meanLuminance < 15.0);
    const bool surfaceTerrainOccludesSun =
        (occludedCenterStatistics.peakLuminance < 140.0) &&
        (occludedCenterStatistics.brightPixelCount == 0U);
    const bool nightSkyDarkWithStars =
        (nightSkyStatisticsBefore.meanLuminance < 10.0) &&
        (nightSkyStatisticsBefore.brightPixelCount >= 10U) &&
        (nightSkyStatisticsAfter.meanLuminance < 10.0) &&
        (nightSkyStatisticsAfter.brightPixelCount >= 10U);
    const bool starfieldRotatesWithSpinPhase =
        (rotatedStarPixelCount >= 20U) &&
        (spinRotationAngleErrorRadians < 1.0e-3);
    const bool atmosphericRayleighGated =
        (vacuumAwayStatistics.meanLuminance < 10.0) &&
        (oneBarAwayStatistics.meanLuminance > 35.0) &&
        (oneBarAwayStatistics.meanBlue > oneBarAwayStatistics.meanRed * 1.35) &&
        ((oneBarAwayStatistics.peakLuminance - oneBarAwayStatistics.meanLuminance) < 35.0);
    const bool orbitalSunAndEclipseValid =
        (orbitalSunCenterStatistics.peakLuminance > 200.0) &&
        (orbitalSunCenterStatistics.brightPixelCount >= 4U) &&
        (orbitalEclipseCenterStatistics.peakLuminance < 120.0) &&
        (orbitalEclipseCenterStatistics.brightPixelCount == 0U);

    const double lowSunVacuumBlueToRed =
        lowSunTerrainVacuumStatistics.meanBlue / std::max(lowSunTerrainVacuumStatistics.meanRed, 1.0e-3);
    const double lowSunOneBarBlueToRed =
        lowSunTerrainOneBarStatistics.meanBlue / std::max(lowSunTerrainOneBarStatistics.meanRed, 1.0e-3);
    const bool terrainLowSunPressureCoupled =
        (bestLowSunElevationError < 0.005) &&
        (lowSunTerrainVacuumStatistics.meanLuminance > lowSunTerrainOneBarStatistics.meanLuminance * 3.0) &&
        (lowSunVacuumBlueToRed > lowSunOneBarBlueToRed * 2.5);
    const bool terrainShadowScatteringPressureCoupled =
        (shadowPlainVacuumStatistics.meanLuminance == 0.0) &&
        (shadowPlainOneBarStatistics.meanLuminance > 6.0) &&
        (shadowPlainOneBarStatistics.meanBlue > shadowPlainOneBarStatistics.meanRed * 3.0);
    const bool terrainDeepNightPressureCoupled =
        (bestDeepNightElevationError < 0.005) &&
        (deepNightTerrainVacuumStatistics.peakLuminance == 0.0) &&
        (deepNightTerrainVacuumStatistics.meanRed == 0.0) &&
        (deepNightTerrainVacuumStatistics.meanGreen == 0.0) &&
        (deepNightTerrainVacuumStatistics.meanBlue == 0.0) &&
        (deepNightTerrainOneBarStatistics.meanBlue > 0.5) &&
        (deepNightTerrainOneBarStatistics.meanLuminance > 0.05);
    const bool orbitalNightPressureCoupled =
        (orbitalEclipseCenterStatistics.peakLuminance == 0.0) &&
        (orbitalEclipseOneBarCenterStatistics.peakLuminance > 0.5);

    const bool allPassed =
        foundDaytime && foundNighttime &&
        surfaceSunOk && occludedSunOk && nightBeforeOk && nightAfterOk &&
        vacuumAwayOk && oneBarAwayOk &&
        lowSunTerrainVacuumOk && lowSunTerrainOneBarOk &&
        deepNightTerrainVacuumOk && deepNightTerrainOneBarOk &&
        shadowPlainVacuumOk && shadowPlainOneBarOk && restoreFlatAfterShadowOk &&
        orbitalSunVisibleOk && orbitalSunEclipsedOk && orbitalSunEclipsedOneBarOk &&
        surfaceSunVisibleAndVacuumDark && surfaceTerrainOccludesSun &&
        nightSkyDarkWithStars && starfieldRotatesWithSpinPhase &&
        atmosphericRayleighGated &&
        terrainLowSunPressureCoupled && terrainShadowScatteringPressureCoupled &&
        terrainDeepNightPressureCoupled && orbitalNightPressureCoupled &&
        orbitalSunAndEclipseValid &&
        highAltitudeRefractionZeroShift && highAltitudeExposureContinuous && authoritativeSolarIrradianceCoupled &&
        flyAtmosphericLimb && orbitalAtmosphericLimb;

    if (!allPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (sky/sun #126): surfSunPeak=%.1f (bright=%u) vacMean=%.2f occlPeak=%.1f "
            "| nightMean=%.2f (stars=%u -> %u, rotChanged=%u, spinErr=%.2e) "
            "| sky 0Pa=%.2f vs 1bar=(R=%.1f G=%.1f B=%.1f luma=%.1f) "
            "| lowSun(sin=%.4f) 0Pa=(%.2f/%.2f/%.2f luma=%.2f B/R=%.2f) vs 1bar=(%.2f/%.2f/%.2f luma=%.2f B/R=%.2f) "
            "| shadow 0Pa=%.2f vs 1bar=(%.2f/%.2f/%.2f luma=%.2f) "
            "| deepNight(sin=%.4f) 0Pa=(%.2f/%.2f/%.2f peak=%.2f) vs 1bar=(%.2f/%.2f/%.2f luma=%.2f) "
            "| orbSunPeak=%.1f (bright=%u) eclipse0PaPeak=%.1f eclipse1BarPeak=%.2f "
            "| 1000kmSunY(0Pa=%.2f 1bar=%.2f orb=%.2f) | 0Wm2(surf=%.2f/%.1f orb=%.2f/%.1f)\n",
            sunDiscCenterStatistics.peakLuminance, sunDiscCenterStatistics.brightPixelCount,
            surroundingVacuumStatistics.meanLuminance, occludedCenterStatistics.peakLuminance,
            nightSkyStatisticsBefore.meanLuminance, nightSkyStatisticsBefore.brightPixelCount,
            nightSkyStatisticsAfter.brightPixelCount, rotatedStarPixelCount, spinRotationAngleErrorRadians,
            vacuumAwayStatistics.meanLuminance, oneBarAwayStatistics.meanRed, oneBarAwayStatistics.meanGreen,
            oneBarAwayStatistics.meanBlue, oneBarAwayStatistics.meanLuminance,
            static_cast<double>(lowSunSurfaceDirection.y),
            lowSunTerrainVacuumStatistics.meanRed, lowSunTerrainVacuumStatistics.meanGreen, lowSunTerrainVacuumStatistics.meanBlue,
            lowSunTerrainVacuumStatistics.meanLuminance, lowSunVacuumBlueToRed,
            lowSunTerrainOneBarStatistics.meanRed, lowSunTerrainOneBarStatistics.meanGreen, lowSunTerrainOneBarStatistics.meanBlue,
            lowSunTerrainOneBarStatistics.meanLuminance, lowSunOneBarBlueToRed,
            shadowPlainVacuumStatistics.meanLuminance,
            shadowPlainOneBarStatistics.meanRed, shadowPlainOneBarStatistics.meanGreen, shadowPlainOneBarStatistics.meanBlue,
            shadowPlainOneBarStatistics.meanLuminance,
            static_cast<double>(deepNightSunSurfaceDirection.y),
            deepNightTerrainVacuumStatistics.meanRed, deepNightTerrainVacuumStatistics.meanGreen,
            deepNightTerrainVacuumStatistics.meanBlue, deepNightTerrainVacuumStatistics.peakLuminance,
            deepNightTerrainOneBarStatistics.meanRed, deepNightTerrainOneBarStatistics.meanGreen,
            deepNightTerrainOneBarStatistics.meanBlue, deepNightTerrainOneBarStatistics.meanLuminance,
            orbitalSunCenterStatistics.peakLuminance, orbitalSunCenterStatistics.brightPixelCount,
            orbitalEclipseCenterStatistics.peakLuminance, orbitalEclipseOneBarCenterStatistics.peakLuminance,
            sunCentroidVacuumY, sunCentroidOneBarY, sunCentroidOrbitalY,
            surfaceZeroIrradianceStats.peakLuminance, surfacePositiveIrradianceStats.meanLuminance,
            orbitalZeroIrradianceStats.peakLuminance, orbitalPositiveIrradianceStats.meanLuminance
        );
        return false;
    }

    std::printf(
        "[test-gpu] Physical Sun, Sky Dome & Pressure-Coupled Terrain (#126): surfSunPeak=%.1f (bright=%u) vacMean=%.2f occlPeak=%.1f "
        "| nightMean=%.2f (stars=%u -> %u, rotChanged=%u, spinErr=%.2e rad) "
        "| sky 0Pa=%.2f vs 1bar=(R=%.1f G=%.1f B=%.1f luma=%.1f) "
        "| lowSun(sin=%.4f) 0Pa=(%.2f/%.2f/%.2f luma=%.2f B/R=%.2f) vs 1bar=(%.2f/%.2f/%.2f luma=%.2f B/R=%.2f) "
        "| shadow 0Pa=%.2f vs 1bar=(%.2f/%.2f/%.2f luma=%.2f) "
        "| deepNight(sin=%.4f) 0Pa=(%.2f/%.2f/%.2f) vs 1bar=(%.2f/%.2f/%.2f) "
        "| orbSunPeak=%.1f (bright=%u) eclipse0PaPeak=%.1f eclipse1BarPeak=%.2f "
        "| 1000kmSunY(0Pa=%.2f 1bar=%.2f orb=%.2f) | 0Wm2(surf=%.2f/%.1f orb=%.2f/%.1f)\n",
        sunDiscCenterStatistics.peakLuminance, sunDiscCenterStatistics.brightPixelCount,
        surroundingVacuumStatistics.meanLuminance, occludedCenterStatistics.peakLuminance,
        nightSkyStatisticsBefore.meanLuminance, nightSkyStatisticsBefore.brightPixelCount,
        nightSkyStatisticsAfter.brightPixelCount, rotatedStarPixelCount, spinRotationAngleErrorRadians,
        vacuumAwayStatistics.meanLuminance, oneBarAwayStatistics.meanRed, oneBarAwayStatistics.meanGreen,
        oneBarAwayStatistics.meanBlue, oneBarAwayStatistics.meanLuminance,
        static_cast<double>(lowSunSurfaceDirection.y),
        lowSunTerrainVacuumStatistics.meanRed, lowSunTerrainVacuumStatistics.meanGreen, lowSunTerrainVacuumStatistics.meanBlue,
        lowSunTerrainVacuumStatistics.meanLuminance, lowSunVacuumBlueToRed,
        lowSunTerrainOneBarStatistics.meanRed, lowSunTerrainOneBarStatistics.meanGreen, lowSunTerrainOneBarStatistics.meanBlue,
        lowSunTerrainOneBarStatistics.meanLuminance, lowSunOneBarBlueToRed,
        shadowPlainVacuumStatistics.meanLuminance,
        shadowPlainOneBarStatistics.meanRed, shadowPlainOneBarStatistics.meanGreen, shadowPlainOneBarStatistics.meanBlue,
        shadowPlainOneBarStatistics.meanLuminance,
        static_cast<double>(deepNightSunSurfaceDirection.y),
        deepNightTerrainVacuumStatistics.meanRed, deepNightTerrainVacuumStatistics.meanGreen, deepNightTerrainVacuumStatistics.meanBlue,
        deepNightTerrainOneBarStatistics.meanRed, deepNightTerrainOneBarStatistics.meanGreen, deepNightTerrainOneBarStatistics.meanBlue,
        orbitalSunCenterStatistics.peakLuminance, orbitalSunCenterStatistics.brightPixelCount,
        orbitalEclipseCenterStatistics.peakLuminance, orbitalEclipseOneBarCenterStatistics.peakLuminance,
        sunCentroidVacuumY, sunCentroidOneBarY, sunCentroidOrbitalY,
        surfaceZeroIrradianceStats.peakLuminance, surfacePositiveIrradianceStats.meanLuminance,
        orbitalZeroIrradianceStats.peakLuminance, orbitalPositiveIrradianceStats.meanLuminance
    );
    return true;
}

} // namespace derivean::application::test
