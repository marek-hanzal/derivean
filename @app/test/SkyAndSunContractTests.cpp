// Cohesive Metal GPU verification for Issue #126: physical 1 AU Sun disc with Eddington limb darkening,
// Reversed-Z terrain and planetary globe occlusion, optical-depth-gated Rayleigh/Mie daytime sky dome
// (vacuum black at 0 Pa vs blue Rayleigh sky at 101,325 Pa), and deterministic sidereal starfield
// rotating with planetary spin phase from evaluatePlanetaryAstronomy (628 lines).
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/BuildSkyDomeUniforms.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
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

    auto renderOffscreenFrame = [&](
        const glm::mat4& viewProjectionMatrix,
        const glm::vec3& cameraPositionMeters,
        const glm::vec3& shadingDirectionUnit,
        const char* previewFileName,
        std::vector<std::uint8_t>& outputPixels
    ) -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        worldRenderer.drawWorld(
            commandBuffer,
            colorTargetTexture,
            depthTargetTexture,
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
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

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

    // Locate authoritative daytime (sunElevationSine > 0.55) and nighttime (sunElevationSine < -0.50) timestamps
    // directly from evaluatePlanetaryAstronomy at the active surface anchor.
    double daytimeTimestampSeconds = 0.0;
    double nighttimeTimestampSeconds = 0.0;
    bool foundDaytime = false;
    bool foundNighttime = false;
    for (int sampleStep = 0; sampleStep < 240 && (!foundDaytime || !foundNighttime); ++sampleStep) {
        const double candidateTimeSeconds = static_cast<double>(sampleStep) * 180.0;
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

    const bool allPassed =
        foundDaytime && foundNighttime &&
        surfaceSunOk && occludedSunOk && nightBeforeOk && nightAfterOk &&
        vacuumAwayOk && oneBarAwayOk && orbitalSunVisibleOk && orbitalSunEclipsedOk &&
        surfaceSunVisibleAndVacuumDark && surfaceTerrainOccludesSun &&
        nightSkyDarkWithStars && starfieldRotatesWithSpinPhase &&
        atmosphericRayleighGated && orbitalSunAndEclipseValid;

    if (!allPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (sky/sun #126): surfSunPeak=%.1f (bright=%u) vacMean=%.2f occlPeak=%.1f | nightMean=%.2f (stars=%u -> %u, rotChanged=%u, spinErr=%.2e) | 0Pa=%.2f vs 1bar=(R=%.1f G=%.1f B=%.1f luma=%.1f) | orbSunPeak=%.1f (bright=%u) eclipsePeak=%.1f\n",
            sunDiscCenterStatistics.peakLuminance, sunDiscCenterStatistics.brightPixelCount,
            surroundingVacuumStatistics.meanLuminance, occludedCenterStatistics.peakLuminance,
            nightSkyStatisticsBefore.meanLuminance, nightSkyStatisticsBefore.brightPixelCount,
            nightSkyStatisticsAfter.brightPixelCount, rotatedStarPixelCount, spinRotationAngleErrorRadians,
            vacuumAwayStatistics.meanLuminance, oneBarAwayStatistics.meanRed, oneBarAwayStatistics.meanGreen,
            oneBarAwayStatistics.meanBlue, oneBarAwayStatistics.meanLuminance,
            orbitalSunCenterStatistics.peakLuminance, orbitalSunCenterStatistics.brightPixelCount,
            orbitalEclipseCenterStatistics.peakLuminance
        );
        return false;
    }

    std::printf(
        "[test-gpu] Physical Sun, Sky Dome & Sidereal Starfield (#126): surfSunPeak=%.1f (bright=%u) vacMean=%.2f occlPeak=%.1f | nightMean=%.2f (stars=%u -> %u, rotChanged=%u, spinErr=%.2e rad) | 0Pa=%.2f vs 1bar=(R=%.1f G=%.1f B=%.1f luma=%.1f) | orbSunPeak=%.1f (bright=%u) eclipsePeak=%.1f\n",
        sunDiscCenterStatistics.peakLuminance, sunDiscCenterStatistics.brightPixelCount,
        surroundingVacuumStatistics.meanLuminance, occludedCenterStatistics.peakLuminance,
        nightSkyStatisticsBefore.meanLuminance, nightSkyStatisticsBefore.brightPixelCount,
        nightSkyStatisticsAfter.brightPixelCount, rotatedStarPixelCount, spinRotationAngleErrorRadians,
        vacuumAwayStatistics.meanLuminance, oneBarAwayStatistics.meanRed, oneBarAwayStatistics.meanGreen,
        oneBarAwayStatistics.meanBlue, oneBarAwayStatistics.meanLuminance,
        orbitalSunCenterStatistics.peakLuminance, orbitalSunCenterStatistics.brightPixelCount,
        orbitalEclipseCenterStatistics.peakLuminance
    );
    return true;
}

} // namespace derivean::application::test
