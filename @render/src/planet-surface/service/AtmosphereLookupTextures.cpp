// Cohesive RAII GPU service (270 lines): owns 256x64 direct transmittance and 64x36x32 aerial-perspective froxel 3D
// compute lookup textures, split transmittance/froxel recording passes, and submission commit lifecycle.
#include "planet-surface/service/AtmosphereLookupTextures.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/BuildAtmosphereLookupUniforms.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"

#include <array>

namespace derivean::render::world {
namespace {

[[nodiscard]] SDL_GPUTexture* createAerialFroxelTexture3d(SDL_GPUDevice* device) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = aerialPerspectiveFroxelWidthTexels,
        .height = aerialPerspectiveFroxelHeightTexels,
        .layer_count_or_depth = aerialPerspectiveFroxelDepthSlices,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] SDL_GPUTexture* createDirectTransmittanceTexture2d(SDL_GPUDevice* device) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = atmosphereDirectTransmittanceWidthTexels,
        .height = atmosphereDirectTransmittanceHeightTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

void releaseTextureHandleIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

} // namespace

AtmosphereLookupTextures::~AtmosphereLookupTextures() {
    release();
}

bool AtmosphereLookupTextures::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUSampler* sampler = graphicsDevice.linearClampSampler();
    if (gpuDevice == nullptr || sampler == nullptr) {
        return SDL_SetError("AtmosphereLookupTextures requires an initialized graphics device");
    }
    device_ = gpuDevice;
    linearClampSampler_ = sampler;
    froxelBakePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeAerialPerspectiveFroxels.comp",
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = aerialPerspectiveFroxelThreadGroupSize,
        .threadCountY = aerialPerspectiveFroxelThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    transmittanceBakePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeAtmosphereTransmittance.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = atmosphereDirectTransmittanceThreadGroupSize,
        .threadCountY = atmosphereDirectTransmittanceThreadGroupSize,
        .threadCountZ = 1U,
    });
    aerialInscatterTexture_ = createAerialFroxelTexture3d(device_);
    aerialOpticalDepthTexture_ = createAerialFroxelTexture3d(device_);
    directTransmittanceTexture_ = createDirectTransmittanceTexture2d(device_);
    froxelTexturesInitialized_ = hasPendingFroxelInitialization_ = false;
    transmittanceTextureBaked_ = hasPendingTransmittanceBake_ = false;
    samplingUniforms_ = {};
    if (froxelBakePipeline_ == nullptr || transmittanceBakePipeline_ == nullptr || aerialInscatterTexture_ == nullptr ||
        aerialOpticalDepthTexture_ == nullptr || directTransmittanceTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void AtmosphereLookupTextures::release() noexcept {
    releaseTextureHandleIfValid(device_, directTransmittanceTexture_);
    releaseTextureHandleIfValid(device_, aerialOpticalDepthTexture_);
    releaseTextureHandleIfValid(device_, aerialInscatterTexture_);
    device_ = nullptr;
    froxelBakePipeline_ = nullptr;
    transmittanceBakePipeline_ = nullptr;
    linearClampSampler_ = nullptr;
    samplingUniforms_ = {};
    lastBakedTransmittanceUniforms_ = {};
    pendingTransmittanceUniforms_ = {};
    froxelTexturesInitialized_ = hasPendingFroxelInitialization_ = false;
    transmittanceTextureBaked_ = hasPendingTransmittanceBake_ = false;
}

void AtmosphereLookupTextures::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingFroxelInitialization_) {
            froxelTexturesInitialized_ = true;
        }
        if (hasPendingTransmittanceBake_) {
            lastBakedTransmittanceUniforms_ = pendingTransmittanceUniforms_;
            transmittanceTextureBaked_ = true;
        }
    }
    hasPendingFroxelInitialization_ = false;
    hasPendingTransmittanceBake_ = false;
}

bool AtmosphereLookupTextures::prepareSamplingAndTransmittancePass(SDL_GPUCommandBuffer* commandBuffer,
                                                                   const PlanetSurfacePreparedFrame& preparedFrame,
                                                                   std::uint32_t targetWidthPixels,
                                                                   std::uint32_t targetHeightPixels,
                                                                   const std::optional<SDL_Rect>& viewport,
                                                                   bool surfaceGeometryVisible) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || froxelBakePipeline_ == nullptr ||
        transmittanceBakePipeline_ == nullptr || aerialInscatterTexture_ == nullptr ||
        aerialOpticalDepthTexture_ == nullptr || directTransmittanceTexture_ == nullptr) {
        return false;
    }

    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const float viewportOriginX = hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f;
    const float viewportOriginY = hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f;
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;

    const PlanetSurfaceUniforms& surfaceUniforms = preparedFrame.surfaceUniforms;
    const bool atmosphereActive = surfaceUniforms.solarIrradianceAndLightingOptions.z > 0.0f;
    const bool solarEclipseShadowPossible = surfaceUniforms.regionalGeometry.y != 0U;
    const bool hasValidViewport = viewportWidthPixels > 0U && viewportHeightPixels > 0U;
    const bool froxelLookupActive =
        surfaceGeometryVisible && atmosphereActive && !solarEclipseShadowPossible && hasValidViewport;
    const bool directTransmittanceActive = surfaceGeometryVisible && atmosphereActive;

    const float maximumDistanceMeters = resolveMaximumAerialFroxelDistanceMeters(surfaceUniforms);
    const glm::vec3 normalizedAfterglowRgb =
        evaluateNormalizedSunsetAfterglowRgb(surfaceUniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.y,
                                             surfaceUniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.x);
    const float valleyHazeObserverNormalizedHeight =
        std::clamp(surfaceUniforms.flashlightConeAndReferenceDistance.w, 0.0f, 32.0f);
    const float valleyHazeObserverDensity = std::exp(-valleyHazeObserverNormalizedHeight);
    samplingUniforms_.viewportOriginAndInverseSize = {
        viewportOriginX,
        viewportOriginY,
        hasValidViewport ? (1.0f / static_cast<float>(viewportWidthPixels)) : 0.0f,
        hasValidViewport ? (1.0f / static_cast<float>(viewportHeightPixels)) : 0.0f,
    };
    samplingUniforms_.aerialRangeAndLookupFlags = {
        maximumDistanceMeters,
        maximumDistanceMeters > 0.0f ? (1.0f / maximumDistanceMeters) : 0.0f,
        froxelLookupActive ? 1.0f : 0.0f,
        directTransmittanceActive ? 1.0f : 0.0f,
    };
    samplingUniforms_.normalizedAfterglowAndReserved = {normalizedAfterglowRgb, valleyHazeObserverDensity};

    // 1. Re-bake the 256x64 direct Beer-Lambert transmittance lookup texture strictly on atmospheric parameter changes.
    const AtmosphereTransmittanceBakeUniforms transmittanceUniforms =
        buildAtmosphereTransmittanceBakeUniforms(surfaceUniforms, directTransmittanceActive);
    const bool transmittanceChanged = didAtmosphereTransmittanceBakeUniformsChange(
        transmittanceTextureBaked_, lastBakedTransmittanceUniforms_, transmittanceUniforms);
    if (transmittanceChanged && (directTransmittanceActive || !transmittanceTextureBaked_)) {
        const SDL_GPUStorageTextureReadWriteBinding transmittanceBinding{
            directTransmittanceTexture_, 0U, 0U, true, 0U, 0U, 0U};
        SDL_GPUComputePass* transmittancePass =
            SDL_BeginGPUComputePass(commandBuffer, &transmittanceBinding, 1U, nullptr, 0U);
        if (transmittancePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(transmittancePass, transmittanceBakePipeline_);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &transmittanceUniforms, sizeof(transmittanceUniforms));
        const std::uint32_t groupsX =
            atmosphereDirectTransmittanceWidthTexels / atmosphereDirectTransmittanceThreadGroupSize;
        const std::uint32_t groupsY =
            atmosphereDirectTransmittanceHeightTexels / atmosphereDirectTransmittanceThreadGroupSize;
        SDL_DispatchGPUCompute(transmittancePass, groupsX, groupsY, 1U);
        SDL_EndGPUComputePass(transmittancePass);
        pendingTransmittanceUniforms_ = transmittanceUniforms;
        hasPendingTransmittanceBake_ = true;
    }
    return true;
}

bool AtmosphereLookupTextures::recordAerialPerspectiveFroxelPass(
    SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfacePreparedFrame& preparedFrame,
    const VolumetricCloudNoiseTextures& volumetricCloudNoise, bool surfaceGeometryVisible) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || froxelBakePipeline_ == nullptr ||
        aerialInscatterTexture_ == nullptr || aerialOpticalDepthTexture_ == nullptr) {
        return false;
    }
    const bool froxelLookupActive = surfaceGeometryVisible && samplingUniforms_.aerialRangeAndLookupFlags.z > 0.5f;
    // 2. Bake the 64x36x32 aerial perspective + foreground volumetric cumulus froxel volume for the active frustum.
    if (!froxelLookupActive && froxelTexturesInitialized_) {
        return true;
    }
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> froxelBindings{{
        {aerialInscatterTexture_, 0U, 0U, true, 0U, 0U, 0U},
        {aerialOpticalDepthTexture_, 0U, 0U, true, 0U, 0U, 0U},
    }};
    SDL_GPUComputePass* froxelPass = SDL_BeginGPUComputePass(
        commandBuffer, froxelBindings.data(), static_cast<std::uint32_t>(froxelBindings.size()), nullptr, 0U);
    if (froxelPass == nullptr) {
        return false;
    }
    const float maximumDistanceMeters = samplingUniforms_.aerialRangeAndLookupFlags.x;
    const AerialPerspectiveFroxelBakeUniforms froxelUniforms =
        buildAerialPerspectiveFroxelBakeUniforms(preparedFrame, maximumDistanceMeters, froxelLookupActive);
    SDL_BindGPUComputePipeline(froxelPass, froxelBakePipeline_);
    volumetricCloudNoise.bindCompute(froxelPass, 0U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &froxelUniforms, sizeof(froxelUniforms));
    const std::uint32_t groupCountX =
        (aerialPerspectiveFroxelWidthTexels + aerialPerspectiveFroxelThreadGroupSize - 1U) /
        aerialPerspectiveFroxelThreadGroupSize;
    const std::uint32_t groupCountY =
        (aerialPerspectiveFroxelHeightTexels + aerialPerspectiveFroxelThreadGroupSize - 1U) /
        aerialPerspectiveFroxelThreadGroupSize;
    SDL_DispatchGPUCompute(froxelPass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(froxelPass);
    hasPendingFroxelInitialization_ = true;
    return true;
}

bool AtmosphereLookupTextures::prepareFrame(SDL_GPUCommandBuffer* commandBuffer,
                                            const PlanetSurfacePreparedFrame& preparedFrame,
                                            const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                            std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                            const std::optional<SDL_Rect>& viewport,
                                            bool surfaceGeometryVisible) noexcept {
    if (!prepareSamplingAndTransmittancePass(commandBuffer, preparedFrame, targetWidthPixels, targetHeightPixels,
                                             viewport, surfaceGeometryVisible)) {
        return false;
    }
    return recordAerialPerspectiveFroxelPass(commandBuffer, preparedFrame, volumetricCloudNoise,
                                             surfaceGeometryVisible);
}

void AtmosphereLookupTextures::bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSamplerSlot) const noexcept {
    if (renderPass == nullptr || aerialInscatterTexture_ == nullptr || aerialOpticalDepthTexture_ == nullptr ||
        directTransmittanceTexture_ == nullptr || linearClampSampler_ == nullptr) {
        return;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 3U> bindings{{
        {aerialInscatterTexture_, linearClampSampler_},
        {aerialOpticalDepthTexture_, linearClampSampler_},
        {directTransmittanceTexture_, linearClampSampler_},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, firstSamplerSlot, bindings.data(),
                                static_cast<std::uint32_t>(bindings.size()));
}

} // namespace derivean::render::world
