#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>

namespace derivean::render::archetypeFluid {
namespace {

constexpr std::uint32_t vertexWaveTileResolution =
    static_cast<std::uint32_t>(simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot::gridResolution);
constexpr std::uint32_t vertexWaveBytesPerHalfFloatTexel = 8U;
constexpr std::uint32_t vertexWaveTileByteCount =
    vertexWaveTileResolution * vertexWaveTileResolution * vertexWaveBytesPerHalfFloatTexel;
constexpr std::uint32_t vertexWaveTransferBufferByteCount = 2U * vertexWaveTileByteCount;

static_assert(vertexWaveTileByteCount == 32768U);
static_assert(vertexWaveTransferBufferByteCount == 65536U);

[[nodiscard]] SDL_GPUTexture* createVertexWaveFieldTexture(SDL_GPUDevice* gpuDevice) noexcept {
    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = vertexWaveTileResolution;
    textureInformation.height = vertexWaveTileResolution;
    textureInformation.layer_count_or_depth = 1U;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

[[nodiscard]] bool uploadVertexWaveFieldPair(SDL_GPUCommandBuffer* commandBuffer,
                                             SDL_GPUTransferBuffer* stagingTransferBuffer,
                                             SDL_GPUTexture* swellFieldTexture, SDL_GPUTexture* chopFieldTexture,
                                             bool cycleDestinationTextures) noexcept {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 2U> targetTextures{swellFieldTexture, chopFieldTexture};
    for (std::uint32_t textureIndex = 0U; textureIndex < targetTextures.size(); ++textureIndex) {
        const SDL_GPUTextureTransferInfo transferSource{stagingTransferBuffer, textureIndex * vertexWaveTileByteCount,
                                                        vertexWaveTileResolution, vertexWaveTileResolution};
        const SDL_GPUTextureRegion destinationRegion{targetTextures[textureIndex], 0U, 0U, 0U, 0U, 0U,
                                                     vertexWaveTileResolution,     vertexWaveTileResolution,
                                                     1U};
        SDL_UploadToGPUTexture(copyPass, &transferSource, &destinationRegion, cycleDestinationTextures);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

[[nodiscard]] std::int64_t quantizeWaveParameter(double value, double scaleFactor) noexcept {
    if (!std::isfinite(value)) {
        return 0;
    }
    constexpr double maximumQuantizedMagnitude = 4.5e15;
    return static_cast<std::int64_t>(
        std::llround(std::clamp(value * scaleFactor, -maximumQuantizedMagnitude, maximumQuantizedMagnitude)));
}

void mixWaveHashInteger(std::uint64_t& hashStateInOut, std::int64_t quantizedValue) noexcept {
    constexpr std::uint64_t hashMultiplierPrime = 1099511628211ULL;
    hashStateInOut ^= static_cast<std::uint64_t>(quantizedValue);
    hashStateInOut *= hashMultiplierPrime;
}

} // namespace

ArchetypeFluidVertexWaveTextures::~ArchetypeFluidVertexWaveTextures() {
    release();
}

ArchetypeFluidVertexWaveTextures::UploadedWaveFieldKey ArchetypeFluidVertexWaveTextures::buildUploadKey(
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept {
    UploadedWaveFieldKey key{};
    if (!snapshot.active) {
        return key;
    }
    key.active = true;
    key.planetSeed = snapshot.planetSeed;
    key.dominantFaceIndex = snapshot.dominantFaceIndex;
    key.quantizedElapsedTime = quantizeWaveParameter(snapshot.elapsedSeconds, 1000.0);
    key.quantizedWaveHeight = static_cast<std::int32_t>(
        std::clamp<std::int64_t>(quantizeWaveParameter(snapshot.significantWaveHeightMeters, 1000.0),
                                 std::numeric_limits<std::int32_t>::min(), std::numeric_limits<std::int32_t>::max()));

    std::uint64_t windHash = 14695981039346656037ULL;
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.dominantWindDirectionWorldUnit.coordinateX, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.dominantWindDirectionWorldUnit.coordinateY, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.dominantWindDirectionWorldUnit.coordinateZ, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.swellRootVarianceMeters, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.chopRootVarianceMeters, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.swellSlopeVariance, 100000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.chopSlopeVariance, 100000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.capillaryRippleSlopeScale, 100000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.dominantWindAngleRadians, 10000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.peakWavenumberRadiansPerMeter, 100000.0));
    mixWaveHashInteger(windHash, quantizeWaveParameter(snapshot.boundedStokesSteepnessCoefficient, 10000.0));
    key.quantizedWindHash = windHash;
    return key;
}

bool ArchetypeFluidVertexWaveTextures::initialize(SDL_GPUDevice* gpuDevice) noexcept {
    if (waveFieldSampler_ != nullptr) {
        return true;
    }
    if (gpuDevice == nullptr) {
        return false;
    }

    gpuDevice_ = gpuDevice;
    swellFieldTexture_ = createVertexWaveFieldTexture(gpuDevice_);
    chopFieldTexture_ = swellFieldTexture_ != nullptr ? createVertexWaveFieldTexture(gpuDevice_) : nullptr;
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                              vertexWaveTransferBufferByteCount, 0U};
    stagingTransferBuffer_ =
        chopFieldTexture_ != nullptr ? SDL_CreateGPUTransferBuffer(gpuDevice_, &transferInformation) : nullptr;
    if (stagingTransferBuffer_ != nullptr) {
        SDL_GPUSamplerCreateInfo samplerInformation{};
        samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
        samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        waveFieldSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    }
    if (waveFieldSampler_ == nullptr) {
        release();
        return false;
    }

    uploadedKey_ = UploadedWaveFieldKey{};
    hasUploadedState_ = false;
    hasPendingUpload_ = false;
    return true;
}

bool ArchetypeFluidVertexWaveTextures::ensureInitializedAndUpdated(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || swellFieldTexture_ == nullptr ||
        chopFieldTexture_ == nullptr || stagingTransferBuffer_ == nullptr) {
        return false;
    }
    const UploadedWaveFieldKey currentKey = buildUploadKey(snapshot);
    if (hasUploadedState_ && currentKey == uploadedKey_) {
        return true;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* stagingBytes = static_cast<std::byte*>(mappedMemory);
    if (snapshot.active) {
        std::memcpy(stagingBytes, snapshot.swellTileHalfFloatRgba.data(), vertexWaveTileByteCount);
        std::memcpy(stagingBytes + vertexWaveTileByteCount, snapshot.chopTileHalfFloatRgba.data(),
                    vertexWaveTileByteCount);
    } else {
        std::memset(stagingBytes, 0, vertexWaveTransferBufferByteCount);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);

    if (!uploadVertexWaveFieldPair(commandBuffer, stagingTransferBuffer_, swellFieldTexture_, chopFieldTexture_,
                                   hasUploadedState_)) {
        return false;
    }
    uploadedKey_ = currentKey;
    hasUploadedState_ = true;
    hasPendingUpload_ = true;
    return true;
}

void ArchetypeFluidVertexWaveTextures::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted && hasPendingUpload_) {
        hasUploadedState_ = false;
    }
    hasPendingUpload_ = false;
}

void ArchetypeFluidVertexWaveTextures::bindVertexSamplers(SDL_GPURenderPass* renderPass,
                                                          std::uint32_t firstSlot) const noexcept {
    if (renderPass == nullptr || swellFieldTexture_ == nullptr || chopFieldTexture_ == nullptr ||
        waveFieldSampler_ == nullptr) {
        return;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> bindings{{
        {swellFieldTexture_, waveFieldSampler_},
        {chopFieldTexture_, waveFieldSampler_},
    }};
    SDL_BindGPUVertexSamplers(renderPass, firstSlot, bindings.data(), static_cast<Uint32>(bindings.size()));
}

void ArchetypeFluidVertexWaveTextures::release() noexcept {
    if (gpuDevice_ != nullptr) {
        if (waveFieldSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(gpuDevice_, waveFieldSampler_);
        }
        if (stagingTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);
        }
        if (chopFieldTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, chopFieldTexture_);
        }
        if (swellFieldTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, swellFieldTexture_);
        }
    }
    gpuDevice_ = nullptr;
    swellFieldTexture_ = nullptr;
    chopFieldTexture_ = nullptr;
    stagingTransferBuffer_ = nullptr;
    waveFieldSampler_ = nullptr;
    uploadedKey_ = {};
    hasUploadedState_ = false;
    hasPendingUpload_ = false;
}

} // namespace derivean::render::archetypeFluid
