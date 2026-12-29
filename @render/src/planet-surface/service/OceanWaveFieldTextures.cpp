// Cohesion note (~259 lines): owns the dual-cascade JONSWAP spectrum texture lifecycle, CPU-to-GPU upload, and vertex
// plus fragment sampler bindings shared by translucent ocean and fluid passes.
#include "planet-surface/service/OceanWaveFieldTextures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t oceanWaveTileResolution =
    static_cast<std::uint32_t>(simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot::gridResolution);
constexpr std::uint32_t oceanWaveBytesPerHalfFloatTexel = 8U;
constexpr std::uint32_t oceanWaveTileByteCount =
    oceanWaveTileResolution * oceanWaveTileResolution * oceanWaveBytesPerHalfFloatTexel;
constexpr std::uint32_t oceanWaveTransferBufferByteCount = 2U * oceanWaveTileByteCount;

static_assert(oceanWaveTileByteCount == 32768U);
static_assert(oceanWaveTransferBufferByteCount == 65536U);

[[nodiscard]] SDL_GPUTexture* createWaveFieldTexture(SDL_GPUDevice* gpuDevice) noexcept {
    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = oceanWaveTileResolution;
    textureInformation.height = oceanWaveTileResolution;
    textureInformation.layer_count_or_depth = 1U;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

[[nodiscard]] bool uploadWaveFieldPair(SDL_GPUCommandBuffer* commandBuffer,
                                       SDL_GPUTransferBuffer* stagingTransferBuffer, SDL_GPUTexture* swellFieldTexture,
                                       SDL_GPUTexture* chopFieldTexture, bool cycleDestinationTextures) noexcept {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 2U> targetTextures{swellFieldTexture, chopFieldTexture};
    for (std::uint32_t textureIndex = 0U; textureIndex < targetTextures.size(); ++textureIndex) {
        const SDL_GPUTextureTransferInfo transferSource{stagingTransferBuffer, textureIndex * oceanWaveTileByteCount,
                                                        oceanWaveTileResolution, oceanWaveTileResolution};
        const SDL_GPUTextureRegion destinationRegion{
            targetTextures[textureIndex], 0U, 0U, 0U, 0U, 0U, oceanWaveTileResolution, oceanWaveTileResolution, 1U};
        SDL_UploadToGPUTexture(copyPass, &transferSource, &destinationRegion, cycleDestinationTextures);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

[[nodiscard]] std::int64_t quantizeScaledDouble(double value, double scaleFactor) noexcept {
    if (!std::isfinite(value)) {
        return 0;
    }
    constexpr double maximumQuantizedMagnitude = 4.5e15;
    return static_cast<std::int64_t>(
        std::llround(std::clamp(value * scaleFactor, -maximumQuantizedMagnitude, maximumQuantizedMagnitude)));
}

void mixHashInteger(std::uint64_t& hashStateInOut, std::int64_t quantizedValue) noexcept {
    constexpr std::uint64_t hashMultiplierPrime = 1099511628211ULL;
    hashStateInOut ^= static_cast<std::uint64_t>(quantizedValue);
    hashStateInOut *= hashMultiplierPrime;
}

} // namespace

OceanWaveFieldTextures::~OceanWaveFieldTextures() {
    release();
}

OceanWaveFieldTextures::UploadedWaveFieldKey OceanWaveFieldTextures::buildUploadKey(
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept {
    UploadedWaveFieldKey key{};
    if (!snapshot.active) {
        return key;
    }
    key.active = true;
    key.planetSeed = snapshot.planetSeed;
    key.dominantFaceIndex = snapshot.dominantFaceIndex;
    key.quantizedElapsedTime = quantizeScaledDouble(snapshot.elapsedSeconds, 1000.0);
    key.quantizedWaveHeight = static_cast<std::int32_t>(
        std::clamp<std::int64_t>(quantizeScaledDouble(snapshot.significantWaveHeightMeters, 1000.0),
                                 std::numeric_limits<std::int32_t>::min(), std::numeric_limits<std::int32_t>::max()));

    std::uint64_t windHash = 14695981039346656037ULL;
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.dominantWindDirectionWorldUnit.coordinateX, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.dominantWindDirectionWorldUnit.coordinateY, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.dominantWindDirectionWorldUnit.coordinateZ, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.swellRootVarianceMeters, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.chopRootVarianceMeters, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.swellSlopeVariance, 100000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.chopSlopeVariance, 100000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.capillaryRippleSlopeScale, 100000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.dominantWindAngleRadians, 10000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.peakWavenumberRadiansPerMeter, 100000.0));
    mixHashInteger(windHash, quantizeScaledDouble(snapshot.boundedStokesSteepnessCoefficient, 10000.0));
    key.quantizedWindHash = windHash;
    return key;
}

bool OceanWaveFieldTextures::initialize(SDL_GPUDevice* gpuDevice) {
    if (waveFieldSampler_ != nullptr) {
        return true;
    }
    if (gpuDevice == nullptr) {
        return SDL_SetError("OceanWaveFieldTextures requires a valid GPU device");
    }

    gpuDevice_ = gpuDevice;
    swellFieldTexture_ = createWaveFieldTexture(gpuDevice_);
    chopFieldTexture_ = swellFieldTexture_ != nullptr ? createWaveFieldTexture(gpuDevice_) : nullptr;
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                              oceanWaveTransferBufferByteCount, 0U};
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

    void* mappedMemory = SDL_MapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_, false);
    if (mappedMemory == nullptr) {
        release();
        return false;
    }
    std::memset(mappedMemory, 0, oceanWaveTransferBufferByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (commandBuffer == nullptr) {
        release();
        return false;
    }
    if (!uploadWaveFieldPair(commandBuffer, stagingTransferBuffer_, swellFieldTexture_, chopFieldTexture_, false)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        release();
        return false;
    }
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        release();
        return false;
    }

    uploadedKey_ = UploadedWaveFieldKey{};
    hasUploadedState_ = true;
    hasPendingUpload_ = false;
    uploadCount_ = 0U;
    return true;
}

bool OceanWaveFieldTextures::update(SDL_GPUCommandBuffer* commandBuffer,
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
    std::memcpy(stagingBytes, snapshot.swellTileHalfFloatRgba.data(), oceanWaveTileByteCount);
    std::memcpy(stagingBytes + oceanWaveTileByteCount, snapshot.chopTileHalfFloatRgba.data(), oceanWaveTileByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);

    if (!uploadWaveFieldPair(commandBuffer, stagingTransferBuffer_, swellFieldTexture_, chopFieldTexture_, true)) {
        return false;
    }
    uploadedKey_ = currentKey;
    hasUploadedState_ = true;
    hasPendingUpload_ = true;
    ++uploadCount_;
    return true;
}

bool OceanWaveFieldTextures::matchesUploadedSnapshot(
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) const noexcept {
    return hasUploadedState_ && buildUploadKey(snapshot) == uploadedKey_;
}

void OceanWaveFieldTextures::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted && hasPendingUpload_) {
        hasUploadedState_ = false;
    }
    hasPendingUpload_ = false;
}

void OceanWaveFieldTextures::bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot) const noexcept {
    if (renderPass == nullptr || swellFieldTexture_ == nullptr || chopFieldTexture_ == nullptr ||
        waveFieldSampler_ == nullptr) {
        return;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> bindings{{
        {swellFieldTexture_, waveFieldSampler_},
        {chopFieldTexture_, waveFieldSampler_},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, firstSlot, bindings.data(), static_cast<Uint32>(bindings.size()));
}

void OceanWaveFieldTextures::bindVertex(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot) const noexcept {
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

void OceanWaveFieldTextures::release() noexcept {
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
    uploadCount_ = 0U;
}

} // namespace derivean::render::world
