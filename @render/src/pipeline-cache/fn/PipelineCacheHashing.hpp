#pragma once

#include "pipeline-cache/schema/PipelineCacheEnvironmentFingerprint.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <span>

namespace derivean::render::pipelineCache {

[[nodiscard]] std::uint64_t computeByteSpanFowlerNollVo1a64(std::span<const std::uint8_t> bytes) noexcept;

[[nodiscard]] std::uint64_t combinePipelineCacheHashes(std::uint64_t baseHash, std::uint64_t value) noexcept;

[[nodiscard]] std::uint64_t computeEnvironmentFingerprintHash64(
    const PipelineCacheEnvironmentFingerprint& fingerprint) noexcept;

[[nodiscard]] PipelineCacheEnvironmentFingerprint queryGraphicsDeviceEnvironmentFingerprint(
    SDL_GPUDevice* gpuDevice, SDL_GPUShaderFormat embeddedShaderFormat);

[[nodiscard]] std::uint64_t computeComputePipelineLayoutHash64(
    const terrain::EmbeddedComputePipelineSpecification& specification, bool isTerrainBundle) noexcept;

[[nodiscard]] std::uint64_t computeGraphicsShaderStageLayoutHash64(
    std::uint64_t resourceIdentifierValue, SDL_GPUShaderStage shaderStage, std::uint32_t samplerCount,
    std::uint32_t storageTextureCount, std::uint32_t storageBufferCount, std::uint32_t uniformBufferCount) noexcept;

[[nodiscard]] std::uint64_t computeBinaryPipelineCacheKey64(std::uint64_t environmentFingerprintHash64,
                                                            std::uint64_t pipelineIdentifierHash64,
                                                            std::uint64_t shaderContentHash64,
                                                            std::uint64_t pipelineLayoutHash64) noexcept;

void setProcessDefaultPipelineCacheDirectoryOverride(std::optional<std::filesystem::path> directoryOverride);

[[nodiscard]] std::filesystem::path resolvePipelineCacheDirectory(
    const std::optional<std::filesystem::path>& directoryOverride);

[[nodiscard]] std::filesystem::path resolvePipelineCacheFilePath(
    const std::optional<std::filesystem::path>& directoryOverride);

} // namespace derivean::render::pipelineCache
