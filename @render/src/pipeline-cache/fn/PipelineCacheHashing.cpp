#include "pipeline-cache/fn/PipelineCacheHashing.hpp"

#include "pipeline-cache/constant/PipelineCacheConstants.hpp"
#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <SDL3/SDL_filesystem.h>
#include <SDL3/SDL_platform.h>
#include <SDL3/SDL_properties.h>
#include <SDL3/SDL_stdinc.h>
#include <cstdlib>
#include <mutex>
#include <string_view>

namespace derivean::render::pipelineCache {
namespace {

std::mutex processDefaultDirectoryMutex;
std::optional<std::filesystem::path> processDefaultDirectoryOverride;

[[nodiscard]] std::string readSafeStringProperty(SDL_PropertiesID propertiesIdentifier, const char* propertyName) {
    if (propertiesIdentifier == 0U || propertyName == nullptr) {
        return {};
    }
    const char* const propertyValue = SDL_GetStringProperty(propertiesIdentifier, propertyName, nullptr);
    return propertyValue != nullptr ? std::string(propertyValue) : std::string{};
}

[[nodiscard]] std::uint64_t combineStringWithHash(std::uint64_t baseHash, std::string_view text) noexcept {
    const std::uint64_t textHash = engine::stringIdentifier::computeFowlerNollVo1a64Bytes(text);
    const std::uint64_t withLength = combinePipelineCacheHashes(baseHash, static_cast<std::uint64_t>(text.size()));
    return combinePipelineCacheHashes(withLength, textHash);
}

[[nodiscard]] std::optional<std::filesystem::path> readEnvironmentDirectoryOverride() {
    const char* const rawEnvironmentPath = std::getenv(pipelineCacheDirectoryEnvironmentVariable);
    if (rawEnvironmentPath != nullptr && rawEnvironmentPath[0] != '\0') {
        return std::filesystem::path(rawEnvironmentPath);
    }
    return std::nullopt;
}

} // namespace

std::uint64_t computeByteSpanFowlerNollVo1a64(std::span<const std::uint8_t> bytes) noexcept {
    if (bytes.empty()) {
        return engine::stringIdentifier::emptyStringIdentifierValue;
    }
    std::uint64_t digest = engine::stringIdentifier::fowlerNollVo1a64OffsetBasis;
    for (const std::uint8_t byteValue : bytes) {
        digest ^= static_cast<std::uint64_t>(byteValue);
        digest *= engine::stringIdentifier::fowlerNollVo1a64Prime;
    }
    return digest != engine::stringIdentifier::emptyStringIdentifierValue
               ? digest
               : engine::stringIdentifier::nonEmptyZeroHashFallbackValue;
}

std::uint64_t combinePipelineCacheHashes(std::uint64_t baseHash, std::uint64_t value) noexcept {
    const std::uint64_t mixed = engine::stringIdentifier::mixStringIdentifierBucketHash(
        baseHash ^ engine::stringIdentifier::mixStringIdentifierBucketHash(
                       value + engine::stringIdentifier::splitMix64GoldenGamma));
    return mixed != engine::stringIdentifier::emptyStringIdentifierValue
               ? mixed
               : engine::stringIdentifier::nonEmptyZeroHashFallbackValue;
}

std::uint64_t computeEnvironmentFingerprintHash64(const PipelineCacheEnvironmentFingerprint& fingerprint) noexcept {
    std::uint64_t hashValue = engine::stringIdentifier::fowlerNollVo1a64OffsetBasis;
    hashValue = combineStringWithHash(hashValue, fingerprint.backendName);
    hashValue = combineStringWithHash(hashValue, fingerprint.deviceName);
    hashValue = combineStringWithHash(hashValue, fingerprint.driverName);
    hashValue = combineStringWithHash(hashValue, fingerprint.driverVersion);
    hashValue = combineStringWithHash(hashValue, fingerprint.driverInformation);
    hashValue = combineStringWithHash(hashValue, fingerprint.platformName);
    hashValue =
        combinePipelineCacheHashes(hashValue, static_cast<std::uint64_t>(fingerprint.supportedShaderFormatsMask));
    hashValue = combinePipelineCacheHashes(hashValue, static_cast<std::uint64_t>(fingerprint.embeddedShaderFormat));
    hashValue = combinePipelineCacheHashes(hashValue, static_cast<std::uint64_t>(sizeof(void*)));
    return hashValue;
}

PipelineCacheEnvironmentFingerprint queryGraphicsDeviceEnvironmentFingerprint(
    SDL_GPUDevice* gpuDevice, SDL_GPUShaderFormat embeddedShaderFormat) {
    PipelineCacheEnvironmentFingerprint fingerprint{};
    const char* const platformString = SDL_GetPlatform();
    fingerprint.platformName = platformString != nullptr ? std::string(platformString) : std::string("unknown");
    fingerprint.embeddedShaderFormat = static_cast<std::uint32_t>(embeddedShaderFormat);

    if (gpuDevice != nullptr) {
        const char* const backendDriverString = SDL_GetGPUDeviceDriver(gpuDevice);
        fingerprint.backendName =
            backendDriverString != nullptr ? std::string(backendDriverString) : std::string("unknown");
        fingerprint.supportedShaderFormatsMask = static_cast<std::uint32_t>(SDL_GetGPUShaderFormats(gpuDevice));

        const SDL_PropertiesID propertiesIdentifier = SDL_GetGPUDeviceProperties(gpuDevice);
        fingerprint.deviceName = readSafeStringProperty(propertiesIdentifier, SDL_PROP_GPU_DEVICE_NAME_STRING);
        fingerprint.driverName = readSafeStringProperty(propertiesIdentifier, SDL_PROP_GPU_DEVICE_DRIVER_NAME_STRING);
        fingerprint.driverVersion =
            readSafeStringProperty(propertiesIdentifier, SDL_PROP_GPU_DEVICE_DRIVER_VERSION_STRING);
        fingerprint.driverInformation =
            readSafeStringProperty(propertiesIdentifier, SDL_PROP_GPU_DEVICE_DRIVER_INFO_STRING);
    }
    fingerprint.fingerprintHash64 = computeEnvironmentFingerprintHash64(fingerprint);
    return fingerprint;
}

std::uint64_t computeComputePipelineLayoutHash64(const terrain::EmbeddedComputePipelineSpecification& specification,
                                                 bool isTerrainBundle) noexcept {
    std::uint64_t hashValue = engine::stringIdentifier::fowlerNollVo1a64OffsetBasis;
    hashValue = combinePipelineCacheHashes(hashValue, isTerrainBundle ? 2ULL : 1ULL);
    hashValue = combinePipelineCacheHashes(hashValue, specification.resourcePath.identifier.value);
    hashValue = combinePipelineCacheHashes(hashValue, specification.readOnlyStorageBufferCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.readWriteStorageBufferCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.readOnlyStorageTextureCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.readWriteStorageTextureCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.uniformBufferCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.samplerCount);
    hashValue = combinePipelineCacheHashes(hashValue, specification.threadCountX);
    hashValue = combinePipelineCacheHashes(hashValue, specification.threadCountY);
    hashValue = combinePipelineCacheHashes(hashValue, specification.threadCountZ);
    return hashValue;
}

std::uint64_t computeGraphicsShaderStageLayoutHash64(std::uint64_t resourceIdentifierValue,
                                                     SDL_GPUShaderStage shaderStage, std::uint32_t samplerCount,
                                                     std::uint32_t storageTextureCount,
                                                     std::uint32_t storageBufferCount,
                                                     std::uint32_t uniformBufferCount) noexcept {
    std::uint64_t hashValue = engine::stringIdentifier::fowlerNollVo1a64OffsetBasis;
    hashValue = combinePipelineCacheHashes(hashValue, resourceIdentifierValue);
    hashValue = combinePipelineCacheHashes(hashValue, static_cast<std::uint64_t>(shaderStage));
    hashValue = combinePipelineCacheHashes(hashValue, samplerCount);
    hashValue = combinePipelineCacheHashes(hashValue, storageTextureCount);
    hashValue = combinePipelineCacheHashes(hashValue, storageBufferCount);
    hashValue = combinePipelineCacheHashes(hashValue, uniformBufferCount);
    return hashValue;
}

std::uint64_t computeBinaryPipelineCacheKey64(std::uint64_t environmentFingerprintHash64,
                                              std::uint64_t pipelineIdentifierHash64, std::uint64_t shaderContentHash64,
                                              std::uint64_t pipelineLayoutHash64) noexcept {
    std::uint64_t hashValue = environmentFingerprintHash64;
    hashValue = combinePipelineCacheHashes(hashValue, pipelineIdentifierHash64);
    hashValue = combinePipelineCacheHashes(hashValue, shaderContentHash64);
    hashValue = combinePipelineCacheHashes(hashValue, pipelineLayoutHash64);
    return hashValue;
}

void setProcessDefaultPipelineCacheDirectoryOverride(std::optional<std::filesystem::path> directoryOverride) {
    const std::scoped_lock lock(processDefaultDirectoryMutex);
    processDefaultDirectoryOverride = std::move(directoryOverride);
}

std::filesystem::path resolvePipelineCacheDirectory(const std::optional<std::filesystem::path>& directoryOverride) {
    if (directoryOverride.has_value() && !directoryOverride->empty()) {
        return *directoryOverride;
    }
    if (auto environmentDirectory = readEnvironmentDirectoryOverride(); environmentDirectory.has_value()) {
        return *environmentDirectory;
    }
    {
        const std::scoped_lock lock(processDefaultDirectoryMutex);
        if (processDefaultDirectoryOverride.has_value() && !processDefaultDirectoryOverride->empty()) {
            return *processDefaultDirectoryOverride;
        }
    }
    char* const preferencePath = SDL_GetPrefPath("DeRivean", "DeRivean");
    if (preferencePath != nullptr) {
        std::filesystem::path resolved =
            std::filesystem::path(preferencePath) / std::string(defaultPipelineCacheSubdirectoryName);
        SDL_free(preferencePath);
        return resolved;
    }
    return std::filesystem::path(".out") / std::string(defaultPipelineCacheSubdirectoryName);
}

std::filesystem::path resolvePipelineCacheFilePath(const std::optional<std::filesystem::path>& directoryOverride) {
    return resolvePipelineCacheDirectory(directoryOverride) / std::string(defaultBinaryPipelineCacheFileName);
}

} // namespace derivean::render::pipelineCache
