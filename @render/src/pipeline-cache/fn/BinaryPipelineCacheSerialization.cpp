// Cohesive little-endian binary pipeline cache wire encoder/decoder and CRC-32 integrity validator (267 lines).
#include "pipeline-cache/fn/BinaryPipelineCacheSerialization.hpp"

#include "pipeline-cache/constant/PipelineCacheConstants.hpp"
#include "pipeline-cache/fn/PipelineCacheHashing.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <string_view>

namespace derivean::render::pipelineCache {
namespace {

void appendLittleEndianUint32(std::vector<std::uint8_t>& buffer, std::uint32_t value) {
    for (std::uint32_t shiftBits = 0U; shiftBits < 32U; shiftBits += 8U) {
        buffer.push_back(static_cast<std::uint8_t>((value >> shiftBits) & 0xFFU));
    }
}

void appendLittleEndianUint64(std::vector<std::uint8_t>& buffer, std::uint64_t value) {
    for (std::uint32_t shiftBits = 0U; shiftBits < 64U; shiftBits += 8U) {
        buffer.push_back(static_cast<std::uint8_t>((value >> shiftBits) & 0xFFULL));
    }
}

void writeLittleEndianUint32At(std::vector<std::uint8_t>& buffer, std::size_t byteOffset, std::uint32_t value) {
    for (std::uint32_t byteIndex = 0U; byteIndex < 4U; ++byteIndex) {
        buffer[byteOffset + byteIndex] = static_cast<std::uint8_t>((value >> (byteIndex * 8U)) & 0xFFU);
    }
}

void appendLengthPrefixedString(std::vector<std::uint8_t>& buffer, std::string_view text) {
    const std::size_t clampedLength = std::min<std::size_t>(text.size(), maximumBinaryPipelineCacheMetadataStringBytes);
    appendLittleEndianUint32(buffer, static_cast<std::uint32_t>(clampedLength));
    for (std::size_t characterIndex = 0U; characterIndex < clampedLength; ++characterIndex) {
        buffer.push_back(static_cast<std::uint8_t>(text[characterIndex]));
    }
}

void appendEntryRecord(std::vector<std::uint8_t>& buffer, const BinaryPipelineCacheEntryRecord& entry) {
    appendLittleEndianUint64(buffer, entry.cacheKey64);
    appendLittleEndianUint64(buffer, entry.pipelineIdentifierHash64);
    appendLittleEndianUint64(buffer, entry.shaderContentHash64);
    appendLittleEndianUint64(buffer, entry.pipelineLayoutHash64);
    appendLittleEndianUint64(buffer, entry.shaderBinaryByteCount);
    appendLittleEndianUint64(buffer, entry.compiledDurationMicroseconds);
    appendLittleEndianUint32(buffer, entry.pipelineKind);
    appendLittleEndianUint32(buffer, entry.colorTargetFormat);
    appendLittleEndianUint32(buffer, entry.warmVerificationCount);
    appendLittleEndianUint32(buffer, entry.entryFlags);
}

[[nodiscard]] bool readLittleEndianUint32(std::span<const std::uint8_t> bytes, std::size_t& readOffset,
                                          std::uint32_t& valueOut) noexcept {
    if (readOffset + 4U > bytes.size()) {
        return false;
    }
    std::uint32_t decoded = 0U;
    for (std::uint32_t byteIndex = 0U; byteIndex < 4U; ++byteIndex) {
        decoded |= static_cast<std::uint32_t>(bytes[readOffset + byteIndex]) << (byteIndex * 8U);
    }
    readOffset += 4U;
    valueOut = decoded;
    return true;
}

[[nodiscard]] bool readLittleEndianUint64(std::span<const std::uint8_t> bytes, std::size_t& readOffset,
                                          std::uint64_t& valueOut) noexcept {
    if (readOffset + 8U > bytes.size()) {
        return false;
    }
    std::uint64_t decoded = 0ULL;
    for (std::uint32_t byteIndex = 0U; byteIndex < 8U; ++byteIndex) {
        decoded |= static_cast<std::uint64_t>(bytes[readOffset + byteIndex]) << (byteIndex * 8U);
    }
    readOffset += 8U;
    valueOut = decoded;
    return true;
}

[[nodiscard]] bool readLengthPrefixedString(std::span<const std::uint8_t> bytes, std::size_t& readOffset,
                                            std::string& stringOut) {
    std::uint32_t stringByteCount = 0U;
    if (!readLittleEndianUint32(bytes, readOffset, stringByteCount) ||
        stringByteCount > maximumBinaryPipelineCacheMetadataStringBytes ||
        readOffset + static_cast<std::size_t>(stringByteCount) > bytes.size()) {
        return false;
    }
    stringOut.assign(reinterpret_cast<const char*>(bytes.data() + readOffset), stringByteCount);
    readOffset += static_cast<std::size_t>(stringByteCount);
    return true;
}

[[nodiscard]] bool readEntryRecord(std::span<const std::uint8_t> bytes, std::size_t& readOffset,
                                   BinaryPipelineCacheEntryRecord& entryOut) noexcept {
    return readLittleEndianUint64(bytes, readOffset, entryOut.cacheKey64) &&
           readLittleEndianUint64(bytes, readOffset, entryOut.pipelineIdentifierHash64) &&
           readLittleEndianUint64(bytes, readOffset, entryOut.shaderContentHash64) &&
           readLittleEndianUint64(bytes, readOffset, entryOut.pipelineLayoutHash64) &&
           readLittleEndianUint64(bytes, readOffset, entryOut.shaderBinaryByteCount) &&
           readLittleEndianUint64(bytes, readOffset, entryOut.compiledDurationMicroseconds) &&
           readLittleEndianUint32(bytes, readOffset, entryOut.pipelineKind) &&
           readLittleEndianUint32(bytes, readOffset, entryOut.colorTargetFormat) &&
           readLittleEndianUint32(bytes, readOffset, entryOut.warmVerificationCount) &&
           readLittleEndianUint32(bytes, readOffset, entryOut.entryFlags);
}

[[nodiscard]] std::uint32_t computeCacheChecksum32(std::span<const std::uint8_t> bytes) {
    // Checksum spans every byte outside the 4-byte checksum slot at [40, 44).
    std::vector<std::uint8_t> checksumInput;
    checksumInput.reserve(bytes.size());
    checksumInput.insert(checksumInput.end(), bytes.begin(), bytes.begin() + 40);
    checksumInput.insert(checksumInput.end(), 4U, 0U);
    checksumInput.insert(checksumInput.end(), bytes.begin() + 44, bytes.end());
    return static_cast<std::uint32_t>(engine::planetPersistence::computeArchiveChecksum(checksumInput) & 0xFFFFFFFFULL);
}

} // namespace

std::vector<std::uint8_t> serializeBinaryPipelineCache(const PipelineCacheEnvironmentFingerprint& fingerprint,
                                                       std::span<const BinaryPipelineCacheEntryRecord> entries) {
    const std::size_t cappedEntryCount =
        std::min<std::size_t>(entries.size(), static_cast<std::size_t>(maximumBinaryPipelineCacheEntryCount));

    std::vector<std::uint8_t> payload;
    payload.reserve(256U + cappedEntryCount * sizeof(BinaryPipelineCacheEntryRecord));
    appendLengthPrefixedString(payload, fingerprint.backendName);
    appendLengthPrefixedString(payload, fingerprint.deviceName);
    appendLengthPrefixedString(payload, fingerprint.driverName);
    appendLengthPrefixedString(payload, fingerprint.driverVersion);
    appendLengthPrefixedString(payload, fingerprint.driverInformation);
    appendLengthPrefixedString(payload, fingerprint.platformName);
    appendLittleEndianUint32(payload, fingerprint.supportedShaderFormatsMask);
    appendLittleEndianUint32(payload, fingerprint.embeddedShaderFormat);
    for (std::size_t entryIndex = 0U; entryIndex < cappedEntryCount; ++entryIndex) {
        appendEntryRecord(payload, entries[entryIndex]);
    }

    std::vector<std::uint8_t> serialized;
    serialized.reserve(static_cast<std::size_t>(binaryPipelineCacheHeaderByteCount) + payload.size());
    for (const char magicByte : binaryPipelineCacheFileMagic) {
        serialized.push_back(static_cast<std::uint8_t>(magicByte));
    }
    appendLittleEndianUint32(serialized, binaryPipelineCacheSchemaVersion);
    appendLittleEndianUint32(serialized, binaryPipelineCacheHeaderByteCount);
    appendLittleEndianUint64(serialized, fingerprint.fingerprintHash64);
    appendLittleEndianUint32(serialized, fingerprint.embeddedShaderFormat);
    appendLittleEndianUint32(serialized, static_cast<std::uint32_t>(cappedEntryCount));
    appendLittleEndianUint64(serialized, static_cast<std::uint64_t>(payload.size()));
    appendLittleEndianUint32(serialized, 0U); // Checksum placeholder at offset 40.
    appendLittleEndianUint32(serialized, 0U); // Reserved flags at offset 44.
    serialized.insert(serialized.end(), payload.begin(), payload.end());

    const std::uint32_t checksum32 = computeCacheChecksum32(serialized);
    writeLittleEndianUint32At(serialized, 40U, checksum32);
    return serialized;
}

DeserializedBinaryPipelineCache deserializeBinaryPipelineCache(
    std::span<const std::uint8_t> bytes, const PipelineCacheEnvironmentFingerprint& expectedFingerprint) {
    DeserializedBinaryPipelineCache result{};
    if (bytes.size() < binaryPipelineCacheHeaderByteCount || bytes.size() > maximumBinaryPipelineCacheFileBytes) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache file size outside valid bounds.";
        return result;
    }
    if (std::memcmp(bytes.data(), binaryPipelineCacheFileMagic.data(), binaryPipelineCacheFileMagic.size()) != 0) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache file magic header mismatch.";
        return result;
    }

    std::size_t readOffset = binaryPipelineCacheFileMagic.size();
    std::uint32_t schemaVersion = 0U;
    std::uint32_t headerByteCount = 0U;
    std::uint64_t headerFingerprintHash64 = 0U;
    std::uint32_t headerShaderFormat = 0U;
    std::uint32_t entryCount = 0U;
    std::uint64_t payloadByteCount = 0U;
    std::uint32_t storedChecksum32 = 0U;
    std::uint32_t reservedFlags = 0U;
    if (!readLittleEndianUint32(bytes, readOffset, schemaVersion) ||
        !readLittleEndianUint32(bytes, readOffset, headerByteCount) ||
        !readLittleEndianUint64(bytes, readOffset, headerFingerprintHash64) ||
        !readLittleEndianUint32(bytes, readOffset, headerShaderFormat) ||
        !readLittleEndianUint32(bytes, readOffset, entryCount) ||
        !readLittleEndianUint64(bytes, readOffset, payloadByteCount) ||
        !readLittleEndianUint32(bytes, readOffset, storedChecksum32) ||
        !readLittleEndianUint32(bytes, readOffset, reservedFlags)) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache header truncated.";
        return result;
    }
    static_cast<void>(reservedFlags);
    if (schemaVersion != binaryPipelineCacheSchemaVersion) {
        result.status = BinaryPipelineCacheLoadStatus::VersionMismatchRecovered;
        result.diagnosticMessage = "Pipeline cache schema version changed.";
        return result;
    }
    if (headerByteCount != binaryPipelineCacheHeaderByteCount ||
        payloadByteCount != static_cast<std::uint64_t>(bytes.size() - binaryPipelineCacheHeaderByteCount) ||
        entryCount > maximumBinaryPipelineCacheEntryCount) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache header byte counts invalid.";
        return result;
    }
    if (computeCacheChecksum32(bytes) != storedChecksum32) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache CRC-32 checksum mismatch.";
        return result;
    }

    PipelineCacheEnvironmentFingerprint storedFingerprint{};
    if (!readLengthPrefixedString(bytes, readOffset, storedFingerprint.backendName) ||
        !readLengthPrefixedString(bytes, readOffset, storedFingerprint.deviceName) ||
        !readLengthPrefixedString(bytes, readOffset, storedFingerprint.driverName) ||
        !readLengthPrefixedString(bytes, readOffset, storedFingerprint.driverVersion) ||
        !readLengthPrefixedString(bytes, readOffset, storedFingerprint.driverInformation) ||
        !readLengthPrefixedString(bytes, readOffset, storedFingerprint.platformName) ||
        !readLittleEndianUint32(bytes, readOffset, storedFingerprint.supportedShaderFormatsMask) ||
        !readLittleEndianUint32(bytes, readOffset, storedFingerprint.embeddedShaderFormat)) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache environment metadata truncated.";
        return result;
    }
    storedFingerprint.fingerprintHash64 = computeEnvironmentFingerprintHash64(storedFingerprint);
    if (storedFingerprint.fingerprintHash64 != headerFingerprintHash64 ||
        storedFingerprint.embeddedShaderFormat != headerShaderFormat) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache environment metadata hash mismatch.";
        return result;
    }
    if (!(storedFingerprint == expectedFingerprint)) {
        result.status = BinaryPipelineCacheLoadStatus::EnvironmentMismatchRecovered;
        result.environmentFingerprint = std::move(storedFingerprint);
        result.diagnosticMessage = "Pipeline cache GPU backend, device, driver, or OS fingerprint changed.";
        return result;
    }

    const std::size_t expectedEntryBytes =
        static_cast<std::size_t>(entryCount) * sizeof(BinaryPipelineCacheEntryRecord);
    if (readOffset + expectedEntryBytes != bytes.size()) {
        result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        result.diagnosticMessage = "Pipeline cache entry table length mismatch.";
        return result;
    }

    result.entries.reserve(entryCount);
    for (std::uint32_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        BinaryPipelineCacheEntryRecord entry{};
        if (!readEntryRecord(bytes, readOffset, entry)) {
            result.entries.clear();
            result.status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
            result.diagnosticMessage = "Pipeline cache entry decode failure.";
            return result;
        }
        result.entries.push_back(entry);
    }

    result.environmentFingerprint = std::move(storedFingerprint);
    result.status = BinaryPipelineCacheLoadStatus::LoadedValid;
    return result;
}

} // namespace derivean::render::pipelineCache
