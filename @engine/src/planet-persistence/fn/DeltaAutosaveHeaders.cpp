#include "planet-persistence/fn/DeltaAutosaveHeaders.hpp"

#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"

#include <cstring>
#include <format>

namespace derivean::engine::planetPersistence {

std::array<std::uint8_t, deltaAutosaveFileHeaderByteSize> encodeDeltaAutosaveFileHeader(
    const DeltaAutosaveFileHeader& header) {
    BinaryArchiveWriter writer(deltaAutosaveFileHeaderByteSize);
    writer.writeFixedCharacterArray(header.formatMagic);
    writer.writeScalar(header.formatVersion);
    writer.writeScalar(header.headerFlags);
    writer.writeFixedByteArray(header.planetIdentityHash);
    writer.writeScalar(header.baseCheckpointStep);
    writer.writeScalar(header.baseSnapshotRevision);
    writer.writeScalar(header.latestGeneration);
    writer.writeScalar(header.recordCount);
    writer.writeScalar(header.dictionaryIdentifier);
    writer.writeScalar(header.dictionaryChecksum);
    writer.writeScalar(computeArchiveChecksum(writer.bytes()));

    std::array<std::uint8_t, deltaAutosaveFileHeaderByteSize> encoded{};
    std::memcpy(encoded.data(), writer.bytes().data(), deltaAutosaveFileHeaderByteSize);
    return encoded;
}

std::expected<DeltaAutosaveFileHeader, std::string> decodeAndValidateDeltaAutosaveFileHeader(
    std::span<const std::uint8_t> headerBytes) {
    if (headerBytes.size() != deltaAutosaveFileHeaderByteSize) {
        return std::unexpected("Delta autosave file header is truncated");
    }
    const std::uint64_t computedChecksum =
        computeArchiveChecksum(headerBytes.first(deltaAutosaveFileHeaderByteSize - sizeof(std::uint64_t)));
    std::uint64_t storedChecksum = 0U;
    std::memcpy(&storedChecksum, headerBytes.data() + deltaAutosaveFileHeaderByteSize - sizeof(std::uint64_t),
                sizeof(storedChecksum));
    if (computedChecksum != storedChecksum) {
        return std::unexpected("Corrupt delta autosave file header checksum");
    }

    BinaryArchiveReader reader(headerBytes);
    const detail::ReadScalarVisitor readScalar{reader};
    DeltaAutosaveFileHeader header{};
    if (auto status = reader.readFixedCharacterArray(header.formatMagic); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.formatMagic != deltaAutosaveFormatMagic) {
        return std::unexpected("Invalid delta autosave file magic");
    }
    if (auto status = detail::applyAllFields(readScalar, header.formatVersion, header.headerFlags); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.formatVersion != deltaAutosaveFormatVersion) {
        return std::unexpected(std::format("Incompatible delta autosave format version {} (expected {})",
                                           header.formatVersion, deltaAutosaveFormatVersion));
    }
    if (auto status = reader.readFixedByteArray(header.planetIdentityHash); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::applyAllFields(readScalar, header.baseCheckpointStep, header.baseSnapshotRevision,
                                             header.latestGeneration, header.recordCount, header.dictionaryIdentifier,
                                             header.dictionaryChecksum);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.recordCount == 0U || header.recordCount > maximumDeltaAutosaveRecordCount) {
        return std::unexpected("Delta autosave record count is out of supported range");
    }
    return header;
}

std::array<std::uint8_t, deltaAutosaveRecordHeaderByteSize> encodeDeltaAutosaveRecordHeader(
    const DeltaAutosaveRecordHeader& header) {
    BinaryArchiveWriter writer(deltaAutosaveRecordHeaderByteSize);
    writer.writeFixedCharacterArray(header.recordMagic);
    writer.writeScalar(header.recordFlags);
    writer.writeScalar(header.deltaGeneration);
    writer.writeScalar(header.compressedPayloadSizeBytes);
    writer.writeScalar(header.uncompressedPayloadSizeBytes);
    writer.writeScalar(header.compressedPayloadChecksum);
    writer.writeScalar(computeArchiveChecksum(writer.bytes()));

    std::array<std::uint8_t, deltaAutosaveRecordHeaderByteSize> encoded{};
    std::memcpy(encoded.data(), writer.bytes().data(), deltaAutosaveRecordHeaderByteSize);
    return encoded;
}

std::expected<DeltaAutosaveRecordHeader, std::string> decodeAndValidateDeltaAutosaveRecordHeader(
    std::span<const std::uint8_t> recordHeaderBytes) {
    if (recordHeaderBytes.size() != deltaAutosaveRecordHeaderByteSize) {
        return std::unexpected("Delta autosave record header is truncated");
    }
    const std::uint64_t computedChecksum =
        computeArchiveChecksum(recordHeaderBytes.first(deltaAutosaveRecordHeaderByteSize - sizeof(std::uint64_t)));
    std::uint64_t storedChecksum = 0U;
    std::memcpy(&storedChecksum, recordHeaderBytes.data() + deltaAutosaveRecordHeaderByteSize - sizeof(std::uint64_t),
                sizeof(storedChecksum));
    if (computedChecksum != storedChecksum) {
        return std::unexpected("Corrupt delta autosave record header checksum");
    }

    BinaryArchiveReader reader(recordHeaderBytes);
    DeltaAutosaveRecordHeader header{};
    if (auto status = reader.readFixedCharacterArray(header.recordMagic); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.recordMagic != deltaAutosaveRecordMagic) {
        return std::unexpected("Invalid delta autosave record magic");
    }
    if (auto status = detail::applyAllFields(detail::ReadScalarVisitor{reader}, header.recordFlags,
                                             header.deltaGeneration, header.compressedPayloadSizeBytes,
                                             header.uncompressedPayloadSizeBytes, header.compressedPayloadChecksum);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.compressedPayloadSizeBytes == 0U ||
        header.compressedPayloadSizeBytes > maximumDeltaAutosaveFileByteSize ||
        header.uncompressedPayloadSizeBytes == 0U ||
        header.uncompressedPayloadSizeBytes > maximumDeltaRecordUncompressedByteSize) {
        return std::unexpected("Delta autosave record payload byte size is out of supported range");
    }
    return header;
}

} // namespace derivean::engine::planetPersistence
