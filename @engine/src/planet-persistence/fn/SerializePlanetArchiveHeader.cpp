#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/PlanetStateFieldVisitors.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"

#include <cstring>
#include <format>

namespace derivean::engine::planetPersistence {

std::array<std::uint8_t, planetArchiveHeaderByteSize> encodePlanetArchiveHeader(const PlanetArchiveHeader& header) {
    BinaryArchiveWriter writer(planetArchiveHeaderByteSize);
    writer.writeFixedCharacterArray(header.formatMagic);
    writer.writeScalar(header.formatVersion);
    writer.writeScalar(header.simulationVersion);
    writer.writeScalar(header.initializationVersion);
    writer.writeScalar(header.surfaceRefinements);
    writer.writeScalar(header.seed);
    writer.writeScalar(header.stepCount);
    writer.writeScalar(header.checkpointIntervalMegayears);
    writer.writeFixedByteArray(header.planetIdentityHash);
    detail::ignoreExpected(detail::visitConfigurationFields(header.configuration, detail::WriteScalarVisitor{writer},
                                                            detail::WriteBooleanVisitor{writer}));
    writer.writeScalar(header.checkpointIndexOffsetBytes);
    writer.writeScalar(header.checkpointCount);
    writer.writeScalar(header.headerFlags);
    writer.writeScalar(header.dictionaryOffsetBytes);
    writer.writeScalar(header.dictionarySizeBytes);
    writer.writeScalar(header.dictionaryChecksum);

    const std::size_t paddingBytes = planetArchiveHeaderByteSize - sizeof(std::uint64_t) - writer.sizeBytes();
    writer.writeZeroPadding(paddingBytes);
    writer.writeScalar(computeArchiveChecksum(writer.bytes()));

    std::array<std::uint8_t, planetArchiveHeaderByteSize> encoded{};
    std::memcpy(encoded.data(), writer.bytes().data(), planetArchiveHeaderByteSize);
    return encoded;
}

std::expected<PlanetArchiveHeader, std::string> decodeAndValidatePlanetArchiveHeader(
    std::span<const std::uint8_t> headerBytes) {
    if (headerBytes.size() != planetArchiveHeaderByteSize) {
        return std::unexpected("Planet archive header is truncated");
    }
    const std::uint64_t computedChecksum =
        computeArchiveChecksum(headerBytes.first(planetArchiveHeaderByteSize - sizeof(std::uint64_t)));
    std::uint64_t storedChecksum = 0U;
    std::memcpy(&storedChecksum, headerBytes.data() + planetArchiveHeaderByteSize - sizeof(std::uint64_t),
                sizeof(storedChecksum));
    if (computedChecksum != storedChecksum) {
        return std::unexpected("Corrupt planet archive header checksum");
    }

    BinaryArchiveReader reader(headerBytes);
    const detail::ReadScalarVisitor readScalar{reader};
    PlanetArchiveHeader header{};
    if (auto status = reader.readFixedCharacterArray(header.formatMagic); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.formatMagic != planetArchiveFormatMagic) {
        return std::unexpected("Unsupported file: invalid DeRivean planet archive magic");
    }
    if (auto status = detail::applyAllFields(readScalar, header.formatVersion, header.simulationVersion,
                                             header.initializationVersion, header.surfaceRefinements, header.seed,
                                             header.stepCount, header.checkpointIntervalMegayears);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (header.formatVersion != planetArchiveFormatVersion) {
        return std::unexpected(std::format("Incompatible planet archive format version {} (expected {})",
                                           header.formatVersion, planetArchiveFormatVersion));
    }
    if (header.simulationVersion != planetRun::planetSimulationVersion) {
        return std::unexpected(std::format("Incompatible planet archive simulation version {} (expected {})",
                                           header.simulationVersion, planetRun::planetSimulationVersion));
    }
    if (header.initializationVersion != simulation::planetColumns::planetColumnsInitializationVersion) {
        return std::unexpected(std::format("Incompatible planet archive initialization version {} (expected {})",
                                           header.initializationVersion,
                                           simulation::planetColumns::planetColumnsInitializationVersion));
    }
    if (auto status = reader.readFixedByteArray(header.planetIdentityHash); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status =
            detail::visitConfigurationFields(header.configuration, readScalar, detail::ReadBooleanVisitor{reader});
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = detail::applyAllFields(readScalar, header.checkpointIndexOffsetBytes, header.checkpointCount,
                                             header.headerFlags, header.dictionaryOffsetBytes,
                                             header.dictionarySizeBytes, header.dictionaryChecksum);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto validConfiguration = planetRun::checkConfiguration(header.configuration); !validConfiguration) {
        return std::unexpected("Invalid planet configuration in archive header: " + validConfiguration.error());
    }
    if (header.seed != header.configuration.seed ||
        header.surfaceRefinements != header.configuration.surfaceRefinements ||
        header.stepCount != header.configuration.stepCount) {
        return std::unexpected("Planet archive header summary fields disagree with stored configuration");
    }
    const auto expectedIdentity =
        computePlanetIdentityHash(header.configuration, header.simulationVersion, header.initializationVersion);
    if (header.planetIdentityHash != expectedIdentity) {
        return std::unexpected("Planet archive identity hash verification failed");
    }
    if (header.checkpointCount == 0U || header.checkpointCount > maximumArchiveCheckpointCount) {
        return std::unexpected("Planet archive checkpoint count is out of supported range");
    }
    const bool hasDictionaryFlag = (header.headerFlags & archiveHeaderFlagHasEmbeddedDictionary) != 0U;
    if (hasDictionaryFlag) {
        if (header.dictionarySizeBytes == 0U || header.dictionarySizeBytes > maximumArchiveDictionaryByteSize ||
            header.dictionaryOffsetBytes != planetArchiveHeaderByteSize) {
            return std::unexpected("Corrupt embedded dictionary metadata in planet archive header");
        }
    } else if (header.dictionaryOffsetBytes != 0U || header.dictionarySizeBytes != 0U ||
               header.dictionaryChecksum != 0U) {
        return std::unexpected("Unexpected embedded dictionary metadata without archive header flag");
    }
    return header;
}

std::vector<std::uint8_t> encodeCheckpointIndexTable(std::span<const PlanetArchiveCheckpointEntry> checkpoints) {
    BinaryArchiveWriter writer(checkpoints.size() * planetArchiveCheckpointIndexEntryByteSize);
    for (const auto& entry : checkpoints) {
        writer.writeScalar(entry.step);
        writer.writeScalar(entry.revision);
        writer.writeScalar(entry.ageYears);
        writer.writeScalar(entry.compressedOffsetBytes);
        writer.writeScalar(entry.compressedSizeBytes);
        writer.writeScalar(entry.uncompressedSizeBytes);
        writer.writeScalar(entry.checksum);
        writer.writeScalar(entry.entryFlags);
    }
    return writer.takeBuffer();
}

std::expected<std::vector<PlanetArchiveCheckpointEntry>, std::string> decodeCheckpointIndexTable(
    std::span<const std::uint8_t> tableBytes, std::uint32_t expectedCheckpointCount,
    std::uint64_t maximumPayloadEndOffsetBytes, std::uint64_t minimumPayloadOffsetBytes) {
    const std::size_t expectedByteSize =
        static_cast<std::size_t>(expectedCheckpointCount) * planetArchiveCheckpointIndexEntryByteSize;
    if (tableBytes.size() != expectedByteSize) {
        return std::unexpected("Planet archive checkpoint index table size mismatch");
    }
    BinaryArchiveReader reader(tableBytes);
    const detail::ReadScalarVisitor readScalar{reader};
    std::vector<PlanetArchiveCheckpointEntry> checkpoints(expectedCheckpointCount);
    for (auto& entry : checkpoints) {
        if (auto status = detail::applyAllFields(readScalar, entry.step, entry.revision, entry.ageYears,
                                                 entry.compressedOffsetBytes, entry.compressedSizeBytes,
                                                 entry.uncompressedSizeBytes, entry.checksum, entry.entryFlags);
            !status) {
            return std::unexpected(std::move(status.error()));
        }
        if (entry.compressedOffsetBytes < minimumPayloadOffsetBytes || entry.compressedSizeBytes == 0U ||
            entry.compressedSizeBytes > maximumCompressedCheckpointByteSize || entry.uncompressedSizeBytes == 0U ||
            entry.uncompressedSizeBytes > maximumUncompressedCheckpointByteSize ||
            entry.compressedOffsetBytes > maximumPayloadEndOffsetBytes ||
            entry.compressedSizeBytes > (maximumPayloadEndOffsetBytes - entry.compressedOffsetBytes)) {
            return std::unexpected("Corrupt checkpoint byte range in planet archive index");
        }
    }
    return checkpoints;
}

std::array<std::uint8_t, planetArchiveFooterByteSize> encodePlanetArchiveFooter(const PlanetArchiveFooter& footer) {
    BinaryArchiveWriter writer(planetArchiveFooterByteSize);
    writer.writeScalar(footer.checkpointIndexOffsetBytes);
    writer.writeScalar(footer.checkpointCount);
    writer.writeScalar(footer.reservedPadding);
    writer.writeScalar(footer.indexTableChecksum);
    writer.writeFixedCharacterArray(footer.footerMagic);
    std::array<std::uint8_t, planetArchiveFooterByteSize> encoded{};
    std::memcpy(encoded.data(), writer.bytes().data(), planetArchiveFooterByteSize);
    return encoded;
}

std::expected<PlanetArchiveFooter, std::string> decodeAndValidatePlanetArchiveFooter(
    std::span<const std::uint8_t> footerBytes) {
    if (footerBytes.size() != planetArchiveFooterByteSize) {
        return std::unexpected("Planet archive footer is truncated");
    }
    BinaryArchiveReader reader(footerBytes);
    PlanetArchiveFooter footer{};
    if (auto status = detail::applyAllFields(detail::ReadScalarVisitor{reader}, footer.checkpointIndexOffsetBytes,
                                             footer.checkpointCount, footer.reservedPadding, footer.indexTableChecksum);
        !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (auto status = reader.readFixedCharacterArray(footer.footerMagic); !status) {
        return std::unexpected(std::move(status.error()));
    }
    if (footer.footerMagic != planetArchiveFooterMagic) {
        return std::unexpected("Corrupt planet archive footer magic");
    }
    return footer;
}

} // namespace derivean::engine::planetPersistence
