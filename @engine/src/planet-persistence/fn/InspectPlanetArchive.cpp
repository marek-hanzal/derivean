#include "planet-persistence/fn/PlanetArchiveIo.hpp"

#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"

#include <format>

namespace derivean::engine::planetPersistence {

std::expected<PlanetArchiveSummary, std::string> inspectMappedPlanetArchive(const MappedReadOnlyFile& mappedFile,
                                                                            const std::filesystem::path& archivePath) {
    const std::uint64_t fileSizeBytes = mappedFile.sizeBytes();
    if (fileSizeBytes < planetArchiveHeaderByteSize + planetArchiveFooterByteSize) {
        return std::unexpected("Planet archive file is smaller than minimum valid header and footer size");
    }

    auto headerSlice = mappedFile.slice(0U, planetArchiveHeaderByteSize);
    if (!headerSlice) {
        return std::unexpected(std::move(headerSlice.error()));
    }
    auto header = decodeAndValidatePlanetArchiveHeader(*headerSlice);
    if (!header) {
        return std::unexpected(std::move(header.error()));
    }

    const std::uint64_t expectedFooterOffsetBytes = fileSizeBytes - planetArchiveFooterByteSize;
    auto footerSlice = mappedFile.slice(expectedFooterOffsetBytes, planetArchiveFooterByteSize);
    if (!footerSlice) {
        return std::unexpected(std::move(footerSlice.error()));
    }
    auto footer = decodeAndValidatePlanetArchiveFooter(*footerSlice);
    if (!footer) {
        return std::unexpected(std::move(footer.error()));
    }
    if (footer->checkpointIndexOffsetBytes != header->checkpointIndexOffsetBytes ||
        footer->checkpointCount != header->checkpointCount) {
        return std::unexpected("Planet archive header and footer index metadata disagree");
    }

    const std::uint64_t minimumPayloadOffsetBytes = planetArchiveHeaderByteSize + header->dictionarySizeBytes;
    if (header->dictionarySizeBytes > 0U) {
        if (header->dictionaryOffsetBytes != planetArchiveHeaderByteSize ||
            header->dictionaryOffsetBytes > expectedFooterOffsetBytes ||
            header->dictionarySizeBytes > (expectedFooterOffsetBytes - header->dictionaryOffsetBytes)) {
            return std::unexpected("Planet archive embedded dictionary byte range is out of bounds");
        }
        auto dictionarySlice = mappedFile.slice(header->dictionaryOffsetBytes, header->dictionarySizeBytes);
        if (!dictionarySlice) {
            return std::unexpected(std::move(dictionarySlice.error()));
        }
        if (computeArchiveChecksum(*dictionarySlice) != header->dictionaryChecksum) {
            return std::unexpected("Corrupt planet archive embedded dictionary checksum");
        }
    }

    const std::uint64_t indexByteSize =
        static_cast<std::uint64_t>(header->checkpointCount) * planetArchiveCheckpointIndexEntryByteSize;
    if (header->checkpointIndexOffsetBytes < minimumPayloadOffsetBytes ||
        header->checkpointIndexOffsetBytes > expectedFooterOffsetBytes ||
        expectedFooterOffsetBytes - header->checkpointIndexOffsetBytes != indexByteSize) {
        return std::unexpected("Planet archive checkpoint index offset does not align with archive footer");
    }

    auto indexSlice = mappedFile.slice(header->checkpointIndexOffsetBytes, indexByteSize);
    if (!indexSlice) {
        return std::unexpected(std::move(indexSlice.error()));
    }
    if (computeArchiveChecksum(*indexSlice) != footer->indexTableChecksum) {
        return std::unexpected("Corrupt planet archive checkpoint index checksum");
    }

    auto checkpoints = decodeCheckpointIndexTable(*indexSlice, header->checkpointCount,
                                                  header->checkpointIndexOffsetBytes, minimumPayloadOffsetBytes);
    if (!checkpoints) {
        return std::unexpected(std::move(checkpoints.error()));
    }
    return PlanetArchiveSummary{
        .archivePath = archivePath,
        .header = *header,
        .checkpoints = std::move(*checkpoints),
        .totalFileSizeBytes = fileSizeBytes,
    };
}

std::expected<PlanetArchiveSummary, std::string> inspectPlanetArchive(const std::filesystem::path& archivePath) {
    auto mappedFile = MappedReadOnlyFile::open(archivePath, MappedFileAccessPattern::Random);
    if (!mappedFile) {
        return std::unexpected(std::move(mappedFile.error()));
    }
    return inspectMappedPlanetArchive(*mappedFile, archivePath);
}

std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> loadArchiveEmbeddedDictionary(
    const MappedReadOnlyFile& mappedFile, const PlanetArchiveHeader& header, int prewarmCompressionLevel) {
    if (header.dictionarySizeBytes == 0U) {
        return std::shared_ptr<const ZstdDictionaryCodec>{};
    }
    auto dictionarySlice = mappedFile.slice(header.dictionaryOffsetBytes, header.dictionarySizeBytes);
    if (!dictionarySlice) {
        return std::unexpected(std::move(dictionarySlice.error()));
    }
    if (computeArchiveChecksum(*dictionarySlice) != header.dictionaryChecksum) {
        return std::unexpected("Corrupt planet archive embedded dictionary checksum");
    }
    std::vector<std::uint8_t> dictionaryBytes(dictionarySlice->begin(), dictionarySlice->end());
    return ZstdDictionaryCodec::createFromBytes(std::move(dictionaryBytes), prewarmCompressionLevel);
}

std::expected<std::vector<std::uint8_t>, std::string> readRawCompressedCheckpointPayload(
    const std::filesystem::path& archivePath, const PlanetArchiveCheckpointEntry& entry, core::WorkQueue* workQueue) {
    auto mappedFile = MappedReadOnlyFile::open(archivePath, MappedFileAccessPattern::Sequential);
    if (!mappedFile) {
        return std::unexpected(std::move(mappedFile.error()));
    }
    mappedFile->adviseRangeWillNeed(entry.compressedOffsetBytes, entry.compressedSizeBytes);
    auto compressedSlice = mappedFile->slice(entry.compressedOffsetBytes, entry.compressedSizeBytes);
    if (!compressedSlice) {
        return std::unexpected(std::move(compressedSlice.error()));
    }
    if (computeArchiveChecksum(*compressedSlice, workQueue) != entry.checksum) {
        return std::unexpected(
            std::format("Corrupt checkpoint payload checksum at step {} in '{}'", entry.step, archivePath.string()));
    }
    return std::vector<std::uint8_t>(compressedSlice->begin(), compressedSlice->end());
}

} // namespace derivean::engine::planetPersistence
