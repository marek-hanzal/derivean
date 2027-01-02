// Cohesive `.drvdelta` sidecar reader/writer (283 lines): writes atomic incremental delta sidecars and maps
// `.drvdelta` files zero-copy via `MappedReadOnlyFile` with CRC-32 checks and multi-record coalescing.
#include "planet-persistence/fn/DirtyChunkDeltaAutosave.hpp"

#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaCodec.hpp"
#include "planet-persistence/fn/SurfaceDeltaZstdDictionary.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"
#include "planet-persistence/service/MappedReadOnlyFile.hpp"

#include <chrono>
#include <cstring>
#include <format>
#include <map>
#include <system_error>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] std::expected<const ZSTD_DDict_s*, std::string> resolveDeltaDecompressionDictionary(
    const DeltaAutosaveFileHeader& header, const ZstdDictionaryCodec* explicitDictionary,
    const std::shared_ptr<const ZstdDictionaryCodec>& sharedFallbackDictionary) {
    if (header.dictionaryIdentifier == 0U) {
        return nullptr;
    }
    const ZstdDictionaryCodec* candidate =
        explicitDictionary != nullptr ? explicitDictionary : sharedFallbackDictionary.get();
    if (candidate == nullptr || candidate->dictionaryIdentifier() != header.dictionaryIdentifier ||
        candidate->dictionaryChecksum() != header.dictionaryChecksum) {
        return std::unexpected("Delta autosave Zstandard dictionary identifier or checksum mismatch");
    }
    return candidate->decompressionDictionary();
}

} // namespace

std::filesystem::path deriveDeltaAutosavePath(const std::filesystem::path& archivePath) {
    std::filesystem::path deltaPath = archivePath;
    deltaPath.replace_extension(deltaAutosaveFileExtension);
    return deltaPath;
}

std::expected<DirtyChunkDeltaAutosaveReport, std::string> writeDirtyChunkDeltaAutosave(
    const std::filesystem::path& deltaPath, const DirtyChunkDeltaFrame& frame, bool appendToExistingDelta,
    int compressionLevel, const ZstdDictionaryCodec* compressionDictionary, FileDurabilityMode durabilityMode) {
    const auto startClock = std::chrono::steady_clock::now();
    if (deltaPath.empty()) {
        return std::unexpected("Delta autosave output path cannot be empty");
    }

    std::shared_ptr<const ZstdDictionaryCodec> sharedDictionary;
    const ZstdDictionaryCodec* activeDictionary = compressionDictionary;
    if (activeDictionary == nullptr) {
        sharedDictionary = acquireSharedSurfaceDeltaZstdDictionary();
        activeDictionary = sharedDictionary.get();
    }

    auto encodedRecord = encodeDeltaAutosaveRecordPacket(frame, compressionLevel, activeDictionary);
    if (!encodedRecord) {
        return std::unexpected(std::move(encodedRecord.error()));
    }

    std::optional<MappedReadOnlyFile> existingMappedFile;
    std::span<const std::uint8_t> existingRecordsSpan{};
    std::uint32_t priorRecordCount = 0U;
    std::uint64_t latestGeneration = frame.deltaGeneration;
    const std::uint32_t dictionaryIdentifier = encodedRecord->usedSurfaceDictionary && activeDictionary != nullptr
                                                   ? activeDictionary->dictionaryIdentifier()
                                                   : 0U;
    const std::uint64_t dictionaryChecksum = encodedRecord->usedSurfaceDictionary && activeDictionary != nullptr
                                                 ? activeDictionary->dictionaryChecksum()
                                                 : 0U;

    std::error_code existsError;
    if (appendToExistingDelta && std::filesystem::exists(deltaPath, existsError) && !existsError) {
        auto mappedExisting = MappedReadOnlyFile::open(deltaPath, MappedFileAccessPattern::Sequential);
        if (!mappedExisting) {
            return std::unexpected(std::move(mappedExisting.error()));
        }
        if (mappedExisting->sizeBytes() < deltaAutosaveFileHeaderByteSize ||
            mappedExisting->sizeBytes() > maximumDeltaAutosaveFileByteSize) {
            return std::unexpected("Existing delta autosave file size is out of valid range");
        }
        auto headerSlice = mappedExisting->slice(0U, deltaAutosaveFileHeaderByteSize);
        if (!headerSlice) {
            return std::unexpected(std::move(headerSlice.error()));
        }
        auto existingHeader = decodeAndValidateDeltaAutosaveFileHeader(*headerSlice);
        if (!existingHeader) {
            return std::unexpected(std::move(existingHeader.error()));
        }
        if (existingHeader->planetIdentityHash != frame.planetIdentityHash ||
            existingHeader->baseCheckpointStep != frame.baseCheckpointStep ||
            existingHeader->baseSnapshotRevision != frame.baseSnapshotRevision) {
            return std::unexpected("Existing delta autosave file is bound to a different planet checkpoint");
        }
        if (existingHeader->dictionaryIdentifier != dictionaryIdentifier ||
            existingHeader->dictionaryChecksum != dictionaryChecksum) {
            return std::unexpected("Existing delta autosave file uses a different Zstandard dictionary");
        }
        if (existingHeader->recordCount >= maximumDeltaAutosaveRecordCount) {
            return std::unexpected("Existing delta autosave record count reached maximum supported limit");
        }
        priorRecordCount = existingHeader->recordCount;
        latestGeneration = std::max(existingHeader->latestGeneration, frame.deltaGeneration);
        auto tailSlice = mappedExisting->slice(deltaAutosaveFileHeaderByteSize,
                                               mappedExisting->sizeBytes() - deltaAutosaveFileHeaderByteSize);
        if (!tailSlice) {
            return std::unexpected(std::move(tailSlice.error()));
        }
        existingRecordsSpan = *tailSlice;
        existingMappedFile = std::move(*mappedExisting);
    }

    const std::uint32_t totalRecordCount = priorRecordCount + 1U;
    const DeltaAutosaveFileHeader fileHeader{
        .formatMagic = deltaAutosaveFormatMagic,
        .formatVersion = deltaAutosaveFormatVersion,
        .headerFlags = 0U,
        .planetIdentityHash = frame.planetIdentityHash,
        .baseCheckpointStep = frame.baseCheckpointStep,
        .baseSnapshotRevision = frame.baseSnapshotRevision,
        .latestGeneration = latestGeneration,
        .recordCount = totalRecordCount,
        .dictionaryIdentifier = dictionaryIdentifier,
        .dictionaryChecksum = dictionaryChecksum,
    };
    const auto encodedHeader = encodeDeltaAutosaveFileHeader(fileHeader);

    const std::size_t totalBytes =
        encodedHeader.size() + existingRecordsSpan.size() + encodedRecord->serializedRecordBytes.size();
    if (totalBytes > maximumDeltaAutosaveFileByteSize) {
        return std::unexpected("Combined delta autosave file size exceeds supported limit");
    }
    std::vector<std::uint8_t> combinedOutput(totalBytes);
    std::size_t writeOffset = 0U;
    std::memcpy(combinedOutput.data() + writeOffset, encodedHeader.data(), encodedHeader.size());
    writeOffset += encodedHeader.size();
    if (!existingRecordsSpan.empty()) {
        cacheHints::copyNonTemporalBytes(combinedOutput.data() + writeOffset, existingRecordsSpan.data(),
                                         existingRecordsSpan.size());
        writeOffset += existingRecordsSpan.size();
    }
    cacheHints::copyNonTemporalBytes(combinedOutput.data() + writeOffset, encodedRecord->serializedRecordBytes.data(),
                                     encodedRecord->serializedRecordBytes.size());

    // Close read mapping before atomic replacement so Windows rename never contends with an open section.
    existingMappedFile.reset();
    if (auto written = writeFileAtomically(deltaPath, combinedOutput, durabilityMode); !written) {
        return std::unexpected(std::move(written.error()));
    }

    const auto endClock = std::chrono::steady_clock::now();
    return DirtyChunkDeltaAutosaveReport{
        .deltaFilePath = deltaPath,
        .savedGeneration = frame.deltaGeneration,
        .dirtyChunkCount = frame.dirtyChunks.size(),
        .appendedEditDeltaCount = frame.appendedSurfaceEditDeltas.size(),
        .totalRecordCount = totalRecordCount,
        .uncompressedFrameBytes = encodedRecord->header.uncompressedPayloadSizeBytes,
        .compressedFrameBytes = encodedRecord->header.compressedPayloadSizeBytes,
        .totalSidecarFileBytes = static_cast<std::uint64_t>(totalBytes),
        .elapsedMilliseconds = std::chrono::duration<double, std::milli>(endClock - startClock).count(),
        .usedSurfaceDictionary = encodedRecord->usedSurfaceDictionary,
        .wroteDeltaToDisk = true,
    };
}

std::expected<CoalescedDirtyChunkDeltaState, std::string> loadDirtyChunkDeltaAutosave(
    const std::filesystem::path& deltaPath,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash,
    std::optional<std::uint64_t> expectedBaseCheckpointStep, const ZstdDictionaryCodec* decompressionDictionary) {
    auto mappedFile = MappedReadOnlyFile::open(deltaPath, MappedFileAccessPattern::Sequential);
    if (!mappedFile) {
        return std::unexpected(std::move(mappedFile.error()));
    }
    const std::uint64_t totalFileBytes = mappedFile->sizeBytes();
    if (totalFileBytes < deltaAutosaveFileHeaderByteSize || totalFileBytes > maximumDeltaAutosaveFileByteSize) {
        return std::unexpected("Delta autosave file size is out of valid bounds");
    }

    auto headerSlice = mappedFile->slice(0U, deltaAutosaveFileHeaderByteSize);
    if (!headerSlice) {
        return std::unexpected(std::move(headerSlice.error()));
    }
    auto fileHeader = decodeAndValidateDeltaAutosaveFileHeader(*headerSlice);
    if (!fileHeader) {
        return std::unexpected(std::move(fileHeader.error()));
    }
    if (expectedPlanetIdentityHash.has_value() && fileHeader->planetIdentityHash != *expectedPlanetIdentityHash) {
        return std::unexpected("Delta autosave planet identity hash does not match loaded planet archive");
    }
    if (expectedBaseCheckpointStep.has_value() && fileHeader->baseCheckpointStep != *expectedBaseCheckpointStep) {
        return std::unexpected("Delta autosave checkpoint step does not match loaded planet checkpoint");
    }

    const std::shared_ptr<const ZstdDictionaryCodec> sharedDictionary =
        (fileHeader->dictionaryIdentifier != 0U && decompressionDictionary == nullptr)
            ? acquireSharedSurfaceDeltaZstdDictionary()
            : std::shared_ptr<const ZstdDictionaryCodec>{};
    auto activeDictionary = resolveDeltaDecompressionDictionary(*fileHeader, decompressionDictionary, sharedDictionary);
    if (!activeDictionary) {
        return std::unexpected(std::move(activeDictionary.error()));
    }

    CoalescedDirtyChunkDeltaState coalesced{
        .planetIdentityHash = fileHeader->planetIdentityHash,
        .baseCheckpointStep = fileHeader->baseCheckpointStep,
        .baseSnapshotRevision = fileHeader->baseSnapshotRevision,
        .latestGeneration = 0U,
        .replayedRecordCount = 0U,
    };
    std::map<std::uint64_t, SurfaceEditDeltaRecord> coalescedEditsBySequence;

    std::uint64_t cursorOffsetBytes = deltaAutosaveFileHeaderByteSize;
    for (std::uint32_t recordIndex = 0U; recordIndex < fileHeader->recordCount; ++recordIndex) {
        auto recordHeaderSlice = mappedFile->slice(cursorOffsetBytes, deltaAutosaveRecordHeaderByteSize);
        if (!recordHeaderSlice) {
            return std::unexpected(std::move(recordHeaderSlice.error()));
        }
        auto recordHeader = decodeAndValidateDeltaAutosaveRecordHeader(*recordHeaderSlice);
        if (!recordHeader) {
            return std::unexpected(std::move(recordHeader.error()));
        }
        cursorOffsetBytes += deltaAutosaveRecordHeaderByteSize;

        auto compressedSlice = mappedFile->slice(cursorOffsetBytes, recordHeader->compressedPayloadSizeBytes);
        if (!compressedSlice) {
            return std::unexpected(std::move(compressedSlice.error()));
        }
        if (computeArchiveChecksum(*compressedSlice) != recordHeader->compressedPayloadChecksum) {
            return std::unexpected(std::format("Corrupt delta autosave record {} payload checksum", recordIndex));
        }
        cursorOffsetBytes += recordHeader->compressedPayloadSizeBytes;

        const bool usesDictionary = (recordHeader->recordFlags & deltaRecordFlagUsesSurfaceDictionary) != 0U;
        if (usesDictionary && *activeDictionary == nullptr) {
            return std::unexpected("Delta autosave record requires missing Zstandard dictionary");
        }
        auto uncompressedBytes = decompressArchivePayload(*compressedSlice, recordHeader->uncompressedPayloadSizeBytes,
                                                          nullptr, usesDictionary ? *activeDictionary : nullptr);
        if (!uncompressedBytes) {
            return std::unexpected(std::move(uncompressedBytes.error()));
        }
        auto decodedFrame = deserializeDirtyChunkDeltaFrame(*uncompressedBytes, fileHeader->planetIdentityHash);
        if (!decodedFrame) {
            return std::unexpected(std::move(decodedFrame.error()));
        }
        if (decodedFrame->baseCheckpointStep != fileHeader->baseCheckpointStep ||
            decodedFrame->baseSnapshotRevision != fileHeader->baseSnapshotRevision ||
            decodedFrame->deltaGeneration != recordHeader->deltaGeneration) {
            return std::unexpected("Delta autosave record metadata disagrees with file header");
        }

        for (auto& chunk : decodedFrame->dirtyChunks) {
            if (const auto existing = coalesced.chunkDeltas.find(chunk.chunkKey);
                existing == coalesced.chunkDeltas.end() || chunk.dirtyGeneration >= existing->second.dirtyGeneration) {
                coalesced.chunkDeltas.insert_or_assign(chunk.chunkKey, std::move(chunk));
            }
        }
        for (const auto& editDelta : decodedFrame->appendedSurfaceEditDeltas) {
            coalescedEditsBySequence.insert_or_assign(editDelta.editSequenceIdentifier, editDelta);
        }
        if (decodedFrame->playerSession.has_value()) {
            coalesced.latestPlayerSession = std::move(decodedFrame->playerSession);
        }
        coalesced.latestGeneration = std::max(coalesced.latestGeneration, decodedFrame->deltaGeneration);
        ++coalesced.replayedRecordCount;
    }

    if (cursorOffsetBytes != totalFileBytes) {
        return std::unexpected("Unexpected trailing bytes after final delta autosave record");
    }
    coalesced.surfaceEditDeltas.reserve(coalescedEditsBySequence.size());
    for (auto& [sequenceIdentifier, editDelta] : coalescedEditsBySequence) {
        static_cast<void>(sequenceIdentifier);
        coalesced.surfaceEditDeltas.push_back(editDelta);
    }
    return coalesced;
}

} // namespace derivean::engine::planetPersistence
