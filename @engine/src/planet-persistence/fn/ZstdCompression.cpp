// Cohesive Zstandard checkpoint compression owner (307 lines): owns thread-local ZSTD_CCtx/ZSTD_DCtx reuse,
// dictionary-backed compression/decompression via `ZSTD_CDict`/`ZSTD_DDict`, and parallel multi-frame chunking.
#include "planet-persistence/fn/ZstdCompression.hpp"

#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <format>
#include <memory>
#include <zstd.h>

namespace derivean::engine::planetPersistence {
namespace {

constexpr std::array<std::uint8_t, 4> parallelChunkMagic{'D', 'Z', 'P', '1'};
constexpr std::size_t parallelChunkThresholdBytes = 512U * 1024U;
constexpr std::uint32_t defaultParallelChunkCount = 8U;
constexpr std::uint32_t maximumParallelChunkCount = 32U;

struct CompressionContextDeleter {
    void operator()(ZSTD_CCtx* context) const noexcept {
        if (context != nullptr) {
            ZSTD_freeCCtx(context);
        }
    }
};

struct DecompressionContextDeleter {
    void operator()(ZSTD_DCtx* context) const noexcept {
        if (context != nullptr) {
            ZSTD_freeDCtx(context);
        }
    }
};

class ScopedCompressionDictionaryClear final {
  public:
    explicit ScopedCompressionDictionaryClear(ZSTD_CCtx* compressionContext) noexcept
        : compressionContext_(compressionContext) {
    }

    ~ScopedCompressionDictionaryClear() noexcept {
        if (compressionContext_ != nullptr) {
            static_cast<void>(ZSTD_CCtx_refCDict(compressionContext_, nullptr));
        }
    }

    ScopedCompressionDictionaryClear(const ScopedCompressionDictionaryClear&) = delete;
    ScopedCompressionDictionaryClear& operator=(const ScopedCompressionDictionaryClear&) = delete;

  private:
    ZSTD_CCtx* compressionContext_ = nullptr;
};

[[nodiscard]] ZSTD_CCtx* acquireThreadLocalCompressionContext() {
    thread_local std::unique_ptr<ZSTD_CCtx, CompressionContextDeleter> context{ZSTD_createCCtx()};
    return context.get();
}

[[nodiscard]] ZSTD_DCtx* acquireThreadLocalDecompressionContext() {
    thread_local std::unique_ptr<ZSTD_DCtx, DecompressionContextDeleter> context{ZSTD_createDCtx()};
    return context.get();
}

[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> compressSingleFrame(
    std::span<const std::uint8_t> uncompressedBytes, int clampedLevel, const ZSTD_CDict* compressionDictionary) {
    ZSTD_CCtx* const compressionContext = acquireThreadLocalCompressionContext();
    if (compressionContext == nullptr) {
        return std::unexpected("Failed to allocate Zstandard compression context");
    }
    if (const std::size_t resetResult = ZSTD_CCtx_reset(compressionContext, ZSTD_reset_session_only);
        ZSTD_isError(resetResult) != 0U) {
        return std::unexpected(std::format("Zstandard compression reset failed: {}", ZSTD_getErrorName(resetResult)));
    }
    const ScopedCompressionDictionaryClear dictionaryGuard(compressionContext);
    if (compressionDictionary != nullptr) {
        if (const std::size_t dictionaryResult = ZSTD_CCtx_refCDict(compressionContext, compressionDictionary);
            ZSTD_isError(dictionaryResult) != 0U) {
            return std::unexpected(
                std::format("Zstandard dictionary binding failed: {}", ZSTD_getErrorName(dictionaryResult)));
        }
    } else if (const std::size_t levelResult =
                   ZSTD_CCtx_setParameter(compressionContext, ZSTD_c_compressionLevel, clampedLevel);
               ZSTD_isError(levelResult) != 0U) {
        return std::unexpected(std::format("Zstandard level configuration failed: {}", ZSTD_getErrorName(levelResult)));
    }
    if (const std::size_t checksumResult = ZSTD_CCtx_setParameter(compressionContext, ZSTD_c_checksumFlag, 1);
        ZSTD_isError(checksumResult) != 0U) {
        return std::unexpected(
            std::format("Zstandard checksum configuration failed: {}", ZSTD_getErrorName(checksumResult)));
    }

    std::vector<std::uint8_t> compressedBytes(ZSTD_compressBound(uncompressedBytes.size()));
    const std::size_t writtenBytes = ZSTD_compress2(compressionContext, compressedBytes.data(), compressedBytes.size(),
                                                    uncompressedBytes.data(), uncompressedBytes.size());
    if (ZSTD_isError(writtenBytes) != 0U) {
        return std::unexpected(std::format("Zstandard compression failed: {}", ZSTD_getErrorName(writtenBytes)));
    }
    compressedBytes.resize(writtenBytes);
    return compressedBytes;
}

[[nodiscard]] std::expected<void, std::string> decompressSingleFrameInto(std::span<const std::uint8_t> compressedBytes,
                                                                         std::span<std::uint8_t> destinationBytes,
                                                                         const ZSTD_DDict* decompressionDictionary) {
    const unsigned long long frameContentSize =
        ZSTD_getFrameContentSize(compressedBytes.data(), compressedBytes.size());
    if (frameContentSize == ZSTD_CONTENTSIZE_ERROR) {
        return std::unexpected("Corrupt Zstandard frame header in planet archive payload");
    }
    if (frameContentSize != ZSTD_CONTENTSIZE_UNKNOWN &&
        static_cast<std::uint64_t>(frameContentSize) != destinationBytes.size()) {
        return std::unexpected("Zstandard frame content size disagrees with archive index");
    }
    const unsigned frameDictionaryIdentifier = ZSTD_getDictID_fromFrame(compressedBytes.data(), compressedBytes.size());
    if (frameDictionaryIdentifier != 0U) {
        if (decompressionDictionary == nullptr ||
            ZSTD_getDictID_fromDDict(decompressionDictionary) != frameDictionaryIdentifier) {
            return std::unexpected("Zstandard frame dictionary identifier does not match active archive dictionary");
        }
    }

    ZSTD_DCtx* const decompressionContext = acquireThreadLocalDecompressionContext();
    if (decompressionContext == nullptr) {
        return std::unexpected("Failed to allocate Zstandard decompression context");
    }
    const std::size_t decodedBytes =
        decompressionDictionary != nullptr
            ? ZSTD_decompress_usingDDict(decompressionContext, destinationBytes.data(), destinationBytes.size(),
                                         compressedBytes.data(), compressedBytes.size(), decompressionDictionary)
            : ZSTD_decompressDCtx(decompressionContext, destinationBytes.data(), destinationBytes.size(),
                                  compressedBytes.data(), compressedBytes.size());
    if (ZSTD_isError(decodedBytes) != 0U) {
        return std::unexpected(std::format("Zstandard decompression failed: {}", ZSTD_getErrorName(decodedBytes)));
    }
    if (decodedBytes != destinationBytes.size()) {
        return std::unexpected("Decompressed payload byte count does not match archive index");
    }
    return {};
}

} // namespace

std::expected<std::vector<std::uint8_t>, std::string> compressArchivePayload(
    std::span<const std::uint8_t> uncompressedBytes, int compressionLevel, core::WorkQueue* workQueue,
    const ZSTD_CDict_s* compressionDictionary) {
    if (uncompressedBytes.size() > maximumUncompressedCheckpointByteSize) {
        return std::unexpected("Uncompressed checkpoint payload exceeds maximum supported archive size");
    }
    const int clampedLevel =
        std::clamp(compressionLevel, minimumArchiveCompressionLevel, maximumArchiveCompressionLevel);
    if (uncompressedBytes.size() < parallelChunkThresholdBytes) {
        return compressSingleFrame(uncompressedBytes, clampedLevel, compressionDictionary);
    }

    const std::uint32_t chunkCount = defaultParallelChunkCount;
    const std::size_t baseChunkBytes = uncompressedBytes.size() / chunkCount;
    const std::size_t remainderBytes = uncompressedBytes.size() % chunkCount;

    std::vector<std::size_t> chunkOffsets(chunkCount, 0U);
    std::vector<std::uint32_t> chunkUncompressedSizes(chunkCount, 0U);
    std::size_t cursor = 0U;
    for (std::uint32_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const std::size_t chunkBytes = baseChunkBytes + (chunkIndex < remainderBytes ? 1U : 0U);
        chunkOffsets[chunkIndex] = cursor;
        chunkUncompressedSizes[chunkIndex] = static_cast<std::uint32_t>(chunkBytes);
        cursor += chunkBytes;
    }

    std::vector<std::expected<std::vector<std::uint8_t>, std::string>> compressedChunks(chunkCount);
    auto compressChunk = [&](std::size_t chunkIndex) {
        compressedChunks[chunkIndex] =
            compressSingleFrame(uncompressedBytes.subspan(chunkOffsets[chunkIndex], chunkUncompressedSizes[chunkIndex]),
                                clampedLevel, compressionDictionary);
    };
    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        workQueue->runBatch(chunkCount, compressChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            compressChunk(chunkIndex);
        }
    }

    std::size_t totalCompressedBytes = 8U + static_cast<std::size_t>(chunkCount) * 8U;
    for (const auto& chunkResult : compressedChunks) {
        if (!chunkResult) {
            return std::unexpected(chunkResult.error());
        }
        totalCompressedBytes += chunkResult->size();
    }

    std::vector<std::uint8_t> combined(totalCompressedBytes);
    std::size_t writeOffset = 0U;
    std::memcpy(combined.data() + writeOffset, parallelChunkMagic.data(), parallelChunkMagic.size());
    writeOffset += parallelChunkMagic.size();
    std::memcpy(combined.data() + writeOffset, &chunkCount, sizeof(chunkCount));
    writeOffset += sizeof(chunkCount);

    for (std::uint32_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const std::uint32_t uncompressedSize = chunkUncompressedSizes[chunkIndex];
        const auto compressedSize = static_cast<std::uint32_t>(compressedChunks[chunkIndex]->size());
        std::memcpy(combined.data() + writeOffset, &uncompressedSize, sizeof(uncompressedSize));
        writeOffset += sizeof(uncompressedSize);
        std::memcpy(combined.data() + writeOffset, &compressedSize, sizeof(compressedSize));
        writeOffset += sizeof(compressedSize);
    }
    for (const auto& chunkResult : compressedChunks) {
        cacheHints::copyNonTemporalBytes(combined.data() + writeOffset, chunkResult->data(), chunkResult->size());
        writeOffset += chunkResult->size();
    }
    return combined;
}

std::expected<std::vector<std::uint8_t>, std::string> decompressArchivePayload(
    std::span<const std::uint8_t> compressedBytes, std::uint64_t expectedUncompressedSizeBytes,
    core::WorkQueue* workQueue, const ZSTD_DDict_s* decompressionDictionary) {
    if (compressedBytes.empty()) {
        return std::unexpected("Compressed checkpoint payload is empty");
    }
    if (expectedUncompressedSizeBytes == 0U || expectedUncompressedSizeBytes > maximumUncompressedCheckpointByteSize) {
        return std::unexpected("Archive checkpoint uncompressed byte size is out of supported range");
    }

    const bool isParallelEnvelope =
        compressedBytes.size() >= 8U &&
        std::memcmp(compressedBytes.data(), parallelChunkMagic.data(), parallelChunkMagic.size()) == 0;
    if (!isParallelEnvelope) {
        std::vector<std::uint8_t> uncompressedBytes(static_cast<std::size_t>(expectedUncompressedSizeBytes));
        if (auto status = decompressSingleFrameInto(compressedBytes, uncompressedBytes, decompressionDictionary);
            !status) {
            return std::unexpected(std::move(status.error()));
        }
        return uncompressedBytes;
    }

    std::uint32_t chunkCount = 0U;
    std::memcpy(&chunkCount, compressedBytes.data() + 4U, sizeof(chunkCount));
    if (chunkCount == 0U || chunkCount > maximumParallelChunkCount) {
        return std::unexpected("Corrupt parallel Zstandard chunk count in planet archive");
    }
    const std::size_t tableEndOffset = 8U + static_cast<std::size_t>(chunkCount) * 8U;
    if (tableEndOffset > compressedBytes.size()) {
        return std::unexpected("Truncated parallel Zstandard chunk table in planet archive");
    }

    struct ChunkSlice {
        std::size_t compressedOffset = 0U;
        std::size_t compressedSize = 0U;
        std::size_t uncompressedOffset = 0U;
        std::size_t uncompressedSize = 0U;
    };

    std::vector<ChunkSlice> slices(chunkCount);
    std::size_t readCompressedCursor = tableEndOffset;
    std::size_t writeUncompressedCursor = 0U;
    for (std::uint32_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        std::uint32_t uncompressedSize = 0U;
        std::uint32_t compressedSize = 0U;
        const std::size_t entryOffset = 8U + static_cast<std::size_t>(chunkIndex) * 8U;
        std::memcpy(&uncompressedSize, compressedBytes.data() + entryOffset, sizeof(uncompressedSize));
        std::memcpy(&compressedSize, compressedBytes.data() + entryOffset + 4U, sizeof(compressedSize));
        if (compressedSize == 0U || compressedSize > compressedBytes.size() - readCompressedCursor ||
            uncompressedSize > expectedUncompressedSizeBytes - writeUncompressedCursor) {
            return std::unexpected("Corrupt parallel Zstandard chunk bounds in planet archive");
        }
        slices[chunkIndex] = ChunkSlice{
            .compressedOffset = readCompressedCursor,
            .compressedSize = compressedSize,
            .uncompressedOffset = writeUncompressedCursor,
            .uncompressedSize = uncompressedSize,
        };
        readCompressedCursor += compressedSize;
        writeUncompressedCursor += uncompressedSize;
    }
    if (readCompressedCursor != compressedBytes.size() || writeUncompressedCursor != expectedUncompressedSizeBytes) {
        return std::unexpected("Parallel Zstandard chunk total sizes disagree with checkpoint header");
    }

    std::vector<std::uint8_t> uncompressedBytes(static_cast<std::size_t>(expectedUncompressedSizeBytes));
    std::vector<std::expected<void, std::string>> chunkStatuses(chunkCount);
    auto decompressChunk = [&](std::size_t chunkIndex) {
        const auto& slice = slices[chunkIndex];
        chunkStatuses[chunkIndex] = decompressSingleFrameInto(
            compressedBytes.subspan(slice.compressedOffset, slice.compressedSize),
            std::span<std::uint8_t>(uncompressedBytes.data() + slice.uncompressedOffset, slice.uncompressedSize),
            decompressionDictionary);
    };
    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        workQueue->runBatch(chunkCount, decompressChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            decompressChunk(chunkIndex);
        }
    }
    for (const auto& status : chunkStatuses) {
        if (!status) {
            return std::unexpected(status.error());
        }
    }
    return uncompressedBytes;
}

} // namespace derivean::engine::planetPersistence
