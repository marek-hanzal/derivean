#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <mutex>
#include <span>
#include <string>
#include <vector>

struct ZSTD_CDict_s;
struct ZSTD_DDict_s;

namespace derivean::engine::planetPersistence {

// Non-owning RAII decompression dictionary view (`ZSTD_createDDict_byReference`, zstd v1.6.0+, docs/credits.md)
// backed directly by zero-copy memory-mapped archive bytes. Must not outlive the backing byte span.
class ZstdBorrowedDecompressionDictionary final {
  public:
    ZstdBorrowedDecompressionDictionary() noexcept = default;
    ~ZstdBorrowedDecompressionDictionary() noexcept;

    ZstdBorrowedDecompressionDictionary(const ZstdBorrowedDecompressionDictionary&) = delete;
    ZstdBorrowedDecompressionDictionary& operator=(const ZstdBorrowedDecompressionDictionary&) = delete;

    ZstdBorrowedDecompressionDictionary(ZstdBorrowedDecompressionDictionary&& other) noexcept;
    ZstdBorrowedDecompressionDictionary& operator=(ZstdBorrowedDecompressionDictionary&& other) noexcept;

    [[nodiscard]] static std::expected<ZstdBorrowedDecompressionDictionary, std::string> createByReference(
        std::span<const std::uint8_t> dictionaryBytes);

    [[nodiscard]] const ZSTD_DDict_s* handle() const noexcept {
        return handle_;
    }

    [[nodiscard]] std::uint32_t dictionaryIdentifier() const noexcept {
        return dictionaryIdentifier_;
    }

  private:
    ZstdBorrowedDecompressionDictionary(ZSTD_DDict_s* handle, std::uint32_t dictionaryIdentifier) noexcept;

    ZSTD_DDict_s* handle_ = nullptr;
    std::uint32_t dictionaryIdentifier_ = 0U;
};

// Thread-safe RAII owner of a trained Zstandard dictionary plus cached compiled `ZSTD_CDict` (per compression level)
// and `ZSTD_DDict` tables for zero-overhead parallel chunk compression and decompression across `core::WorkQueue`.
class alignas(concurrency::cacheLineAlignmentBytes) ZstdDictionaryCodec final {
  public:
    ~ZstdDictionaryCodec() noexcept;

    ZstdDictionaryCodec(const ZstdDictionaryCodec&) = delete;
    ZstdDictionaryCodec& operator=(const ZstdDictionaryCodec&) = delete;

    [[nodiscard]] static std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> createFromBytes(
        std::vector<std::uint8_t> rawDictionaryBytes, int prewarmCompressionLevel = defaultArchiveCompressionLevel);

    // Deterministically trains a Zstandard dictionary from representative sample byte slices using
    // `ZDICT_trainFromBuffer` and `ZDICT_finalizeDictionary` (docs/credits.md).
    [[nodiscard]] static std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> trainFromSamples(
        std::span<const std::span<const std::uint8_t>> trainingSamples,
        std::size_t targetDictionaryByteSize = defaultArchiveDictionaryByteSize,
        int targetCompressionLevel = defaultArchiveCompressionLevel);

    // Deterministically slices a serialized planetary checkpoint payload into representative samples and trains a
    // compact archive-resident dictionary suitable for embedding in `.drvplanet`.
    [[nodiscard]] static std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string>
    trainFromCheckpointPayload(std::span<const std::uint8_t> uncompressedCheckpointBytes,
                               std::size_t targetDictionaryByteSize = defaultArchiveDictionaryByteSize,
                               int targetCompressionLevel = defaultArchiveCompressionLevel);

    [[nodiscard]] std::span<const std::uint8_t> dictionaryBytes() const noexcept {
        return dictionaryBytes_;
    }

    [[nodiscard]] std::uint32_t dictionaryIdentifier() const noexcept {
        return dictionaryIdentifier_;
    }

    [[nodiscard]] std::uint64_t dictionaryChecksum() const noexcept {
        return dictionaryChecksum_;
    }

    [[nodiscard]] const ZSTD_DDict_s* decompressionDictionary() const noexcept {
        return decompressionDictionary_;
    }

    // Lock-free on warm levels; lazily digests and caches a `ZSTD_CDict` for any supported compression level [1..19].
    [[nodiscard]] const ZSTD_CDict_s* acquireCompressionDictionary(int compressionLevel) const;

  private:
    static constexpr std::size_t compressionLevelSlotCount =
        static_cast<std::size_t>(maximumArchiveCompressionLevel) + 1U;

    ZstdDictionaryCodec(std::vector<std::uint8_t> rawDictionaryBytes, std::uint32_t dictionaryIdentifier,
                        std::uint64_t dictionaryChecksum, ZSTD_DDict_s* decompressionDictionary) noexcept;

    std::vector<std::uint8_t> dictionaryBytes_{};
    std::uint32_t dictionaryIdentifier_ = 0U;
    std::uint64_t dictionaryChecksum_ = 0U;
    ZSTD_DDict_s* decompressionDictionary_ = nullptr;

    // Lock-free published CDict table isolated from compressionDictionaryMutex_ on its own 128-byte cache line.
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::array<
        std::atomic<const ZSTD_CDict_s*>, compressionLevelSlotCount> publishedCompressionDictionaries_{};

    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex compressionDictionaryMutex_{};
    mutable std::array<ZSTD_CDict_s*, compressionLevelSlotCount> ownedCompressionDictionaries_{};
};

} // namespace derivean::engine::planetPersistence
