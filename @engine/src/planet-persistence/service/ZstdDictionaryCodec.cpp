#include "planet-persistence/service/ZstdDictionaryCodec.hpp"

#include "planet-persistence/fn/ArchiveChecksums.hpp"

#include <algorithm>
#include <cstring>
#include <format>
#include <utility>
#include <zdict.h>
#include <zstd.h>

namespace derivean::engine::planetPersistence {
namespace {

constexpr std::size_t minimumDictionaryTrainingSampleBytes = 16U;
constexpr std::size_t minimumDictionaryByteSize = 1024U;
constexpr std::size_t checkpointTrainingSliceBytes = 2048U;
constexpr std::size_t maximumCheckpointTrainingSampleCount = 768U;
constexpr std::size_t minimumCheckpointTrainingSampleCount = 16U;

[[nodiscard]] std::uint32_t computeDeterministicDictionaryIdentifier(std::span<const std::uint8_t> contentBytes) {
    // Map CRC-32 into Zstandard's private non-reserved dictionary identifier range [32768, 2^31 - 1].
    constexpr std::uint32_t minimumPrivateIdentifier = 32768U;
    constexpr std::uint32_t identifierSpan = (1U << 31U) - minimumPrivateIdentifier;
    const auto checksum = static_cast<std::uint32_t>(computeArchiveChecksum(contentBytes));
    return minimumPrivateIdentifier + (checksum % identifierSpan);
}

} // namespace

ZstdBorrowedDecompressionDictionary::ZstdBorrowedDecompressionDictionary(ZSTD_DDict_s* handle,
                                                                         std::uint32_t dictionaryIdentifier) noexcept
    : handle_(handle), dictionaryIdentifier_(dictionaryIdentifier) {
}

ZstdBorrowedDecompressionDictionary::~ZstdBorrowedDecompressionDictionary() noexcept {
    if (handle_ != nullptr) {
        ZSTD_freeDDict(handle_);
        handle_ = nullptr;
    }
}

ZstdBorrowedDecompressionDictionary::ZstdBorrowedDecompressionDictionary(
    ZstdBorrowedDecompressionDictionary&& other) noexcept
    : handle_(std::exchange(other.handle_, nullptr)),
      dictionaryIdentifier_(std::exchange(other.dictionaryIdentifier_, 0U)) {
}

ZstdBorrowedDecompressionDictionary& ZstdBorrowedDecompressionDictionary::operator=(
    ZstdBorrowedDecompressionDictionary&& other) noexcept {
    if (this != &other) {
        if (handle_ != nullptr) {
            ZSTD_freeDDict(handle_);
        }
        handle_ = std::exchange(other.handle_, nullptr);
        dictionaryIdentifier_ = std::exchange(other.dictionaryIdentifier_, 0U);
    }
    return *this;
}

std::expected<ZstdBorrowedDecompressionDictionary, std::string> ZstdBorrowedDecompressionDictionary::createByReference(
    std::span<const std::uint8_t> dictionaryBytes) {
    if (dictionaryBytes.empty() || dictionaryBytes.size() > maximumArchiveDictionaryByteSize) {
        return std::unexpected("Zstandard dictionary byte size is out of supported range");
    }
    const std::uint32_t identifier = ZDICT_getDictID(dictionaryBytes.data(), dictionaryBytes.size());
    if (identifier == 0U) {
        return std::unexpected("Corrupt or unrecognized Zstandard dictionary header");
    }
    ZSTD_DDict* const handle = ZSTD_createDDict_byReference(dictionaryBytes.data(), dictionaryBytes.size());
    if (handle == nullptr) {
        return std::unexpected("Failed to build zero-copy Zstandard decompression dictionary");
    }
    return ZstdBorrowedDecompressionDictionary{handle, identifier};
}

ZstdDictionaryCodec::ZstdDictionaryCodec(std::vector<std::uint8_t> rawDictionaryBytes,
                                         std::uint32_t dictionaryIdentifier, std::uint64_t dictionaryChecksum,
                                         ZSTD_DDict_s* decompressionDictionary) noexcept
    : dictionaryBytes_(std::move(rawDictionaryBytes)), dictionaryIdentifier_(dictionaryIdentifier),
      dictionaryChecksum_(dictionaryChecksum), decompressionDictionary_(decompressionDictionary) {
    for (auto& slot : publishedCompressionDictionaries_) {
        slot.store(nullptr, std::memory_order_relaxed);
    }
}

ZstdDictionaryCodec::~ZstdDictionaryCodec() noexcept {
    for (ZSTD_CDict_s* entry : ownedCompressionDictionaries_) {
        if (entry != nullptr) {
            ZSTD_freeCDict(entry);
        }
    }
    if (decompressionDictionary_ != nullptr) {
        ZSTD_freeDDict(decompressionDictionary_);
        decompressionDictionary_ = nullptr;
    }
}

std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> ZstdDictionaryCodec::createFromBytes(
    std::vector<std::uint8_t> rawDictionaryBytes, int prewarmCompressionLevel) {
    if (rawDictionaryBytes.empty() || rawDictionaryBytes.size() > maximumArchiveDictionaryByteSize) {
        return std::unexpected("Zstandard dictionary byte size is out of supported range");
    }
    const std::uint32_t identifier = ZDICT_getDictID(rawDictionaryBytes.data(), rawDictionaryBytes.size());
    if (identifier == 0U) {
        return std::unexpected("Corrupt or invalid Zstandard dictionary header");
    }
    ZSTD_DDict* const decompressionDictionary = ZSTD_createDDict(rawDictionaryBytes.data(), rawDictionaryBytes.size());
    if (decompressionDictionary == nullptr) {
        return std::unexpected("Failed to compile Zstandard decompression dictionary");
    }
    const std::uint64_t checksum = computeArchiveChecksum(rawDictionaryBytes);
    std::shared_ptr<ZstdDictionaryCodec> codec(
        new ZstdDictionaryCodec(std::move(rawDictionaryBytes), identifier, checksum, decompressionDictionary));
    if (codec->acquireCompressionDictionary(prewarmCompressionLevel) == nullptr) {
        return std::unexpected("Failed to compile Zstandard compression dictionary");
    }
    return codec;
}

std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> ZstdDictionaryCodec::trainFromSamples(
    std::span<const std::span<const std::uint8_t>> trainingSamples, std::size_t targetDictionaryByteSize,
    int targetCompressionLevel) {
    const std::size_t clampedTargetBytes = std::clamp(targetDictionaryByteSize, minimumDictionaryByteSize,
                                                      static_cast<std::size_t>(maximumArchiveDictionaryByteSize));
    const int clampedLevel =
        std::clamp(targetCompressionLevel, minimumArchiveCompressionLevel, maximumArchiveCompressionLevel);

    std::size_t totalSampleBytes = 0U;
    std::vector<std::size_t> sampleSizes;
    sampleSizes.reserve(trainingSamples.size());
    for (const auto sample : trainingSamples) {
        if (sample.size() >= minimumDictionaryTrainingSampleBytes) {
            totalSampleBytes += sample.size();
            sampleSizes.push_back(sample.size());
        }
    }
    if (sampleSizes.size() < 8U || totalSampleBytes < minimumDictionaryByteSize) {
        return std::unexpected("Insufficient training samples to build a Zstandard dictionary");
    }

    std::vector<std::uint8_t> concatenatedSamples;
    concatenatedSamples.reserve(totalSampleBytes);
    for (const auto sample : trainingSamples) {
        if (sample.size() >= minimumDictionaryTrainingSampleBytes) {
            concatenatedSamples.insert(concatenatedSamples.end(), sample.begin(), sample.end());
        }
    }

    std::vector<std::uint8_t> trainedDictionary(clampedTargetBytes);
    const std::size_t trainedSize =
        ZDICT_trainFromBuffer(trainedDictionary.data(), trainedDictionary.size(), concatenatedSamples.data(),
                              sampleSizes.data(), static_cast<unsigned>(sampleSizes.size()));
    if (ZDICT_isError(trainedSize) != 0U) {
        return std::unexpected(
            std::format("Zstandard dictionary training failed: {}", ZDICT_getErrorName(trainedSize)));
    }
    trainedDictionary.resize(trainedSize);

    // Re-finalize with a deterministic private dictionary identifier and target compression level statistics.
    const std::size_t headerSize = ZDICT_getDictHeaderSize(trainedDictionary.data(), trainedDictionary.size());
    if (ZDICT_isError(headerSize) == 0U && headerSize < trainedDictionary.size()) {
        const std::span<const std::uint8_t> rawContent(trainedDictionary.data() + headerSize,
                                                       trainedDictionary.size() - headerSize);
        std::vector<std::uint8_t> finalizedDictionary(std::max(clampedTargetBytes, trainedDictionary.size()));
        const ZDICT_params_t parameters{
            .compressionLevel = clampedLevel,
            .notificationLevel = 0U,
            .dictID = computeDeterministicDictionaryIdentifier(rawContent),
        };
        const std::size_t finalizedSize = ZDICT_finalizeDictionary(
            finalizedDictionary.data(), finalizedDictionary.size(), rawContent.data(), rawContent.size(),
            concatenatedSamples.data(), sampleSizes.data(), static_cast<unsigned>(sampleSizes.size()), parameters);
        if (ZDICT_isError(finalizedSize) == 0U && finalizedSize > 0U) {
            finalizedDictionary.resize(finalizedSize);
            trainedDictionary = std::move(finalizedDictionary);
        }
    }

    return createFromBytes(std::move(trainedDictionary), clampedLevel);
}

std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> ZstdDictionaryCodec::trainFromCheckpointPayload(
    std::span<const std::uint8_t> uncompressedCheckpointBytes, std::size_t targetDictionaryByteSize,
    int targetCompressionLevel) {
    if (uncompressedCheckpointBytes.size() < checkpointTrainingSliceBytes * minimumCheckpointTrainingSampleCount) {
        return std::unexpected("Checkpoint payload is too small for Zstandard dictionary training");
    }
    const std::size_t availableSlices = uncompressedCheckpointBytes.size() / checkpointTrainingSliceBytes;
    const std::size_t selectedSampleCount = std::min(availableSlices, maximumCheckpointTrainingSampleCount);
    const std::size_t sliceStride = std::max<std::size_t>(1U, availableSlices / selectedSampleCount);

    std::vector<std::span<const std::uint8_t>> trainingSamples;
    trainingSamples.reserve(selectedSampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < selectedSampleCount; ++sampleIndex) {
        const std::size_t offsetBytes = sampleIndex * sliceStride * checkpointTrainingSliceBytes;
        if (offsetBytes + checkpointTrainingSliceBytes > uncompressedCheckpointBytes.size()) {
            break;
        }
        trainingSamples.push_back(uncompressedCheckpointBytes.subspan(offsetBytes, checkpointTrainingSliceBytes));
    }
    return trainFromSamples(trainingSamples, targetDictionaryByteSize, targetCompressionLevel);
}

const ZSTD_CDict_s* ZstdDictionaryCodec::acquireCompressionDictionary(int compressionLevel) const {
    const int clampedLevel =
        std::clamp(compressionLevel, minimumArchiveCompressionLevel, maximumArchiveCompressionLevel);
    const auto slotIndex = static_cast<std::size_t>(clampedLevel);
    if (const ZSTD_CDict_s* existing = publishedCompressionDictionaries_[slotIndex].load(std::memory_order_acquire);
        existing != nullptr) {
        return existing;
    }

    const std::lock_guard lock(compressionDictionaryMutex_);
    if (ownedCompressionDictionaries_[slotIndex] == nullptr) {
        ownedCompressionDictionaries_[slotIndex] =
            ZSTD_createCDict(dictionaryBytes_.data(), dictionaryBytes_.size(), clampedLevel);
        publishedCompressionDictionaries_[slotIndex].store(ownedCompressionDictionaries_[slotIndex],
                                                           std::memory_order_release);
    }
    return ownedCompressionDictionaries_[slotIndex];
}

} // namespace derivean::engine::planetPersistence
