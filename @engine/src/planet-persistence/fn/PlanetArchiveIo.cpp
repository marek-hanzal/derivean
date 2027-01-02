#include "planet-persistence/fn/PlanetArchiveIo.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/SerializePlanetColumns.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <format>
#include <memory>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] std::uint64_t computeMegayearBucket(std::uint64_t step, std::uint64_t stepCount,
                                                  std::uint64_t intervalMegayears) noexcept {
    if (stepCount == 0U || intervalMegayears == 0U) {
        return 0U;
    }
    const auto exactYears = simulation::time::ExactSeconds::fromProductRatio(
        step, simulation::chronology::planetGenerationYears, stepCount);
    const std::uint64_t wholeYears =
        exactYears.wholeSeconds > 0 ? static_cast<std::uint64_t>(exactYears.wholeSeconds) : 0U;
    const std::uint64_t yearsPerBucket = intervalMegayears * yearsPerMegayear;
    return yearsPerBucket > 0U ? (wholeYears / yearsPerBucket) : 0U;
}

} // namespace

std::expected<void, std::string> validatePlanetStorageSlotName(std::string_view slotName) {
    if (slotName.empty() || slotName.size() > 32U) {
        return std::unexpected("Planet slot name must be 1 to 32 lowercase ASCII characters");
    }
    for (const char character : slotName) {
        const bool isLowercaseLetter = character >= 'a' && character <= 'z';
        const bool isDigit = character >= '0' && character <= '9';
        const bool isSeparator = character == '_' || character == '-';
        if (!isLowercaseLetter && !isDigit && !isSeparator) {
            return std::unexpected("Planet slot name may contain only lowercase ASCII letters, digits, '-' or '_'");
        }
    }
    return {};
}

bool shouldCaptureDeepTimeCheckpoint(std::uint64_t previousStep, std::uint64_t currentStep, std::uint64_t stepCount,
                                     std::uint64_t checkpointIntervalMegayears) noexcept {
    if (stepCount == 0U) {
        return false;
    }
    if (currentStep >= stepCount) {
        return true;
    }
    if (checkpointIntervalMegayears == 0U || currentStep <= previousStep) {
        return false;
    }
    return computeMegayearBucket(currentStep, stepCount, checkpointIntervalMegayears) >
           computeMegayearBucket(previousStep, stepCount, checkpointIntervalMegayears);
}

std::expected<CapturedPlanetCheckpoint, std::string> captureCompressedPlanetCheckpoint(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot, int compressionLevel,
    core::WorkQueue* workQueue, const ZstdDictionaryCodec* compressionDictionary) {
    auto uncompressedPayload = serializeCheckpointPayload(configuration, snapshot);
    if (!uncompressedPayload) {
        return std::unexpected(std::move(uncompressedPayload.error()));
    }
    const ZSTD_CDict_s* const compiledDictionary =
        compressionDictionary != nullptr ? compressionDictionary->acquireCompressionDictionary(compressionLevel)
                                         : nullptr;
    auto compressedPayload =
        compressArchivePayload(*uncompressedPayload, compressionLevel, workQueue, compiledDictionary);
    if (!compressedPayload) {
        return std::unexpected(std::move(compressedPayload.error()));
    }

    const auto& sampleTime = snapshot.sample->time;
    std::uint64_t entryFlags = 0U;
    if (sampleTime.step >= configuration.stepCount) {
        entryFlags |= checkpointEntryFlagFinalState;
    }
    if (sampleTime.mode == simulation::time::TimeMode::DayTime) {
        entryFlags |= checkpointEntryFlagDayTimeMode;
    }
    if (compiledDictionary != nullptr) {
        entryFlags |= checkpointEntryFlagUsesArchiveDictionary;
    }

    CapturedPlanetCheckpoint captured{};
    captured.entry = PlanetArchiveCheckpointEntry{
        .step = sampleTime.step,
        .revision = snapshot.revision(),
        .ageYears = planetRun::ageYears(sampleTime).toDouble(),
        .compressedOffsetBytes = 0U,
        .compressedSizeBytes = static_cast<std::uint64_t>(compressedPayload->size()),
        .uncompressedSizeBytes = static_cast<std::uint64_t>(uncompressedPayload->size()),
        .checksum = computeArchiveChecksum(*compressedPayload, workQueue),
        .entryFlags = entryFlags,
    };
    captured.compressedPayload = std::make_shared<const std::vector<std::uint8_t>>(std::move(*compressedPayload));
    captured.dictionaryChecksum = compiledDictionary != nullptr ? compressionDictionary->dictionaryChecksum() : 0U;
    return captured;
}

std::expected<LoadedPlanetCheckpoint, std::string> loadPlanetCheckpoint(const std::filesystem::path& archivePath,
                                                                        std::optional<std::uint64_t> requestedStep,
                                                                        core::WorkQueue* workQueue) {
    const auto loadStartClock = std::chrono::steady_clock::now();
    auto mappedFile = MappedReadOnlyFile::open(archivePath, MappedFileAccessPattern::Sequential);
    if (!mappedFile) {
        return std::unexpected(std::move(mappedFile.error()));
    }
    auto summary = inspectMappedPlanetArchive(*mappedFile, archivePath);
    if (!summary) {
        return std::unexpected(std::move(summary.error()));
    }
    const auto inspectEndClock = std::chrono::steady_clock::now();
    if (summary->checkpoints.empty()) {
        return std::unexpected("Planet archive contains no checkpoints");
    }

    const PlanetArchiveCheckpointEntry* selectedEntry = nullptr;
    if (requestedStep.has_value()) {
        for (auto iterator = summary->checkpoints.rbegin(); iterator != summary->checkpoints.rend(); ++iterator) {
            if (iterator->step == *requestedStep) {
                selectedEntry = &(*iterator);
                break;
            }
        }
        if (selectedEntry == nullptr) {
            return std::unexpected(std::format("Requested checkpoint step {} does not exist in '{}'", *requestedStep,
                                               archivePath.string()));
        }
    } else {
        selectedEntry = &summary->checkpoints.back();
    }

    const bool usesDictionary = (selectedEntry->entryFlags & checkpointEntryFlagUsesArchiveDictionary) != 0U;
    std::optional<ZstdBorrowedDecompressionDictionary> borrowedDictionary;
    if (usesDictionary) {
        if (summary->header.dictionarySizeBytes == 0U) {
            return std::unexpected("Checkpoint requires embedded archive dictionary that is absent");
        }
        auto dictionarySlice =
            mappedFile->slice(summary->header.dictionaryOffsetBytes, summary->header.dictionarySizeBytes);
        if (!dictionarySlice) {
            return std::unexpected(std::move(dictionarySlice.error()));
        }
        auto dictionaryView = ZstdBorrowedDecompressionDictionary::createByReference(*dictionarySlice);
        if (!dictionaryView) {
            return std::unexpected(std::move(dictionaryView.error()));
        }
        borrowedDictionary = std::move(*dictionaryView);
    }

    auto compressedSlice = mappedFile->slice(selectedEntry->compressedOffsetBytes, selectedEntry->compressedSizeBytes);
    if (!compressedSlice) {
        return std::unexpected(std::move(compressedSlice.error()));
    }
    if (workQueue == nullptr || workQueue->threadCount() <= 1U) {
        mappedFile->adviseRangeWillNeed(selectedEntry->compressedOffsetBytes, selectedEntry->compressedSizeBytes);
    }
    if (computeArchiveChecksum(*compressedSlice, workQueue) != selectedEntry->checksum) {
        return std::unexpected(std::format("Corrupt checkpoint payload checksum at step {} in '{}'",
                                           selectedEntry->step, archivePath.string()));
    }
    const auto readEndClock = std::chrono::steady_clock::now();

    auto uncompressedBytes =
        decompressArchivePayload(*compressedSlice, selectedEntry->uncompressedSizeBytes, workQueue,
                                 borrowedDictionary.has_value() ? borrowedDictionary->handle() : nullptr);
    if (!uncompressedBytes) {
        return std::unexpected(std::move(uncompressedBytes.error()));
    }
    const auto decompressEndClock = std::chrono::steady_clock::now();

    auto decoded = deserializeCheckpointPayload(*uncompressedBytes, workQueue);
    if (!decoded) {
        return std::unexpected(std::move(decoded.error()));
    }
    if (decoded->snapshot->sample->time.step != selectedEntry->step ||
        decoded->snapshot->revision() != selectedEntry->revision) {
        return std::unexpected("Decoded checkpoint step or revision disagrees with archive index");
    }

    const auto loadEndClock = std::chrono::steady_clock::now();
    const double elapsedMilliseconds = std::chrono::duration<double, std::milli>(loadEndClock - loadStartClock).count();
    return LoadedPlanetCheckpoint{
        .header = summary->header,
        .entry = *selectedEntry,
        .configuration = decoded->configuration,
        .snapshot = std::move(decoded->snapshot),
        .loadDurationMilliseconds = elapsedMilliseconds,
        .timings =
            PlanetCheckpointLoadTimings{
                .inspectMilliseconds =
                    std::chrono::duration<double, std::milli>(inspectEndClock - loadStartClock).count(),
                .readAndChecksumMilliseconds =
                    std::chrono::duration<double, std::milli>(readEndClock - inspectEndClock).count(),
                .decompressMilliseconds =
                    std::chrono::duration<double, std::milli>(decompressEndClock - readEndClock).count(),
                .deserializeMilliseconds = decoded->deserializeMilliseconds,
                .gridAcquireMilliseconds = decoded->gridAcquireMilliseconds,
                .validateMilliseconds = decoded->validateMilliseconds,
                .usedMemoryMappedZeroCopy = true,
                .usedArchiveDictionary = usesDictionary,
                .zeroCopyMappedReadBytes = static_cast<std::uint64_t>(compressedSlice->size()),
            },
    };
}

} // namespace derivean::engine::planetPersistence
