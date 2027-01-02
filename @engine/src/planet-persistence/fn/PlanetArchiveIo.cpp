#include "planet-persistence/fn/PlanetArchiveIo.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"
#include "planet-persistence/fn/SerializePlanetColumns.hpp"
#include "planet-persistence/fn/ZstdCompression.hpp"
#include "planet-run/fn/AgeYears.hpp"

#include <chrono>
#include <format>
#include <memory>
#include <system_error>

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
    core::WorkQueue* workQueue) {
    auto uncompressedPayload = serializeCheckpointPayload(configuration, snapshot);
    if (!uncompressedPayload) {
        return std::unexpected(std::move(uncompressedPayload.error()));
    }
    auto compressedPayload = compressArchivePayload(*uncompressedPayload, compressionLevel, workQueue);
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
    return captured;
}

std::expected<PlanetArchiveSummary, std::string> inspectPlanetArchive(const std::filesystem::path& archivePath) {
    std::error_code sizeError;
    const std::uint64_t fileSizeBytes = std::filesystem::file_size(archivePath, sizeError);
    if (sizeError) {
        return std::unexpected(
            std::format("Failed to inspect planet archive '{}': {}", archivePath.string(), sizeError.message()));
    }
    if (fileSizeBytes < planetArchiveHeaderByteSize + planetArchiveFooterByteSize) {
        return std::unexpected("Planet archive file is smaller than minimum valid header and footer size");
    }

    auto headerBytes = readFileByteRange(archivePath, 0U, planetArchiveHeaderByteSize);
    if (!headerBytes) {
        return std::unexpected(std::move(headerBytes.error()));
    }
    auto header = decodeAndValidatePlanetArchiveHeader(*headerBytes);
    if (!header) {
        return std::unexpected(std::move(header.error()));
    }

    auto footerBytes =
        readFileByteRange(archivePath, fileSizeBytes - planetArchiveFooterByteSize, planetArchiveFooterByteSize);
    if (!footerBytes) {
        return std::unexpected(std::move(footerBytes.error()));
    }
    auto footer = decodeAndValidatePlanetArchiveFooter(*footerBytes);
    if (!footer) {
        return std::unexpected(std::move(footer.error()));
    }
    if (footer->checkpointIndexOffsetBytes != header->checkpointIndexOffsetBytes ||
        footer->checkpointCount != header->checkpointCount) {
        return std::unexpected("Planet archive header and footer index metadata disagree");
    }

    const std::uint64_t expectedFooterOffsetBytes = fileSizeBytes - planetArchiveFooterByteSize;
    const std::uint64_t indexByteSize =
        static_cast<std::uint64_t>(header->checkpointCount) * planetArchiveCheckpointIndexEntryByteSize;
    if (header->checkpointIndexOffsetBytes < planetArchiveHeaderByteSize ||
        header->checkpointIndexOffsetBytes > expectedFooterOffsetBytes ||
        expectedFooterOffsetBytes - header->checkpointIndexOffsetBytes != indexByteSize) {
        return std::unexpected("Planet archive checkpoint index offset does not align with archive footer");
    }

    auto indexBytes = readFileByteRange(archivePath, header->checkpointIndexOffsetBytes, indexByteSize);
    if (!indexBytes) {
        return std::unexpected(std::move(indexBytes.error()));
    }
    if (computeArchiveChecksum(*indexBytes) != footer->indexTableChecksum) {
        return std::unexpected("Corrupt planet archive checkpoint index checksum");
    }

    auto checkpoints = decodeCheckpointIndexTable(*indexBytes, header->checkpointCount, fileSizeBytes);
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

std::expected<std::vector<std::uint8_t>, std::string> readRawCompressedCheckpointPayload(
    const std::filesystem::path& archivePath, const PlanetArchiveCheckpointEntry& entry, core::WorkQueue* workQueue) {
    auto compressedBytes = readFileByteRange(archivePath, entry.compressedOffsetBytes, entry.compressedSizeBytes);
    if (!compressedBytes) {
        return std::unexpected(std::move(compressedBytes.error()));
    }
    if (computeArchiveChecksum(*compressedBytes, workQueue) != entry.checksum) {
        return std::unexpected(
            std::format("Corrupt checkpoint payload checksum at step {} in '{}'", entry.step, archivePath.string()));
    }
    return compressedBytes;
}

std::expected<LoadedPlanetCheckpoint, std::string> loadPlanetCheckpoint(const std::filesystem::path& archivePath,
                                                                        std::optional<std::uint64_t> requestedStep,
                                                                        core::WorkQueue* workQueue) {
    const auto loadStartClock = std::chrono::steady_clock::now();
    auto summary = inspectPlanetArchive(archivePath);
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

    auto compressedBytes = readRawCompressedCheckpointPayload(archivePath, *selectedEntry, workQueue);
    if (!compressedBytes) {
        return std::unexpected(std::move(compressedBytes.error()));
    }
    const auto readEndClock = std::chrono::steady_clock::now();
    auto uncompressedBytes =
        decompressArchivePayload(*compressedBytes, selectedEntry->uncompressedSizeBytes, workQueue);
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
            },
    };
}

} // namespace derivean::engine::planetPersistence
