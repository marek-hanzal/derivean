// Cohesive Deep-Time checkpoint recorder service (272 lines): thread-safely records periodic compressed checkpoints
// during evolution and preserves prior source-archive checkpoints and embedded Zstandard dictionaries on save.
#include "planet-persistence/service/DeepTimeCheckpointRecorder.hpp"

#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/service/MappedReadOnlyFile.hpp"
#include "planet-persistence/service/PlanetArchiveWriter.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <algorithm>
#include <memory>
#include <system_error>
#include <utility>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] bool hasMatchingStepAndRevision(const std::vector<CapturedPlanetCheckpoint>& checkpoints,
                                              std::uint64_t step, std::uint64_t revision) noexcept {
    return std::ranges::any_of(checkpoints, [&](const CapturedPlanetCheckpoint& existing) noexcept {
        return existing.entry.step == step && existing.entry.revision == revision;
    });
}

} // namespace

DeepTimeCheckpointRecorder::DeepTimeCheckpointRecorder(std::uint64_t checkpointIntervalMegayears,
                                                       int compressionLevel) noexcept
    : checkpointIntervalMegayears_(checkpointIntervalMegayears), compressionLevel_(compressionLevel) {
}

void DeepTimeCheckpointRecorder::resetForFreshRun(std::uint64_t runIdentity,
                                                  std::uint64_t checkpointIntervalMegayears) {
    const std::lock_guard lock(mutex_);
    runIdentity_ = runIdentity;
    checkpointIntervalMegayears_ = checkpointIntervalMegayears;
    sourceArchivePath_.reset();
    sourcePlanetIdentityHash_.fill(0U);
    loadedCheckpointStep_ = 0U;
    loadedSnapshotRevision_ = 0U;
    capturedCheckpoints_.clear();
}

void DeepTimeCheckpointRecorder::ensureFreshRunInitialized(std::uint64_t runIdentity,
                                                           std::uint64_t checkpointIntervalMegayears) {
    const std::lock_guard lock(mutex_);
    if (runIdentity_ == runIdentity) {
        return;
    }
    runIdentity_ = runIdentity;
    checkpointIntervalMegayears_ = checkpointIntervalMegayears;
    sourceArchivePath_.reset();
    sourcePlanetIdentityHash_.fill(0U);
    loadedCheckpointStep_ = 0U;
    loadedSnapshotRevision_ = 0U;
    capturedCheckpoints_.clear();
}

void DeepTimeCheckpointRecorder::resetForLoadedArchive(std::uint64_t runIdentity,
                                                       const std::filesystem::path& sourceArchivePath,
                                                       const PlanetArchiveHeader& archiveHeader,
                                                       const PlanetArchiveCheckpointEntry& loadedEntry) {
    const std::lock_guard lock(mutex_);
    runIdentity_ = runIdentity;
    checkpointIntervalMegayears_ = archiveHeader.checkpointIntervalMegayears;
    sourceArchivePath_ = sourceArchivePath;
    sourcePlanetIdentityHash_ = archiveHeader.planetIdentityHash;
    loadedCheckpointStep_ = loadedEntry.step;
    loadedSnapshotRevision_ = loadedEntry.revision;
    capturedCheckpoints_.clear();
}

void DeepTimeCheckpointRecorder::onSnapshotCommitted(
    std::uint64_t runIdentity, const planetRun::Configuration& configuration,
    const std::shared_ptr<const planetRun::Snapshot>& previousSnapshot,
    const std::shared_ptr<const planetRun::Snapshot>& committedSnapshot, core::WorkQueue* workQueue) {
    if (!committedSnapshot || !committedSnapshot->sample || !committedSnapshot->sample->columns) {
        return;
    }
    if (committedSnapshot->sample->time.mode != simulation::time::TimeMode::DeepTime) {
        return;
    }

    std::uint64_t intervalMegayears = defaultCheckpointIntervalMegayears;
    int compressionLevel = defaultArchiveCompressionLevel;
    bool capturePreviousStepZero = false;
    {
        const std::lock_guard lock(mutex_);
        if (runIdentity_ != runIdentity) {
            runIdentity_ = runIdentity;
            sourceArchivePath_.reset();
            sourcePlanetIdentityHash_.fill(0U);
            loadedCheckpointStep_ = 0U;
            loadedSnapshotRevision_ = 0U;
            capturedCheckpoints_.clear();
        }
        intervalMegayears = checkpointIntervalMegayears_;
        compressionLevel = compressionLevel_;
        if (previousSnapshot && previousSnapshot->sample &&
            previousSnapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
            previousSnapshot->sample->time.step == 0U && !sourceArchivePath_.has_value() &&
            !hasMatchingStepAndRevision(capturedCheckpoints_, 0U, previousSnapshot->revision())) {
            capturePreviousStepZero = true;
        }
    }

    const std::uint64_t previousStep =
        (previousSnapshot && previousSnapshot->sample) ? previousSnapshot->sample->time.step : 0U;
    const std::uint64_t currentStep = committedSnapshot->sample->time.step;
    const bool captureCurrent =
        previousSnapshot != nullptr &&
        shouldCaptureDeepTimeCheckpoint(previousStep, currentStep, configuration.stepCount, intervalMegayears);

    std::optional<CapturedPlanetCheckpoint> stepZeroCheckpoint;
    std::optional<CapturedPlanetCheckpoint> currentCheckpoint;
    if (capturePreviousStepZero || captureCurrent) {
        // Offload background Deep-Time checkpoint Zstandard compression onto the Efficiency-core pool when no explicit
        // WorkQueue was supplied, keeping Performance cores free for active simulation and rendering.
        workerPool::SharedWorkQueueLease efficiencyQueueLease;
        core::WorkQueue* activeCompressionQueue = workQueue;
        if (activeCompressionQueue == nullptr) {
            efficiencyQueueLease = workerPool::tryAcquireSharedEfficiencyWorkQueueLease();
            activeCompressionQueue = efficiencyQueueLease.workQueue();
        }
        if (capturePreviousStepZero) {
            if (auto captured = captureCompressedPlanetCheckpoint(configuration, *previousSnapshot, compressionLevel,
                                                                  activeCompressionQueue);
                captured) {
                stepZeroCheckpoint = std::move(*captured);
            }
        }
        if (captureCurrent) {
            if (auto captured = captureCompressedPlanetCheckpoint(configuration, *committedSnapshot, compressionLevel,
                                                                  activeCompressionQueue);
                captured) {
                currentCheckpoint = std::move(*captured);
            }
        }
    }

    if (!stepZeroCheckpoint && !currentCheckpoint) {
        return;
    }
    const std::lock_guard lock(mutex_);
    if (runIdentity_ != runIdentity) {
        return;
    }
    if (stepZeroCheckpoint && !hasMatchingStepAndRevision(capturedCheckpoints_, stepZeroCheckpoint->entry.step,
                                                          stepZeroCheckpoint->entry.revision)) {
        capturedCheckpoints_.push_back(std::move(*stepZeroCheckpoint));
    }
    if (currentCheckpoint && !hasMatchingStepAndRevision(capturedCheckpoints_, currentCheckpoint->entry.step,
                                                         currentCheckpoint->entry.revision)) {
        capturedCheckpoints_.push_back(std::move(*currentCheckpoint));
    }
}

RecordedRunCheckpointMetadata DeepTimeCheckpointRecorder::snapshotMetadata() const {
    const std::lock_guard lock(mutex_);
    return RecordedRunCheckpointMetadata{
        .runIdentity = runIdentity_,
        .checkpointIntervalMegayears = checkpointIntervalMegayears_,
        .sourceArchivePath = sourceArchivePath_,
        .sourcePlanetIdentityHash = sourcePlanetIdentityHash_,
        .loadedCheckpointStep = loadedCheckpointStep_,
        .loadedSnapshotRevision = loadedSnapshotRevision_,
    };
}

RecordedRunCheckpoints DeepTimeCheckpointRecorder::snapshotRecordedState() const {
    const std::lock_guard lock(mutex_);
    return RecordedRunCheckpoints{
        .runIdentity = runIdentity_,
        .checkpointIntervalMegayears = checkpointIntervalMegayears_,
        .sourceArchivePath = sourceArchivePath_,
        .sourcePlanetIdentityHash = sourcePlanetIdentityHash_,
        .loadedCheckpointStep = loadedCheckpointStep_,
        .loadedSnapshotRevision = loadedSnapshotRevision_,
        .capturedCheckpoints = capturedCheckpoints_,
    };
}

std::expected<PlanetArchiveSummary, std::string> DeepTimeCheckpointRecorder::writeArchiveWithCurrentSnapshot(
    const std::filesystem::path& destinationArchivePath, const planetRun::Configuration& configuration,
    const planetRun::Snapshot& currentSnapshot, core::WorkQueue* workQueue) const {
    if (!currentSnapshot.sample || !currentSnapshot.sample->columns) {
        return std::unexpected("Cannot save planet archive without committed snapshot");
    }

    const RecordedRunCheckpoints recorded = snapshotRecordedState();
    const int compressionLevel = compressionLevel_;

    std::vector<CapturedPlanetCheckpoint> orderedCheckpoints;
    std::shared_ptr<const ZstdDictionaryCodec> sourceDictionary;
    std::error_code sourceExistsError;
    if (recorded.sourceArchivePath.has_value() &&
        std::filesystem::exists(*recorded.sourceArchivePath, sourceExistsError) && !sourceExistsError) {
        if (auto mappedSource =
                MappedReadOnlyFile::open(*recorded.sourceArchivePath, MappedFileAccessPattern::Sequential);
            mappedSource) {
            if (auto sourceSummary = inspectMappedPlanetArchive(*mappedSource, *recorded.sourceArchivePath);
                sourceSummary && sourceSummary->header.planetIdentityHash == recorded.sourcePlanetIdentityHash) {
                auto loadedDictionary =
                    loadArchiveEmbeddedDictionary(*mappedSource, sourceSummary->header, compressionLevel);
                if (!loadedDictionary) {
                    return std::unexpected(std::move(loadedDictionary.error()));
                }
                sourceDictionary = std::move(*loadedDictionary);
                for (const auto& entry : sourceSummary->checkpoints) {
                    if (entry.step <= recorded.loadedCheckpointStep) {
                        auto compressedSlice =
                            mappedSource->slice(entry.compressedOffsetBytes, entry.compressedSizeBytes);
                        if (!compressedSlice) {
                            return std::unexpected(std::move(compressedSlice.error()));
                        }
                        if (computeArchiveChecksum(*compressedSlice, workQueue) != entry.checksum) {
                            return std::unexpected("Corrupt checkpoint payload checksum in source planet archive");
                        }
                        const bool usesDictionary = (entry.entryFlags & checkpointEntryFlagUsesArchiveDictionary) != 0U;
                        orderedCheckpoints.push_back(CapturedPlanetCheckpoint{
                            .entry = entry,
                            .compressedPayload = std::make_shared<const std::vector<std::uint8_t>>(
                                compressedSlice->begin(), compressedSlice->end()),
                            .dictionaryChecksum = usesDictionary ? sourceSummary->header.dictionaryChecksum : 0U,
                        });
                    }
                }
            }
        }
    }

    for (const auto& captured : recorded.capturedCheckpoints) {
        if (!hasMatchingStepAndRevision(orderedCheckpoints, captured.entry.step, captured.entry.revision)) {
            orderedCheckpoints.push_back(captured);
        }
    }

    const std::uint64_t currentStep = currentSnapshot.sample->time.step;
    const std::uint64_t currentRevision = currentSnapshot.revision();
    if (!hasMatchingStepAndRevision(orderedCheckpoints, currentStep, currentRevision)) {
        auto currentCaptured = captureCompressedPlanetCheckpoint(configuration, currentSnapshot, compressionLevel,
                                                                 workQueue, sourceDictionary.get());
        if (!currentCaptured) {
            return std::unexpected(std::move(currentCaptured.error()));
        }
        orderedCheckpoints.push_back(std::move(*currentCaptured));
    }

    std::ranges::stable_sort(orderedCheckpoints,
                             [](const CapturedPlanetCheckpoint& left, const CapturedPlanetCheckpoint& right) noexcept {
                                 if (left.entry.step != right.entry.step) {
                                     return left.entry.step < right.entry.step;
                                 }
                                 return left.entry.revision < right.entry.revision;
                             });

    PlanetArchiveWriter writer;
    if (auto opened = writer.open(destinationArchivePath, configuration, recorded.checkpointIntervalMegayears,
                                  compressionLevel, sourceDictionary, false);
        !opened) {
        return std::unexpected(std::move(opened.error()));
    }
    for (const auto& checkpoint : orderedCheckpoints) {
        if (auto appended = writer.appendCapturedCheckpoint(checkpoint); !appended) {
            return std::unexpected(std::move(appended.error()));
        }
    }
    return writer.finalize();
}

} // namespace derivean::engine::planetPersistence
