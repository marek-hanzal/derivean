// Cohesive Efficiency-core MPSC delta autosave worker (284 lines): serializes flush-sequence assignment with FIFO
// enqueue, handles command/flush exceptions without stalling waiters, and wakes blocked callers on shutdown.
#include "planet-persistence/service/AsyncPlanetDeltaAutosaveWorker.hpp"

#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"

#include <exception>
#include <utility>

namespace derivean::engine::planetPersistence {

AsyncPlanetDeltaAutosaveWorker::AsyncPlanetDeltaAutosaveWorker(
    int compressionLevel, std::shared_ptr<const ZstdDictionaryCodec> compressionDictionary,
    std::size_t commandQueueCapacity, FlushExecutor flushExecutor)
    : commandQueue_(commandQueueCapacity), autosaveService_(compressionLevel, std::move(compressionDictionary)),
      flushExecutor_(std::move(flushExecutor)), workerThread_([this]() {
          runWorkerLoop();
      }) {
}

AsyncPlanetDeltaAutosaveWorker::~AsyncPlanetDeltaAutosaveWorker() {
    shutdown(true);
}

bool AsyncPlanetDeltaAutosaveWorker::submitCommand(CommandPayload&& payload) noexcept {
    if (stopRequested_.load(std::memory_order_acquire)) {
        return false;
    }
    if (!commandQueue_.tryPush(std::move(payload))) {
        droppedOverflowCommandCount_.fetch_add(1U, std::memory_order_relaxed);
        return false;
    }
    enqueuedCommandCount_.fetch_add(1U, std::memory_order_relaxed);
    wakeSignal_.fetch_add(1U, std::memory_order_seq_cst);
    wakeSignal_.notify_one();
    return true;
}

bool AsyncPlanetDeltaAutosaveWorker::enqueueBindToArchiveCheckpoint(
    const std::array<std::uint8_t, 32>& planetIdentityHash, std::uint64_t baseCheckpointStep,
    std::uint64_t baseSnapshotRevision) noexcept {
    return submitCommand(BindCheckpointCommand{
        .planetIdentityHash = planetIdentityHash,
        .baseCheckpointStep = baseCheckpointStep,
        .baseSnapshotRevision = baseSnapshotRevision,
    });
}

bool AsyncPlanetDeltaAutosaveWorker::enqueueDirtyChunkDelta(DirtySurfaceChunkDelta chunkDelta) noexcept {
    return submitCommand(std::move(chunkDelta));
}

bool AsyncPlanetDeltaAutosaveWorker::enqueuePlayerSessionUpdate(PlayerSessionState sessionState) noexcept {
    return submitCommand(sessionState);
}

std::uint64_t AsyncPlanetDeltaAutosaveWorker::submitFlushOrCompact(std::filesystem::path deltaPath,
                                                                   FileDurabilityMode durabilityMode,
                                                                   bool compactAllRecords) noexcept {
    if (stopRequested_.load(std::memory_order_acquire)) {
        return 0U;
    }
    try {
        // Serialize flush sequence assignment with MPSC enqueue so Flush N always enters the FIFO ring strictly
        // ahead of Flush N+1, while keeping dirty-chunk and session producers 100% lock-free.
        const std::lock_guard lock(flushSubmitMutex_);
        if (stopRequested_.load(std::memory_order_acquire)) {
            return 0U;
        }
        const std::uint64_t sequence = nextFlushSequence_.load(std::memory_order_relaxed) + 1U;
        FlushOrCompactCommand command{
            .deltaPath = std::move(deltaPath),
            .durabilityMode = durabilityMode,
            .flushSequence = sequence,
            .compactAllRecords = compactAllRecords,
        };
        if (!submitCommand(std::move(command))) {
            return 0U;
        }
        nextFlushSequence_.store(sequence, std::memory_order_release);
        return sequence;
    } catch (...) {
        return 0U;
    }
}

std::uint64_t AsyncPlanetDeltaAutosaveWorker::requestFlush(std::filesystem::path deltaPath,
                                                           FileDurabilityMode durabilityMode) noexcept {
    return submitFlushOrCompact(std::move(deltaPath), durabilityMode, false);
}

std::uint64_t AsyncPlanetDeltaAutosaveWorker::requestCompact(std::filesystem::path deltaPath,
                                                             FileDurabilityMode durabilityMode) noexcept {
    return submitFlushOrCompact(std::move(deltaPath), durabilityMode, true);
}

void AsyncPlanetDeltaAutosaveWorker::completeFlushSequence(std::uint64_t flushSequence) noexcept {
    const std::uint64_t previousCompleted = completedFlushSequence_.load(std::memory_order_relaxed);
    if (flushSequence > previousCompleted) {
        completedFlushSequence_.store(flushSequence, std::memory_order_seq_cst);
    }
    flushWakeEpoch_.fetch_add(1U, std::memory_order_seq_cst);
    flushWakeEpoch_.notify_all();
}

void AsyncPlanetDeltaAutosaveWorker::waitForFlushCompletion(std::uint64_t flushSequence) const noexcept {
    if (flushSequence == 0U) {
        return;
    }
    for (;;) {
        // Snapshot the monotonic flush wake epoch with seq_cst before inspecting completion or shutdown state so
        // ARM64 cannot lose a wakeup from completion, exception handling, or shutdown(false).
        const std::uint64_t wakeEpochSnapshot = flushWakeEpoch_.load(std::memory_order_seq_cst);
        const bool abortedPendingOnStop =
            stopRequested_.load(std::memory_order_seq_cst) && !drainPendingOnStop_.load(std::memory_order_seq_cst);
        if (completedFlushSequence_.load(std::memory_order_seq_cst) >= flushSequence ||
            workerExited_.load(std::memory_order_seq_cst) || abortedPendingOnStop) {
            return;
        }
        flushWakeEpoch_.wait(wakeEpochSnapshot, std::memory_order_acquire);
    }
}

void AsyncPlanetDeltaAutosaveWorker::shutdown(bool drainPendingBeforeExit) noexcept {
    if (!drainPendingBeforeExit) {
        drainPendingOnStop_.store(false, std::memory_order_seq_cst);
    }
    stopRequested_.store(true, std::memory_order_seq_cst);
    wakeSignal_.fetch_add(1U, std::memory_order_seq_cst);
    wakeSignal_.notify_all();
    if (!drainPendingBeforeExit) {
        flushWakeEpoch_.fetch_add(1U, std::memory_order_seq_cst);
        flushWakeEpoch_.notify_all();
    }
    if (workerThread_.joinable()) {
        workerThread_.join();
    }
    workerExited_.store(true, std::memory_order_seq_cst);
    flushWakeEpoch_.fetch_add(1U, std::memory_order_seq_cst);
    flushWakeEpoch_.notify_all();
}

AsyncDeltaAutosaveTelemetry AsyncPlanetDeltaAutosaveWorker::telemetry() const noexcept {
    return AsyncDeltaAutosaveTelemetry{
        .enqueuedCommandCount = enqueuedCommandCount_.load(std::memory_order_relaxed),
        .processedCommandCount = processedCommandCount_.load(std::memory_order_acquire),
        .droppedOverflowCommandCount = droppedOverflowCommandCount_.load(std::memory_order_relaxed),
        .completedFlushCount = completedFlushCount_.load(std::memory_order_acquire),
        .failedFlushCount = failedFlushCount_.load(std::memory_order_acquire),
        .lastCompletedFlushSequence = completedFlushSequence_.load(std::memory_order_acquire),
        .workerRoutedToEfficiencyCore = workerRoutedToEfficiencyCore_.load(std::memory_order_acquire),
    };
}

std::optional<DirtyChunkDeltaAutosaveReport> AsyncPlanetDeltaAutosaveWorker::lastCompletedReport() const {
    const std::lock_guard lock(reportMutex_);
    return lastCompletedReport_;
}

std::string AsyncPlanetDeltaAutosaveWorker::lastErrorMessage() const {
    const std::lock_guard lock(reportMutex_);
    return lastErrorMessage_;
}

void AsyncPlanetDeltaAutosaveWorker::executeCommand(CommandPayload& payload) {
    if (auto* bindCommand = std::get_if<BindCheckpointCommand>(&payload)) {
        autosaveService_.bindToArchiveCheckpoint(bindCommand->planetIdentityHash, bindCommand->baseCheckpointStep,
                                                 bindCommand->baseSnapshotRevision);
        return;
    }
    if (auto* chunkDelta = std::get_if<DirtySurfaceChunkDelta>(&payload)) {
        autosaveService_.recordDirtyChunkDelta(std::move(*chunkDelta));
        return;
    }
    if (const auto* sessionState = std::get_if<PlayerSessionState>(&payload)) {
        autosaveService_.updatePlayerSession(*sessionState);
        return;
    }
    if (const auto* flushCommand = std::get_if<FlushOrCompactCommand>(&payload)) {
        struct FlushCompletionGuard final {
            AsyncPlanetDeltaAutosaveWorker* worker = nullptr;
            std::uint64_t flushSequence = 0U;

            ~FlushCompletionGuard() noexcept {
                worker->completeFlushSequence(flushSequence);
            }
        };

        const FlushCompletionGuard completionGuard{this, flushCommand->flushSequence};
        try {
            auto result = flushExecutor_ ? flushExecutor_(autosaveService_, flushCommand->deltaPath,
                                                          flushCommand->durabilityMode, flushCommand->compactAllRecords)
                                         : (flushCommand->compactAllRecords
                                                ? autosaveService_.compactDeltaAutosave(flushCommand->deltaPath,
                                                                                        flushCommand->durabilityMode)
                                                : autosaveService_.flushDirtyDeltaAutosave(
                                                      flushCommand->deltaPath, flushCommand->durabilityMode));
            if (result) {
                {
                    const std::lock_guard lock(reportMutex_);
                    lastCompletedReport_ = std::move(*result);
                    lastErrorMessage_.clear();
                }
                completedFlushCount_.fetch_add(1U, std::memory_order_release);
            } else {
                {
                    const std::lock_guard lock(reportMutex_);
                    lastErrorMessage_ = std::move(result.error());
                }
                failedFlushCount_.fetch_add(1U, std::memory_order_release);
            }
        } catch (const std::exception& error) {
            failedFlushCount_.fetch_add(1U, std::memory_order_release);
            const std::lock_guard lock(reportMutex_);
            lastErrorMessage_ = error.what();
        } catch (...) {
            failedFlushCount_.fetch_add(1U, std::memory_order_release);
            const std::lock_guard lock(reportMutex_);
            lastErrorMessage_ = "Unknown exception during delta autosave flush";
        }
    }
}

void AsyncPlanetDeltaAutosaveWorker::runWorkerLoop() {
    struct WorkerExitGuard final {
        AsyncPlanetDeltaAutosaveWorker* worker = nullptr;

        ~WorkerExitGuard() noexcept {
            worker->workerExited_.store(true, std::memory_order_seq_cst);
            worker->flushWakeEpoch_.fetch_add(1U, std::memory_order_seq_cst);
            worker->flushWakeEpoch_.notify_all();
        }
    };

    const WorkerExitGuard exitGuard{this};
    concurrency::applyWorkloadQualityOfService(concurrency::WorkloadQualityOfServiceClass::BackgroundDeltaAutosave);
    const auto activeQuality = concurrency::queryCurrentThreadQualityOfService();
    const bool routedToEfficiency =
        !activeQuality.has_value() || *activeQuality == core::threading::ThreadQualityOfService::EfficiencyCore;
    workerRoutedToEfficiencyCore_.store(routedToEfficiency, std::memory_order_release);

    for (;;) {
        // Snapshot wakeSignal_ with seq_cst BEFORE polling commandQueue_ and stopRequested_ so ARM64 cannot reorder
        // sleep behind a concurrent producer push or shutdown signal (provably zero lost wakeups).
        const std::uint64_t wakeSnapshot = wakeSignal_.load(std::memory_order_seq_cst);
        bool processedAny = false;
        while (auto command = commandQueue_.tryPop()) {
            processedAny = true;
            if (stopRequested_.load(std::memory_order_acquire) &&
                !drainPendingOnStop_.load(std::memory_order_acquire)) {
                return;
            }
            try {
                executeCommand(*command);
            } catch (const std::exception& error) {
                {
                    const std::lock_guard lock(reportMutex_);
                    lastErrorMessage_ = error.what();
                }
                if (!std::holds_alternative<FlushOrCompactCommand>(*command)) {
                    failedFlushCount_.fetch_add(1U, std::memory_order_release);
                }
            } catch (...) {
                if (!std::holds_alternative<FlushOrCompactCommand>(*command)) {
                    failedFlushCount_.fetch_add(1U, std::memory_order_release);
                }
            }
            processedCommandCount_.fetch_add(1U, std::memory_order_release);
        }
        if (stopRequested_.load(std::memory_order_seq_cst)) {
            if (!drainPendingOnStop_.load(std::memory_order_acquire) || commandQueue_.empty()) {
                return;
            }
            continue;
        }
        if (processedAny) {
            continue;
        }
        wakeSignal_.wait(wakeSnapshot, std::memory_order_acquire);
    }
}

} // namespace derivean::engine::planetPersistence
