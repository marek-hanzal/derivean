#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/service/MultiProducerSingleConsumerRingBuffer.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/schema/AsyncDeltaAutosaveTelemetry.hpp"
#include "planet-persistence/schema/DirtyChunkDeltaAutosaveTypes.hpp"
#include "planet-persistence/service/PlanetDeltaAutosaveService.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <variant>

namespace derivean::engine::planetPersistence {

// Lock-free MPSC background worker that batches dirty surface chunk deltas, edit records, and player session updates
// and flushes `.drvdelta` sidecars strictly on Efficiency cores
// (`WorkloadQualityOfServiceClass::BackgroundDeltaAutosave`) without contending with Performance-core gameplay, Jolt
// physics, or rendering threads.
class alignas(concurrency::cacheLineAlignmentBytes) AsyncPlanetDeltaAutosaveWorker final {
  public:
    static constexpr std::size_t defaultCommandQueueCapacity = 256U;

    using FlushExecutor = std::function<std::expected<DirtyChunkDeltaAutosaveReport, std::string>(
        PlanetDeltaAutosaveService&, const std::filesystem::path&, FileDurabilityMode, bool)>;

    explicit AsyncPlanetDeltaAutosaveWorker(int compressionLevel = defaultArchiveCompressionLevel,
                                            std::shared_ptr<const ZstdDictionaryCodec> compressionDictionary = nullptr,
                                            std::size_t commandQueueCapacity = defaultCommandQueueCapacity,
                                            FlushExecutor flushExecutor = {});
    ~AsyncPlanetDeltaAutosaveWorker();

    AsyncPlanetDeltaAutosaveWorker(const AsyncPlanetDeltaAutosaveWorker&) = delete;
    AsyncPlanetDeltaAutosaveWorker& operator=(const AsyncPlanetDeltaAutosaveWorker&) = delete;
    AsyncPlanetDeltaAutosaveWorker(AsyncPlanetDeltaAutosaveWorker&&) = delete;
    AsyncPlanetDeltaAutosaveWorker& operator=(AsyncPlanetDeltaAutosaveWorker&&) = delete;

    [[nodiscard]] bool enqueueBindToArchiveCheckpoint(const std::array<std::uint8_t, 32>& planetIdentityHash,
                                                      std::uint64_t baseCheckpointStep,
                                                      std::uint64_t baseSnapshotRevision) noexcept;

    [[nodiscard]] bool enqueueDirtyChunkDelta(DirtySurfaceChunkDelta chunkDelta) noexcept;
    [[nodiscard]] bool enqueuePlayerSessionUpdate(PlayerSessionState sessionState) noexcept;

    // Non-blocking lock-free enqueue of an incremental flush or compaction request. Returns a positive monotonic flush
    // sequence token on success, or 0 if stopping or the bounded queue is momentarily full.
    [[nodiscard]] std::uint64_t requestFlush(
        std::filesystem::path deltaPath,
        FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered) noexcept;

    [[nodiscard]] std::uint64_t requestCompact(
        std::filesystem::path deltaPath,
        FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered) noexcept;

    // Blocks only when the caller explicitly requests a flush fence (for example during save/exit or tests).
    void waitForFlushCompletion(std::uint64_t flushSequence) const noexcept;

    // Stops the background Efficiency-core worker. When drainPendingBeforeExit is false, skips unexecuted queued work.
    void shutdown(bool drainPendingBeforeExit = true) noexcept;

    [[nodiscard]] AsyncDeltaAutosaveTelemetry telemetry() const noexcept;
    [[nodiscard]] std::optional<DirtyChunkDeltaAutosaveReport> lastCompletedReport() const;
    [[nodiscard]] std::string lastErrorMessage() const;

  private:
    struct BindCheckpointCommand {
        std::array<std::uint8_t, 32> planetIdentityHash{};
        std::uint64_t baseCheckpointStep = 0U;
        std::uint64_t baseSnapshotRevision = 0U;
    };

    struct FlushOrCompactCommand {
        std::filesystem::path deltaPath{};
        FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered;
        std::uint64_t flushSequence = 0U;
        bool compactAllRecords = false;
    };

    using CommandPayload =
        std::variant<BindCheckpointCommand, DirtySurfaceChunkDelta, PlayerSessionState, FlushOrCompactCommand>;

    [[nodiscard]] bool submitCommand(CommandPayload&& payload) noexcept;
    [[nodiscard]] std::uint64_t submitFlushOrCompact(std::filesystem::path deltaPath, FileDurabilityMode durabilityMode,
                                                     bool compactAllRecords) noexcept;
    void completeFlushSequence(std::uint64_t flushSequence) noexcept;
    void runWorkerLoop();
    void executeCommand(CommandPayload& payload);

    concurrency::MultiProducerSingleConsumerRingBuffer<CommandPayload> commandQueue_;

    // Producer-shared submission and wake state isolated on its own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> enqueuedCommandCount_{0U};
    std::atomic<std::uint64_t> droppedOverflowCommandCount_{0U};
    std::atomic<std::uint64_t> nextFlushSequence_{0U};
    std::atomic<std::uint64_t> wakeSignal_{0U};
    std::atomic<bool> stopRequested_{false};
    std::atomic<bool> drainPendingOnStop_{true};
    mutable std::mutex flushSubmitMutex_{};

    // Worker-owned completion and telemetry state isolated on its own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> processedCommandCount_{0U};
    std::atomic<std::uint64_t> completedFlushSequence_{0U};
    std::atomic<std::uint64_t> flushWakeEpoch_{0U};
    std::atomic<std::uint64_t> completedFlushCount_{0U};
    std::atomic<std::uint64_t> failedFlushCount_{0U};
    std::atomic<bool> workerRoutedToEfficiencyCore_{false};
    std::atomic<bool> workerExited_{false};

    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex reportMutex_{};
    std::optional<DirtyChunkDeltaAutosaveReport> lastCompletedReport_{};
    std::string lastErrorMessage_{};

    PlanetDeltaAutosaveService autosaveService_;
    FlushExecutor flushExecutor_{};
    std::jthread workerThread_;
};

} // namespace derivean::engine::planetPersistence
