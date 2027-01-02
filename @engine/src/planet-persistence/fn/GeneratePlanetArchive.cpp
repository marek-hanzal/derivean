#include "planet-persistence/fn/GeneratePlanetArchive.hpp"

#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/service/PlanetArchiveWriter.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstdio>
#include <limits>

namespace derivean::engine::planetPersistence {

std::expected<PlanetGenerationReport, std::string> generatePlanetArchive(const PlanetGenerationRequest& request,
                                                                         std::stop_token cancellation) {
    if (auto validConfiguration = planetRun::checkConfiguration(request.configuration); !validConfiguration) {
        return std::unexpected(std::move(validConfiguration.error()));
    }
    if (request.outputArchivePath.empty()) {
        return std::unexpected("Planet archive output path is required");
    }

    const auto startClock = std::chrono::steady_clock::now();
    const auto qualityOfService = planetRun::detail::selectDeepTimeWorkerQualityOfService();
    core::threading::applyCurrentThreadQualityOfService(qualityOfService);

    const std::size_t workerCount = request.workerThreadCount > 0U
                                        ? request.workerThreadCount
                                        : planetRun::detail::computeDeepTimeWorkerThreadCount();
    core::WorkQueue workQueue{workerCount, qualityOfService};

    struct ScopedSimulationScratchReleaser {
        core::WorkQueue* queue = nullptr;

        ~ScopedSimulationScratchReleaser() noexcept {
            try {
                simulation::scratchMemory::releaseSimulationScratchMemory(queue);
            } catch (...) {
                return;
            }
        }
    };

    const ScopedSimulationScratchReleaser scratchReleaser{&workQueue};

    auto initialized = planetRun::PlanetModel::initialize(request.configuration, 1U, cancellation, workQueue);
    if (!initialized) {
        return std::unexpected(std::move(initialized.error()));
    }

    PlanetArchiveWriter writer;
    if (auto opened = writer.open(request.outputArchivePath, request.configuration, request.checkpointIntervalMegayears,
                                  request.compressionLevel, nullptr, request.enableArchiveDictionary);
        !opened) {
        return std::unexpected(std::move(opened.error()));
    }

    std::shared_ptr<const planetRun::Snapshot> currentSnapshot = std::move(*initialized);
    const std::uint64_t targetStep = request.configuration.targetStep;
    std::uint64_t lastSavedStep = std::numeric_limits<std::uint64_t>::max();
    if (request.checkpointIntervalMegayears > 0U || targetStep == 0U ||
        currentSnapshot->sample->time.step >= targetStep) {
        auto initialEntry = writer.appendSnapshot(*currentSnapshot, &workQueue);
        if (!initialEntry) {
            return std::unexpected(std::move(initialEntry.error()));
        }
        lastSavedStep = currentSnapshot->sample->time.step;
        if (request.printProgress) {
            std::printf("[generate-planet] checkpoint step=%llu age=%.2f Myr compressed=%.2f MB (%.2fx)\n",
                        static_cast<unsigned long long>(initialEntry->step), initialEntry->ageYears * 1.0e-6,
                        static_cast<double>(initialEntry->compressedSizeBytes) / (1024.0 * 1024.0),
                        static_cast<double>(initialEntry->uncompressedSizeBytes) /
                            static_cast<double>(initialEntry->compressedSizeBytes));
            std::fflush(stdout);
        }
    }

    while (currentSnapshot->sample->time.step < targetStep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Planet archive generation cancelled");
        }
        const std::uint64_t previousStep = currentSnapshot->sample->time.step;
        const auto prepared = simulation::time::prepareDeepTimeSample(currentSnapshot->sample->time);
        if (!prepared) {
            return std::unexpected("Failed to prepare next Deep Time interval during generation");
        }
        auto advanced = planetRun::PlanetModel::advance(*currentSnapshot, *prepared, workQueue, cancellation);
        if (!advanced) {
            return std::unexpected(std::move(advanced.error()));
        }
        currentSnapshot = std::move(*advanced);
        const std::uint64_t committedStep = currentSnapshot->sample->time.step;

        const bool capturePeriodic = shouldCaptureDeepTimeCheckpoint(
            previousStep, committedStep, request.configuration.stepCount, request.checkpointIntervalMegayears);
        const bool isTargetBoundary = committedStep >= targetStep;
        if ((capturePeriodic || isTargetBoundary) && committedStep != lastSavedStep) {
            auto entry = writer.appendSnapshot(*currentSnapshot, &workQueue);
            if (!entry) {
                return std::unexpected(std::move(entry.error()));
            }
            lastSavedStep = committedStep;
            if (request.printProgress) {
                const double elapsedSeconds =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - startClock).count();
                std::printf(
                    "[generate-planet] checkpoint step=%llu/%llu age=%.2f Myr compressed=%.2f MB (%.2fx) "
                    "elapsed=%.1fs\n",
                    static_cast<unsigned long long>(entry->step), static_cast<unsigned long long>(targetStep),
                    entry->ageYears * 1.0e-6, static_cast<double>(entry->compressedSizeBytes) / (1024.0 * 1024.0),
                    static_cast<double>(entry->uncompressedSizeBytes) / static_cast<double>(entry->compressedSizeBytes),
                    elapsedSeconds);
                std::fflush(stdout);
            }
        }
    }

    auto finalized = writer.finalize();
    if (!finalized) {
        return std::unexpected(std::move(finalized.error()));
    }
    const double totalDurationSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - startClock).count();
    return PlanetGenerationReport{
        .archiveSummary = std::move(*finalized),
        .generationDurationSeconds = totalDurationSeconds,
    };
}

} // namespace derivean::engine::planetPersistence
