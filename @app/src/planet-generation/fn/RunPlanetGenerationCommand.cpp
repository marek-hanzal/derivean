#include "planet-generation/fn/RunPlanetGenerationCommand.hpp"

#include "planet-generation/fn/ParsePlanetGenerationArguments.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/GeneratePlanetArchive.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdio>
#include <exception>

namespace derivean::application::planetGeneration {
namespace {

using namespace derivean::engine::planetPersistence;

[[nodiscard]] bool verifyArchiveCheckpointLoad(const char* loadPhaseLabel, const std::filesystem::path& archivePath,
                                               std::optional<std::uint64_t> verifyCheckpointStep,
                                               core::WorkQueue& workQueue) {
    auto loadedCheckpoint = loadPlanetCheckpoint(archivePath, verifyCheckpointStep, &workQueue);
    if (!loadedCheckpoint) {
        std::fprintf(stderr, "[generate-planet] %s verification load failed: %s\n", loadPhaseLabel,
                     loadedCheckpoint.error().c_str());
        return false;
    }
    std::printf("  Verified %s load: step=%llu total=%.2f ms (inspect=%.2f read+crc=%.2f zstd=%.2f "
                "deserialize=%.2f grid=%.2f validate=%.2f)\n",
                loadPhaseLabel, static_cast<unsigned long long>(loadedCheckpoint->entry.step),
                loadedCheckpoint->loadDurationMilliseconds, loadedCheckpoint->timings.inspectMilliseconds,
                loadedCheckpoint->timings.readAndChecksumMilliseconds, loadedCheckpoint->timings.decompressMilliseconds,
                loadedCheckpoint->timings.deserializeMilliseconds, loadedCheckpoint->timings.gridAcquireMilliseconds,
                loadedCheckpoint->timings.validateMilliseconds);
    return true;
}

[[nodiscard]] int runInspectArchiveCommand(const std::filesystem::path& archivePath,
                                           std::optional<std::uint64_t> verifyCheckpointStep, bool benchmarkLoad) {
    auto summary = inspectPlanetArchive(archivePath);
    if (!summary) {
        std::fprintf(stderr, "[generate-planet] Inspection failed: %s\n", summary.error().c_str());
        return 1;
    }
    const auto& header = summary->header;
    std::printf("Archive: %s\n", summary->archivePath.string().c_str());
    std::printf("  File size: %.2f MB (%llu bytes)\n",
                static_cast<double>(summary->totalFileSizeBytes) / (1024.0 * 1024.0),
                static_cast<unsigned long long>(summary->totalFileSizeBytes));
    std::printf("  Format version: %u | Simulation version: %u | Initialization version: %u\n", header.formatVersion,
                header.simulationVersion, header.initializationVersion);
    std::printf("  Seed: %llu | Refinements: L%u | Step count: %llu | Checkpoint interval: %llu Myr\n",
                static_cast<unsigned long long>(header.seed), header.surfaceRefinements,
                static_cast<unsigned long long>(header.stepCount),
                static_cast<unsigned long long>(header.checkpointIntervalMegayears));
    std::printf("  Planet identity SHA-256: %s\n", formatSha256Hexadecimal(header.planetIdentityHash).c_str());
    std::printf("  Checkpoints (%zu):\n", summary->checkpoints.size());
    for (const auto& entry : summary->checkpoints) {
        const double compressedMegabytes = static_cast<double>(entry.compressedSizeBytes) / (1024.0 * 1024.0);
        const double uncompressedMegabytes = static_cast<double>(entry.uncompressedSizeBytes) / (1024.0 * 1024.0);
        const double compressionRatio =
            entry.compressedSizeBytes > 0U ? (uncompressedMegabytes / compressedMegabytes) : 0.0;
        const bool isFinalCheckpoint = (entry.entryFlags & checkpointEntryFlagFinalState) != 0U;
        std::printf("    step=%6llu | age=%8.2f Myr | rev=%5llu | offset=%10llu | compressed=%6.2f MB | "
                    "uncompressed=%6.2f MB | ratio=%5.2fx%s\n",
                    static_cast<unsigned long long>(entry.step), entry.ageYears * 1.0e-6,
                    static_cast<unsigned long long>(entry.revision),
                    static_cast<unsigned long long>(entry.compressedOffsetBytes), compressedMegabytes,
                    uncompressedMegabytes, compressionRatio, isFinalCheckpoint ? " [FINAL]" : "");
    }

    if (benchmarkLoad) {
        core::WorkQueue workQueue{engine::planetRun::detail::computeDeepTimeWorkerThreadCount(),
                                  engine::planetRun::detail::selectDeepTimeWorkerQualityOfService()};
        if (!verifyArchiveCheckpointLoad("cold", archivePath, verifyCheckpointStep, workQueue) ||
            !verifyArchiveCheckpointLoad("warm", archivePath, verifyCheckpointStep, workQueue)) {
            return 1;
        }
    }
    return 0;
}

} // namespace

int runPlanetGenerationCommand(std::span<const std::string_view> arguments) {
    try {
        auto parsed = parsePlanetGenerationArguments(arguments);
        if (!parsed) {
            std::fprintf(stderr, "[generate-planet] %s\n", parsed.error().c_str());
            printPlanetGenerationUsage(stderr);
            return 1;
        }
        if (parsed->showHelp) {
            printPlanetGenerationUsage(stdout);
            return 0;
        }
        if (parsed->inspectArchivePath.has_value()) {
            return runInspectArchiveCommand(*parsed->inspectArchivePath, parsed->verifyCheckpointStep,
                                            parsed->benchmarkLoad);
        }
        if (parsed->generationRequest.outputArchivePath.empty()) {
            std::fprintf(stderr, "[generate-planet] Specify --out <file.drvplanet> or --inspect <file.drvplanet>\n");
            printPlanetGenerationUsage(stderr);
            return 1;
        }

        auto generated = generatePlanetArchive(parsed->generationRequest);
        if (!generated) {
            std::fprintf(stderr, "[generate-planet] Generation failed: %s\n", generated.error().c_str());
            return 1;
        }
        const auto& summary = generated->archiveSummary;
        std::printf("[generate-planet] Done: %s | checkpoints=%zu | total=%.2f MB | identity=%s | elapsed=%.2fs\n",
                    summary.archivePath.string().c_str(), summary.checkpoints.size(),
                    static_cast<double>(summary.totalFileSizeBytes) / (1024.0 * 1024.0),
                    formatSha256Hexadecimal(summary.header.planetIdentityHash).c_str(),
                    generated->generationDurationSeconds);
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "[generate-planet] Fatal error: %s\n", error.what());
        return 1;
    }
}

} // namespace derivean::application::planetGeneration
