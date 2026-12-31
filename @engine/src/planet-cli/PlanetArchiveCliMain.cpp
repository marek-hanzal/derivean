#include "planet-cli/ParsePlanetCliArguments.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/GeneratePlanetArchive.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdio>
#include <exception>

namespace {

using namespace derivean::engine::planetCli;
using namespace derivean::engine::planetPersistence;

[[nodiscard]] int runInspectCommand(const std::filesystem::path& archivePath, std::optional<std::uint64_t> verifyStep,
                                    bool benchmarkLoad) {
    auto summary = inspectPlanetArchive(archivePath);
    if (!summary) {
        std::fprintf(stderr, "[planet-cli] Inspection failed: %s\n", summary.error().c_str());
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
        const double ratio = entry.compressedSizeBytes > 0U ? (uncompressedMegabytes / compressedMegabytes) : 0.0;
        const bool isFinal = (entry.entryFlags & checkpointEntryFlagFinalState) != 0U;
        std::printf("    step=%6llu | age=%8.2f Myr | rev=%5llu | offset=%10llu | compressed=%6.2f MB | "
                    "uncompressed=%6.2f MB | ratio=%5.2fx%s\n",
                    static_cast<unsigned long long>(entry.step), entry.ageYears * 1.0e-6,
                    static_cast<unsigned long long>(entry.revision),
                    static_cast<unsigned long long>(entry.compressedOffsetBytes), compressedMegabytes,
                    uncompressedMegabytes, ratio, isFinal ? " [FINAL]" : "");
    }

    if (benchmarkLoad) {
        derivean::core::WorkQueue workQueue{
            derivean::engine::planetRun::detail::computeDeepTimeWorkerThreadCount(),
            derivean::engine::planetRun::detail::selectDeepTimeWorkerQualityOfService()};
        auto coldLoaded = loadPlanetCheckpoint(archivePath, verifyStep, &workQueue);
        if (!coldLoaded) {
            std::fprintf(stderr, "[planet-cli] Verification load failed: %s\n", coldLoaded.error().c_str());
            return 1;
        }
        std::printf("  Verified cold load: step=%llu total=%.2f ms (inspect=%.2f read+crc=%.2f zstd=%.2f "
                    "deserialize=%.2f grid=%.2f validate=%.2f)\n",
                    static_cast<unsigned long long>(coldLoaded->entry.step), coldLoaded->loadDurationMilliseconds,
                    coldLoaded->timings.inspectMilliseconds, coldLoaded->timings.readAndChecksumMilliseconds,
                    coldLoaded->timings.decompressMilliseconds, coldLoaded->timings.deserializeMilliseconds,
                    coldLoaded->timings.gridAcquireMilliseconds, coldLoaded->timings.validateMilliseconds);
        auto warmLoaded = loadPlanetCheckpoint(archivePath, verifyStep, &workQueue);
        if (!warmLoaded) {
            std::fprintf(stderr, "[planet-cli] Warm verification load failed: %s\n", warmLoaded.error().c_str());
            return 1;
        }
        std::printf("  Verified warm load: step=%llu total=%.2f ms (inspect=%.2f read+crc=%.2f zstd=%.2f "
                    "deserialize=%.2f grid=%.2f validate=%.2f)\n",
                    static_cast<unsigned long long>(warmLoaded->entry.step), warmLoaded->loadDurationMilliseconds,
                    warmLoaded->timings.inspectMilliseconds, warmLoaded->timings.readAndChecksumMilliseconds,
                    warmLoaded->timings.decompressMilliseconds, warmLoaded->timings.deserializeMilliseconds,
                    warmLoaded->timings.gridAcquireMilliseconds, warmLoaded->timings.validateMilliseconds);
    }
    return 0;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    try {
        auto parsed = parsePlanetCliArguments(argumentCount, argumentValues);
        if (!parsed) {
            std::fprintf(stderr, "[planet-cli] %s\n", parsed.error().c_str());
            printPlanetCliUsage();
            return 1;
        }
        if (parsed->showHelp) {
            printPlanetCliUsage();
            return 0;
        }
        if (parsed->inspectArchivePath.has_value()) {
            return runInspectCommand(*parsed->inspectArchivePath, parsed->verifyCheckpointStep, parsed->benchmarkLoad);
        }
        if (parsed->generationRequest.outputArchivePath.empty()) {
            std::fprintf(stderr, "[planet-cli] Specify --out <file.drvplanet> or --inspect <file.drvplanet>\n");
            printPlanetCliUsage();
            return 1;
        }

        auto generated = generatePlanetArchive(parsed->generationRequest);
        if (!generated) {
            std::fprintf(stderr, "[planet-cli] Generation failed: %s\n", generated.error().c_str());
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
        std::fprintf(stderr, "[planet-cli] Fatal error: %s\n", error.what());
        return 1;
    }
}
