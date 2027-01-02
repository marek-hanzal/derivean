// Cohesive planet-persistence engine test suite (516 lines): verifies parallel CRC-32 parity, archive round-trip and
// corruption rejection, bitwise continuation parity, separate player-session immutability, and L6 load latency (<50
// ms).
#include "planet-persistence/PlanetPersistenceTests.hpp"

#include "planet-persistence/MappedDeltaAutosaveTests.hpp"
#include "planet-persistence/PlanetSnapshotBitwiseCompare.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/fn/GeneratePlanetArchive.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/fn/SerializePlanetArchiveHeader.hpp"
#include "planet-persistence/fn/SerializePlayerSession.hpp"
#include "planet-persistence/service/DeepTimeCheckpointRecorder.hpp"
#include "planet-persistence/service/PlanetArchiveWriter.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <limits>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace planetPersistence;

struct ScopedTemporaryDirectory final {
    std::filesystem::path path;

    explicit ScopedTemporaryDirectory(const char* suffix) {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        path = std::filesystem::temp_directory_path() /
               std::format("derivean_persistence_test_{}_{}", suffix, static_cast<long long>(stamp));
        std::filesystem::create_directories(path);
    }

    ~ScopedTemporaryDirectory() {
        std::error_code removeError;
        std::filesystem::remove_all(path, removeError);
    }
};

[[nodiscard]] bool waitForPausedStep(planetRun::PlanetRun& run, std::uint64_t expectedStep) {
    for (int attempt = 0; attempt < 2000; ++attempt) {
        const auto status = run.read();
        if (status.phase == planetRun::Phase::failed) {
            std::fprintf(stderr, "[planet-persistence-test] PlanetRun failed: %s\n", status.error.c_str());
            return false;
        }
        if (status.phase == planetRun::Phase::paused && status.snapshot &&
            status.snapshot->sample->time.step == expectedStep) {
            return true;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] bool verifyParallelCrc32Parity(core::WorkQueue& workQueue) {
    for (const std::size_t length : {std::size_t{0U}, std::size_t{17U}, std::size_t{4096U},
                                     std::size_t{512U * 1024U + 37U}, std::size_t{2U * 1024U * 1024U + 113U}}) {
        std::vector<std::uint8_t> bytes(length);
        for (std::size_t index = 0U; index < length; ++index) {
            bytes[index] = static_cast<std::uint8_t>((index * 131U + 17U) & 0xFFU);
        }
        const std::uint64_t serial = computeArchiveChecksum(bytes, nullptr);
        const std::uint64_t parallel = computeArchiveChecksum(bytes, &workQueue);
        if (serial != parallel) {
            std::fprintf(stderr, "[planet-persistence-test] CRC-32 1T/NT mismatch for length=%zu (%llu vs %llu)\n",
                         length, static_cast<unsigned long long>(serial), static_cast<unsigned long long>(parallel));
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyRoundTripRandomSeekAndRejection(const std::filesystem::path& directory,
                                                         core::WorkQueue& workQueue) {
    PlanetGenerationRequest request{};
    request.configuration.seed = 42U;
    request.configuration.surfaceRefinements = 3U;
    request.configuration.stepCount = 4568U;
    request.configuration.targetStep = 6U;
    request.checkpointIntervalMegayears = 2U;
    request.outputArchivePath = directory / "seed42_l3.drvplanet";

    auto generated = generatePlanetArchive(request);
    if (!generated) {
        std::fprintf(stderr, "[planet-persistence-test] L3 generation failed: %s\n", generated.error().c_str());
        return false;
    }
    const auto& summary = generated->archiveSummary;
    if (summary.checkpoints.size() != 4U || summary.checkpoints[0].step != 0U || summary.checkpoints[1].step != 2U ||
        summary.checkpoints[2].step != 4U || summary.checkpoints[3].step != 6U) {
        std::fprintf(stderr, "[planet-persistence-test] Unexpected checkpoint steps (count=%zu).\n",
                     summary.checkpoints.size());
        return false;
    }

    // O(1) random seek out of order: step 4, step 0, default final (step 6).
    for (const std::optional<std::uint64_t> queryStep :
         {std::optional<std::uint64_t>{4U}, std::optional<std::uint64_t>{0U}, std::optional<std::uint64_t>{}}) {
        auto loaded = loadPlanetCheckpoint(request.outputArchivePath, queryStep, &workQueue);
        if (!loaded) {
            std::fprintf(stderr, "[planet-persistence-test] Random-seek load failed: %s\n", loaded.error().c_str());
            return false;
        }
        const std::uint64_t expectedStep = queryStep.value_or(6U);
        if (loaded->entry.step != expectedStep || loaded->snapshot->sample->time.step != expectedStep) {
            std::fprintf(stderr, "[planet-persistence-test] Loaded wrong checkpoint step.\n");
            return false;
        }
    }
    if (loadPlanetCheckpoint(request.outputArchivePath, 3U, &workQueue).has_value()) {
        std::fprintf(stderr, "[planet-persistence-test] Expected rejection for missing checkpoint step 3.\n");
        return false;
    }

    // Clean rejection of bad magic, mismatched format/simulation/initialization versions, corruption, and truncation.
    auto originalBytes = readEntireFileBounded(request.outputArchivePath, maximumUncompressedCheckpointByteSize);
    if (!originalBytes) {
        return false;
    }
    auto expectRejectedMutation = [&](const char* label, auto&& mutate) -> bool {
        auto mutated = *originalBytes;
        mutate(mutated);
        const std::filesystem::path badPath = directory / std::format("bad_{}.drvplanet", label);
        if (!writeFileAtomically(badPath, mutated)) {
            return false;
        }
        if (loadPlanetCheckpoint(badPath, std::nullopt, &workQueue).has_value()) {
            std::fprintf(stderr, "[planet-persistence-test] Failed to reject mutated archive '%s'.\n", label);
            return false;
        }
        return true;
    };

    if (!expectRejectedMutation("magic", [](std::vector<std::uint8_t>& bytes) {
            bytes[0] ^= 0xFFU;
        })) {
        return false;
    }
    if (!expectRejectedMutation("format_version", [&](std::vector<std::uint8_t>& bytes) {
            PlanetArchiveHeader header = summary.header;
            header.formatVersion += 1U;
            const auto encoded = encodePlanetArchiveHeader(header);
            std::memcpy(bytes.data(), encoded.data(), encoded.size());
        })) {
        return false;
    }
    if (!expectRejectedMutation("simulation_version", [&](std::vector<std::uint8_t>& bytes) {
            PlanetArchiveHeader header = summary.header;
            header.simulationVersion += 1U;
            const auto encoded = encodePlanetArchiveHeader(header);
            std::memcpy(bytes.data(), encoded.data(), encoded.size());
        })) {
        return false;
    }
    if (!expectRejectedMutation("initialization_version", [&](std::vector<std::uint8_t>& bytes) {
            PlanetArchiveHeader header = summary.header;
            header.initializationVersion += 1U;
            const auto encoded = encodePlanetArchiveHeader(header);
            std::memcpy(bytes.data(), encoded.data(), encoded.size());
        })) {
        return false;
    }
    if (!expectRejectedMutation("corrupt_payload", [&](std::vector<std::uint8_t>& bytes) {
            const std::size_t targetOffset =
                static_cast<std::size_t>(summary.checkpoints.back().compressedOffsetBytes) + 16U;
            bytes[targetOffset] ^= 0x5AU;
        })) {
        return false;
    }
    if (!expectRejectedMutation("truncated", [](std::vector<std::uint8_t>& bytes) {
            bytes.resize(bytes.size() / 2U);
        })) {
        return false;
    }
    if (!expectRejectedMutation("index_offset_wraparound", [&](std::vector<std::uint8_t>& bytes) {
            const std::uint64_t expectedFooterOffset =
                static_cast<std::uint64_t>(bytes.size()) - planetArchiveFooterByteSize;
            const std::uint32_t forgedCheckpointCount =
                static_cast<std::uint32_t>(expectedFooterOffset / planetArchiveCheckpointIndexEntryByteSize) + 2U;
            const std::uint64_t forgedIndexByteSize =
                static_cast<std::uint64_t>(forgedCheckpointCount) * planetArchiveCheckpointIndexEntryByteSize;
            const std::uint64_t wrappingOffset =
                (std::numeric_limits<std::uint64_t>::max() - (forgedIndexByteSize - expectedFooterOffset)) + 1U;
            PlanetArchiveHeader header = summary.header;
            header.checkpointCount = forgedCheckpointCount;
            header.checkpointIndexOffsetBytes = wrappingOffset;
            const auto encodedHeader = encodePlanetArchiveHeader(header);
            std::memcpy(bytes.data(), encodedHeader.data(), encodedHeader.size());

            auto decodedFooter = decodeAndValidatePlanetArchiveFooter(
                std::span<const std::uint8_t>(bytes).last(planetArchiveFooterByteSize));
            if (decodedFooter) {
                decodedFooter->checkpointCount = forgedCheckpointCount;
                decodedFooter->checkpointIndexOffsetBytes = wrappingOffset;
                const auto encodedFooter = encodePlanetArchiveFooter(*decodedFooter);
                std::memcpy(bytes.data() + expectedFooterOffset, encodedFooter.data(), encodedFooter.size());
            }
        })) {
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyBitwiseContinuationParity(const std::filesystem::path& directory, core::WorkQueue& workQueue) {
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 6U;

    auto initial = planetRun::PlanetModel::initialize(configuration, 1U, {}, workQueue);
    if (!initial) {
        return false;
    }
    std::shared_ptr<const planetRun::Snapshot> uninterrupted = *initial;
    std::shared_ptr<const planetRun::Snapshot> checkpointAtStep3;

    for (std::uint64_t step = 0U; step < 6U; ++step) {
        const auto prepared = simulation::time::prepareDeepTimeSample(uninterrupted->sample->time);
        if (!prepared) {
            return false;
        }
        auto next = planetRun::PlanetModel::advance(*uninterrupted, *prepared, workQueue);
        if (!next) {
            return false;
        }
        uninterrupted = std::move(*next);
        if (step + 1U == 3U) {
            checkpointAtStep3 = uninterrupted;
        }
    }

    const std::filesystem::path archivePath = directory / "parity_step3.drvplanet";
    PlanetArchiveWriter writer;
    if (!writer.open(archivePath, configuration, 250U) || !writer.appendSnapshot(*checkpointAtStep3, &workQueue) ||
        !writer.finalize()) {
        return false;
    }

    auto loadedAtStep3 = loadPlanetCheckpoint(archivePath, 3U, &workQueue);
    if (!loadedAtStep3) {
        std::fprintf(stderr, "[planet-persistence-test] Failed loading parity checkpoint: %s\n",
                     loadedAtStep3.error().c_str());
        return false;
    }
    if (!areSnapshotsBitwiseEqual(*checkpointAtStep3, *loadedAtStep3->snapshot)) {
        std::fprintf(stderr, "[planet-persistence-test] Step 3 snapshot differed immediately after load.\n");
        return false;
    }

    // 1. Direct PlanetModel continuation from loaded checkpoint 3 -> 6.
    std::shared_ptr<const planetRun::Snapshot> continued = loadedAtStep3->snapshot;
    for (std::uint64_t step = 3U; step < 6U; ++step) {
        const auto prepared = simulation::time::prepareDeepTimeSample(continued->sample->time);
        if (!prepared) {
            return false;
        }
        auto next = planetRun::PlanetModel::advance(*continued, *prepared, workQueue);
        if (!next) {
            return false;
        }
        continued = std::move(*next);
    }
    if (!areSnapshotsBitwiseEqual(*uninterrupted, *continued)) {
        std::fprintf(stderr, "[planet-persistence-test] Direct 3->6 continuation diverged from uninterrupted 0->6.\n");
        return false;
    }

    // 2. Live RunController::restore continuation from loaded checkpoint 3 -> 6.
    planetRun::PlanetRun restoredRun;
    if (!restoredRun.restore(loadedAtStep3->configuration, loadedAtStep3->snapshot, 3U) ||
        !restoredRun.runTo(planetRun::StepInput{6U}) || !waitForPausedStep(restoredRun, 6U)) {
        std::fprintf(stderr, "[planet-persistence-test] RunController::restore continuation failed.\n");
        return false;
    }
    const auto restoredStatus = restoredRun.read();
    if (!restoredStatus.snapshot || !areSnapshotsBitwiseEqual(*uninterrupted, *restoredStatus.snapshot)) {
        std::fprintf(stderr,
                     "[planet-persistence-test] RunController restored 3->6 diverged from uninterrupted 0->6.\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySeparatePlayerSessionAndArchiveImmutability(const std::filesystem::path& directory,
                                                                     core::WorkQueue& workQueue) {
    const std::filesystem::path archivePath = directory / "immutable_planet.drvplanet";
    PlanetGenerationRequest request{};
    request.configuration.seed = 7U;
    request.configuration.surfaceRefinements = 2U;
    request.configuration.stepCount = 100U;
    request.configuration.targetStep = 0U;
    request.outputArchivePath = archivePath;
    auto generated = generatePlanetArchive(request);
    if (!generated) {
        return false;
    }

    auto archiveBytesBefore = readEntireFileBounded(archivePath, maximumUncompressedCheckpointByteSize);
    if (!archiveBytesBefore) {
        return false;
    }
    const auto shaBefore = computeSha256Digest(*archiveBytesBefore);

    PlayerSessionState session{};
    session.planetIdentityHash = generated->archiveSummary.header.planetIdentityHash;
    session.checkpointStep = 0U;
    session.snapshotRevision = 1U;
    session.orbitalView = planetView::setViewSphericalAngles(planetView::View{}, 1.15, -0.35);
    session.orbitalView.zoom = 4.25;
    session.orbitalView.flatMap = true;
    session.orbitalView.layer = planetView::Layer::elevation;
    session.orbitalView.selection = planetView::Selection{
        .positionMeters = core::Vector3Double{6.37e6, 1.0e5, -2.0e5},
        .surfaceDirectionUnit = core::Vector3Double{0.999, 0.015, -0.031},
        .columnIndex = 42U,
        .depthMeters = 125.0,
        .followsSurfaceDepth = true,
    };
    session.inspectorVisible = true;
    session.surfaceActive = true;
    session.surfaceExplorer.yawRadians = 1.23;
    session.surfaceExplorer.pitchRadians = -0.22;
    session.surfaceExplorer.altitudeMeters = 42.5;
    session.surfaceExplorer.flying = true;
    session.surfaceExplorer.terrainChartYawOffsetRadians = 0.77;
    session.surfaceCruiseMetersPerSecond = 64.0;
    session.surfaceLocalElapsedSeconds = 185.25;
    session.surfaceLiveTimePlaying = false;
    session.surfaceDayNightTimeScalePreset = static_cast<std::uint32_t>(liveSurfaceTime::DayNightTimeScalePreset::Fast);
    session.surfaceFlashlightMode = 2U;
    session.liveSurfaceEditDeltas.push_back(SurfaceEditDeltaRecord{
        .editSequenceIdentifier = 1U,
        .kind = SurfaceEditDeltaKind::Excavate,
        .exactTimeWholeSeconds = 12345,
        .exactTimeFractionalNumerator = 1U,
        .exactTimeFractionalDenominator = 4U,
        .surfaceDirection = core::Vector3Double{0.0, 1.0, 0.0},
        .radialElevationMeters = 420.0,
        .influenceRadiusMeters = 3.5,
        .materialMassKilograms = 1500.0,
        .specificInternalEnergyJoulesPerKilogram = 3.0e5,
        .materialConstituentIdentifier = 2U,
        .auxiliaryParameters = {1.0, 2.0, 3.0, 4.0},
    });

    const std::filesystem::path sessionPath = directory / "immutable_planet.drvsession";
    if (auto saved = savePlayerSession(sessionPath, session); !saved) {
        std::fprintf(stderr, "[planet-persistence-test] Failed saving player session: %s\n", saved.error().c_str());
        return false;
    }
    auto loadedSession = loadPlayerSession(sessionPath, session.planetIdentityHash);
    if (!loadedSession) {
        std::fprintf(stderr, "[planet-persistence-test] Failed loading player session: %s\n",
                     loadedSession.error().c_str());
        return false;
    }
    if (loadedSession->planetIdentityHash != session.planetIdentityHash ||
        !(loadedSession->orbitalView == session.orbitalView) ||
        loadedSession->inspectorVisible != session.inspectorVisible ||
        loadedSession->surfaceActive != session.surfaceActive ||
        loadedSession->surfaceExplorer.yawRadians != session.surfaceExplorer.yawRadians ||
        loadedSession->surfaceExplorer.terrainChartYawOffsetRadians !=
            session.surfaceExplorer.terrainChartYawOffsetRadians ||
        loadedSession->surfaceDayNightTimeScalePreset != session.surfaceDayNightTimeScalePreset ||
        loadedSession->liveSurfaceEditDeltas != session.liveSurfaceEditDeltas) {
        std::fprintf(stderr, "[planet-persistence-test] PlayerSessionState round-trip mismatch.\n");
        return false;
    }

    auto wrongHash = session.planetIdentityHash;
    wrongHash[0] ^= 0x01U;
    if (loadPlayerSession(sessionPath, wrongHash).has_value()) {
        std::fprintf(stderr, "[planet-persistence-test] Failed to reject mismatched planetIdentityHash session.\n");
        return false;
    }

    auto expectRejectedSession = [&](const char* label, auto&& mutateSession) -> bool {
        PlayerSessionState badSession = session;
        mutateSession(badSession);
        const std::filesystem::path badSessionPath = directory / std::format("bad_session_{}.drvsession", label);
        if (!savePlayerSession(badSessionPath, badSession)) {
            return false;
        }
        if (loadPlayerSession(badSessionPath, badSession.planetIdentityHash).has_value()) {
            std::fprintf(stderr, "[planet-persistence-test] Failed to reject malformed player session '%s'.\n", label);
            return false;
        }
        return true;
    };
    if (!expectRejectedSession("bad_layer_enum",
                               [](PlayerSessionState& target) {
                                   target.orbitalView.layer = static_cast<planetView::Layer>(99U);
                               }) ||
        !expectRejectedSession("bad_vector_overlay_enum",
                               [](PlayerSessionState& target) {
                                   target.orbitalView.vectorOverlay = static_cast<planetView::VectorOverlayMode>(99U);
                               }) ||
        !expectRejectedSession("nan_zoom",
                               [](PlayerSessionState& target) {
                                   target.orbitalView.zoom = std::numeric_limits<double>::quiet_NaN();
                               }) ||
        !expectRejectedSession("negative_altitude",
                               [](PlayerSessionState& target) {
                                   target.surfaceExplorer.altitudeMeters = -10.0;
                               }) ||
        !expectRejectedSession("degenerate_basis",
                               [](PlayerSessionState& target) {
                                   target.surfaceExplorer.up = glm::dvec3{0.0, 0.0, 0.0};
                               }) ||
        !expectRejectedSession("excessive_cruise_speed", [](PlayerSessionState& target) {
            target.surfaceCruiseMetersPerSecond = 5000.0;
        })) {
        return false;
    }

    auto archiveBytesAfter = readEntireFileBounded(archivePath, maximumUncompressedCheckpointByteSize);
    if (!archiveBytesAfter || archiveBytesAfter->size() != archiveBytesBefore->size() ||
        computeSha256Digest(*archiveBytesAfter) != shaBefore) {
        std::fprintf(stderr, "[planet-persistence-test] Immutable .drvplanet archive changed after session save.\n");
        return false;
    }
    static_cast<void>(workQueue);
    return true;
}

[[nodiscard]] bool verifyFullLevel6LoadLatencyBenchmark(const std::filesystem::path& directory,
                                                        core::WorkQueue& workQueue) {
    const std::filesystem::path archivePath = directory / "benchmark_l6.drvplanet";
    PlanetGenerationRequest request{};
    request.configuration.seed = 42U;
    request.configuration.surfaceRefinements = 6U;
    request.configuration.stepCount = 4568U;
    request.configuration.targetStep = 1U;
    request.checkpointIntervalMegayears = 1U;
    request.outputArchivePath = archivePath;

    auto generated = generatePlanetArchive(request);
    if (!generated) {
        std::fprintf(stderr, "[planet-persistence-test] L6 benchmark generation failed: %s\n",
                     generated.error().c_str());
        return false;
    }

    // Load both step 0 and step 1 (40,962 columns) and verify < 50 ms load latency.
    auto loadedStep1 = loadPlanetCheckpoint(archivePath, 1U, &workQueue);
    if (!loadedStep1) {
        std::fprintf(stderr, "[planet-persistence-test] L6 step 1 load failed: %s\n", loadedStep1.error().c_str());
        return false;
    }
    auto loadedStep0 = loadPlanetCheckpoint(archivePath, 0U, &workQueue);
    if (!loadedStep0) {
        std::fprintf(stderr, "[planet-persistence-test] L6 step 0 load failed: %s\n", loadedStep0.error().c_str());
        return false;
    }

    const double step1CompressedMegabytes =
        static_cast<double>(loadedStep1->entry.compressedSizeBytes) / (1024.0 * 1024.0);
    const double step0CompressedMegabytes =
        static_cast<double>(loadedStep0->entry.compressedSizeBytes) / (1024.0 * 1024.0);
    std::printf("[planet-persistence-benchmark] L6 (40,962 cols) | step0=%.2f MB load=%.2f ms | "
                "step1=%.2f MB load=%.2f ms (read+crc=%.2f zstd=%.2f deserialize=%.2f validate=%.2f)\n",
                step0CompressedMegabytes, loadedStep0->loadDurationMilliseconds, step1CompressedMegabytes,
                loadedStep1->loadDurationMilliseconds, loadedStep1->timings.readAndChecksumMilliseconds,
                loadedStep1->timings.decompressMilliseconds, loadedStep1->timings.deserializeMilliseconds,
                loadedStep1->timings.validateMilliseconds);

    if (loadedStep1->snapshot->columns()->columnCount() != 40962U || loadedStep0->loadDurationMilliseconds >= 50.0 ||
        loadedStep1->loadDurationMilliseconds >= 50.0) {
        std::fprintf(
            stderr, "[planet-persistence-test] L6 load latency exceeded 50 ms budget (step0=%.2f ms, step1=%.2f ms).\n",
            loadedStep0->loadDurationMilliseconds, loadedStep1->loadDurationMilliseconds);
        return false;
    }
    return true;
}

} // namespace

bool checkPlanetPersistence() {
    ScopedTemporaryDirectory temporary("suite");
    core::WorkQueue workQueue{planetRun::detail::computeDeepTimeWorkerThreadCount(),
                              planetRun::detail::selectDeepTimeWorkerQualityOfService()};

    const bool crcParity = verifyParallelCrc32Parity(workQueue);
    const bool roundTripAndRejection = verifyRoundTripRandomSeekAndRejection(temporary.path, workQueue);
    const bool bitwiseContinuation = verifyBitwiseContinuationParity(temporary.path, workQueue);
    const bool playerSessionAndImmutability =
        verifySeparatePlayerSessionAndArchiveImmutability(temporary.path, workQueue);
    const bool level6Latency = verifyFullLevel6LoadLatencyBenchmark(temporary.path, workQueue);
    const bool mappedAndDeltaAutosave = checkMappedAndDeltaAutosave();

    std::printf("Planet persistence | crcParity=%s roundTrip=%s bitwiseContinuation=%s playerSession=%s "
                "l6Latency=%s mappedDeltaAutosave=%s\n",
                crcParity ? "PASS" : "FAIL", roundTripAndRejection ? "PASS" : "FAIL",
                bitwiseContinuation ? "PASS" : "FAIL", playerSessionAndImmutability ? "PASS" : "FAIL",
                level6Latency ? "PASS" : "FAIL", mappedAndDeltaAutosave ? "PASS" : "FAIL");
    return crcParity && roundTripAndRejection && bitwiseContinuation && playerSessionAndImmutability && level6Latency &&
           mappedAndDeltaAutosave;
}

} // namespace derivean::engine::test
