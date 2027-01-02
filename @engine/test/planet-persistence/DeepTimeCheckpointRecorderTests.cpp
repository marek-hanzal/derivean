#include "planet-persistence/PlanetPersistenceTests.hpp"

#include "planet-persistence/PlanetSnapshotBitwiseCompare.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/GeneratePlanetArchive.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/service/DeepTimeCheckpointRecorder.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <format>
#include <memory>

namespace derivean::engine::test::detail {
namespace {

using namespace planetPersistence;

struct ScopedRecorderTestDirectory final {
    std::filesystem::path path;

    explicit ScopedRecorderTestDirectory(const char* suffix) {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        path = std::filesystem::temp_directory_path() /
               std::format("derivean_recorder_dictionary_test_{}_{}", suffix, static_cast<long long>(stamp));
        std::filesystem::create_directories(path);
    }

    ~ScopedRecorderTestDirectory() {
        std::error_code removeError;
        std::filesystem::remove_all(path, removeError);
    }
};

[[nodiscard]] std::expected<std::shared_ptr<const planetRun::Snapshot>, std::string> advanceSnapshotOneDeepTimeStep(
    const planetRun::Snapshot& previousSnapshot, core::WorkQueue& workQueue) {
    const auto prepared = simulation::time::prepareDeepTimeSample(previousSnapshot.sample->time);
    if (!prepared) {
        return std::unexpected("Failed to prepare Deep Time sample step");
    }
    return planetRun::PlanetModel::advance(previousSnapshot, *prepared, workQueue);
}

} // namespace

bool checkDeepTimeCheckpointRecorderDictionaryWorkflow() {
    ScopedRecorderTestDirectory temporary("workflow");
    core::WorkQueue workQueue{planetRun::detail::computeDeepTimeWorkerThreadCount(),
                              planetRun::detail::selectDeepTimeWorkerQualityOfService()};

    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4U;

    auto initialSnapshot = planetRun::PlanetModel::initialize(configuration, 1U, {}, workQueue);
    if (!initialSnapshot) {
        std::fprintf(stderr, "[recorder-dictionary-test] L4 initialization failed: %s\n",
                     initialSnapshot.error().c_str());
        return false;
    }

    const std::shared_ptr<const planetRun::Snapshot>& stepZeroSnapshot = *initialSnapshot;
    auto stepOne = advanceSnapshotOneDeepTimeStep(*stepZeroSnapshot, workQueue);
    if (!stepOne) {
        return false;
    }
    auto stepTwo = advanceSnapshotOneDeepTimeStep(**stepOne, workQueue);
    if (!stepTwo) {
        return false;
    }

    // 1. Fresh gameplay run: recorder trains and caches an archive Zstandard dictionary and embeds it on save.
    DeepTimeCheckpointRecorder recorder(2U);
    recorder.resetForFreshRun(101U, 2U);
    recorder.onSnapshotCommitted(101U, configuration, stepZeroSnapshot, *stepOne, &workQueue);
    recorder.onSnapshotCommitted(101U, configuration, *stepOne, *stepTwo, &workQueue);

    const std::filesystem::path firstArchivePath = temporary.path / "gameplay_first_save.drvplanet";
    auto firstSummary =
        recorder.writeArchiveWithCurrentSnapshot(firstArchivePath, configuration, **stepTwo, &workQueue);
    if (!firstSummary || firstSummary->header.dictionarySizeBytes == 0U ||
        (firstSummary->header.headerFlags & archiveHeaderFlagHasEmbeddedDictionary) == 0U) {
        std::fprintf(stderr, "[recorder-dictionary-test] Fresh gameplay save did not embed Zstandard dictionary\n");
        return false;
    }
    auto loadedStepTwo = loadPlanetCheckpoint(firstArchivePath, 2U, &workQueue);
    if (!loadedStepTwo || !loadedStepTwo->timings.usedArchiveDictionary ||
        !areSnapshotsBitwiseEqual(**stepTwo, *loadedStepTwo->snapshot)) {
        std::fprintf(stderr, "[recorder-dictionary-test] Fresh gameplay dictionary checkpoint round-trip failed\n");
        return false;
    }

    // 2. Loaded archive continuation: resetForLoadedArchive retains the embedded dictionary across subsequent
    // onSnapshotCommitted captures and saves with the exact same dictionary checksum.
    recorder.resetForLoadedArchive(202U, firstArchivePath, loadedStepTwo->header, loadedStepTwo->entry);
    auto stepThree = advanceSnapshotOneDeepTimeStep(*loadedStepTwo->snapshot, workQueue);
    if (!stepThree) {
        return false;
    }
    auto stepFour = advanceSnapshotOneDeepTimeStep(**stepThree, workQueue);
    if (!stepFour) {
        return false;
    }
    recorder.onSnapshotCommitted(202U, configuration, loadedStepTwo->snapshot, *stepThree, &workQueue);
    recorder.onSnapshotCommitted(202U, configuration, *stepThree, *stepFour, &workQueue);

    const std::filesystem::path secondArchivePath = temporary.path / "gameplay_continued_save.drvplanet";
    auto secondSummary =
        recorder.writeArchiveWithCurrentSnapshot(secondArchivePath, configuration, **stepFour, &workQueue);
    if (!secondSummary || secondSummary->header.dictionarySizeBytes == 0U ||
        secondSummary->header.dictionaryChecksum != firstSummary->header.dictionaryChecksum ||
        secondSummary->checkpoints.size() != 3U) {
        std::fprintf(stderr,
                     "[recorder-dictionary-test] Loaded archive dictionary was not retained on continuation save\n");
        return false;
    }
    auto loadedStepFour = loadPlanetCheckpoint(secondArchivePath, 4U, &workQueue);
    auto reloadedStepZero = loadPlanetCheckpoint(secondArchivePath, 0U, &workQueue);
    if (!loadedStepFour || !loadedStepFour->timings.usedArchiveDictionary || !reloadedStepZero ||
        !reloadedStepZero->timings.usedArchiveDictionary ||
        !areSnapshotsBitwiseEqual(**stepFour, *loadedStepFour->snapshot) ||
        !areSnapshotsBitwiseEqual(*stepZeroSnapshot, *reloadedStepZero->snapshot)) {
        std::fprintf(stderr, "[recorder-dictionary-test] Continued dictionary archive bitwise parity failed\n");
        return false;
    }

    // 3. Direct first gameplay save without prior onSnapshotCommitted captures still auto-trains the dictionary.
    DeepTimeCheckpointRecorder directRecorder(2U);
    directRecorder.resetForFreshRun(303U, 2U);
    const std::filesystem::path directArchivePath = temporary.path / "gameplay_direct_save.drvplanet";
    auto directSummary =
        directRecorder.writeArchiveWithCurrentSnapshot(directArchivePath, configuration, **stepTwo, &workQueue);
    auto loadedDirect = loadPlanetCheckpoint(directArchivePath, 2U, &workQueue);
    if (!directSummary || directSummary->header.dictionarySizeBytes == 0U || !loadedDirect ||
        !loadedDirect->timings.usedArchiveDictionary || !areSnapshotsBitwiseEqual(**stepTwo, *loadedDirect->snapshot)) {
        std::fprintf(stderr, "[recorder-dictionary-test] Direct first save did not auto-train Zstandard dictionary\n");
        return false;
    }

    // 4. Backward compatibility: loading an existing archive WITHOUT a dictionary and saving a continuation round-trips
    // both legacy raw checkpoints and newly captured checkpoints cleanly.
    const std::filesystem::path rawSourceArchivePath = temporary.path / "legacy_raw_source.drvplanet";
    PlanetGenerationRequest rawRequest{};
    rawRequest.configuration = configuration;
    rawRequest.configuration.targetStep = 2U;
    rawRequest.checkpointIntervalMegayears = 2U;
    rawRequest.outputArchivePath = rawSourceArchivePath;
    rawRequest.enableArchiveDictionary = false;
    auto rawGenerated = generatePlanetArchive(rawRequest);
    if (!rawGenerated || rawGenerated->archiveSummary.header.dictionarySizeBytes != 0U) {
        return false;
    }
    auto loadedRawStepTwo = loadPlanetCheckpoint(rawSourceArchivePath, 2U, &workQueue);
    if (!loadedRawStepTwo || loadedRawStepTwo->timings.usedArchiveDictionary) {
        return false;
    }

    DeepTimeCheckpointRecorder legacyRecorder(2U);
    legacyRecorder.resetForLoadedArchive(404U, rawSourceArchivePath, loadedRawStepTwo->header, loadedRawStepTwo->entry);
    const std::filesystem::path continuedFromRawPath = temporary.path / "continued_from_raw.drvplanet";
    auto continuedFromRawSummary =
        legacyRecorder.writeArchiveWithCurrentSnapshot(continuedFromRawPath, configuration, **stepFour, &workQueue);
    if (!continuedFromRawSummary || continuedFromRawSummary->checkpoints.size() != 3U) {
        std::fprintf(stderr, "[recorder-dictionary-test] Legacy raw archive continuation save failed\n");
        return false;
    }
    auto legacyLoadedZero = loadPlanetCheckpoint(continuedFromRawPath, 0U, &workQueue);
    auto legacyLoadedFour = loadPlanetCheckpoint(continuedFromRawPath, 4U, &workQueue);
    if (!legacyLoadedZero || legacyLoadedZero->timings.usedArchiveDictionary || !legacyLoadedFour ||
        !areSnapshotsBitwiseEqual(*stepZeroSnapshot, *legacyLoadedZero->snapshot) ||
        !areSnapshotsBitwiseEqual(**stepFour, *legacyLoadedFour->snapshot)) {
        std::fprintf(stderr, "[recorder-dictionary-test] Mixed legacy raw + new dictionary checkpoint reload failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
