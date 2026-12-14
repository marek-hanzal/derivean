#include "CheckPlanetStorage.hpp"
#include "calculation-samples/EventMatter.hpp"
#include "planet-run/TransferModel.hpp"
#include "planet-storage/service/StorageController.hpp"
#include <cstdio>

namespace derivean::engine::test {
namespace {
using namespace planetChecks;
using namespace planetStorage;
using TransferStatus = planetRun::RunStatus<TransferSnapshot>;
using TransferStorage = StorageController<TransferModel>;

class Directory final {
  public:
    Directory()
        : path(std::filesystem::temp_directory_path() /
               std::format("derivean-storage-{}", std::chrono::steady_clock::now().time_since_epoch().count())) {
        require(std::filesystem::create_directory(path), "could not create isolated storage test directory");
    }

    ~Directory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }

    Directory(const Directory&) = delete;
    Directory& operator=(const Directory&) = delete;

    const std::filesystem::path path;
};

// The in-memory fixture isolates the coordinator. Restart tests verify the actual archive fields.
struct Capture {
    Hold* encoding = nullptr;
    Hold* decoding = nullptr;
    TransferStatus saved;

    StorageCodec<TransferSnapshot> codec() {
        return {
            1,
            [this](const TransferStatus& status) -> std::expected<std::vector<std::byte>, std::string> {
                if (encoding) {
                    std::exchange(encoding, nullptr)->block();
                }
                saved = status;
                return std::vector{std::byte{45}};
            },
            [this](std::span<const std::byte> bytes,
                   std::uint64_t firstAvailableIdentity) -> std::expected<TransferStatus, std::string> {
                if (decoding) {
                    std::exchange(decoding, nullptr)->block();
                }
                if (bytes.size() != 1 || bytes.front() != std::byte{45} || !saved.snapshot) {
                    return std::unexpected("Incomplete transfer fixture");
                }
                const auto identity =
                    checked(planetRun::restoredRunIdentity(firstAvailableIdentity, saved.runIdentity));
                auto recovered = saved;
                recovered.origin = planetRun::describeRevision(*saved.snapshot);
                recovered.runIdentity = identity;
                recovered.snapshot = std::make_shared<const TransferSnapshot>(identity, saved.snapshot->sample);
                return recovered;
            },
        };
    }
};

auto finished(TransferStorage& storage, std::uint64_t number, OperationPhase expected = OperationPhase::succeeded) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds{10};
    for (;;) {
        storage.pump();
        auto status = storage.read();
        require(status.operation && status.operation->number == number, "lost storage operation number");
        if (status.operation->phase != OperationPhase::pending) {
            require(status.operation->phase == expected,
                    std::format("unexpected storage outcome for operation {}: {}", number, status.operation->error));
            return status;
        }
        require(std::chrono::steady_clock::now() < deadline, "storage operation did not settle");
        std::this_thread::sleep_for(std::chrono::milliseconds{1});
    }
}

void checkTransfer(const TransferStatus& status, std::uint64_t step) {
    require(status.snapshot && status.snapshot->runIdentity == status.runIdentity,
            "transfer snapshot has the wrong run identity");
    const auto& sample = *status.snapshot->sample;
    checkTime(sample.time, step, status.configuration.stepCount);
    require(sample.matter->fields->revision == step + 1, "transfer snapshot has the wrong revision");
    const auto energies = eventEnergies(sample.matter);
    compare(energies[0], 1000. - 10. * step, "source joules after storage operation");
    compare(energies[1], 100. + 10. * step, "recipient joules after storage operation");
    compare(sample.continuation.receivedJoules, 10. * step, "continued joules after storage operation");
}

void checkCapture(const std::filesystem::path& path, bool rejectThird) {
    Hold third;
    Hold encoding;
    Capture capture{.encoding = &encoding, .saved = {}};
    std::atomic<bool> corrupt{rejectThird};
    std::vector<TransferStore::View> history;
    TransferRun run{TransferModel{history, &third, nullptr, &corrupt}};
    TransferStorage storage{run, capture.codec()};
    require(!storage.savePlanet(path) && !storage.read().operation, "save before initialization must be refused");
    accept(run.start({.targetStep = 5}));
    third.wait();
    const auto second = run.read();
    checkTransfer(second, 2);
    const auto number = checked(storage.savePlanet(path));
    encoding.wait();
    const auto pending = storage.read();
    const auto repeatedSave = storage.savePlanet(path);
    const auto repeatedLoad = storage.loadPlanet(path);
    if (!rejectThird) {
        accept(run.pause());
    }
    third.proceed.release();
    const auto advanced = settled(run, rejectThird ? Phase::failed : Phase::paused);
    encoding.proceed.release();

    checkTransfer(advanced, rejectThird ? 2 : 3);
    const auto revision = planetRun::describeRevision(*second.snapshot);
    require(pending.operation && pending.operation->phase == OperationPhase::pending &&
                pending.operation->revision == revision && !pending.operation->byteCount,
            "save must report the accepted boundary while encoding is blocked");
    require(!repeatedSave && !repeatedLoad, "competing storage requests overlapped the accepted save");
    const auto written = finished(storage, number);
    require(written.operation->revision == revision && written.operation->byteCount == 1,
            "save completed for an unexpected boundary or byte count");
    require(capture.saved.snapshot == second.snapshot && capture.saved.targetStep == 2 &&
                capture.saved.configuration.targetStep == 2 && capture.saved.error.empty(),
            "worker captured a later snapshot or serialized the uncommitted destination");

    const auto opened = finished(storage, checked(storage.loadPlanet(path)));
    checkTransfer(opened.run, 2);
    require(opened.run.phase == Phase::paused && opened.run.targetStep == 2 && opened.run.origin == revision &&
                opened.operation->revision == revision && opened.run.runIdentity != second.runIdentity,
            "load did not pause a new run at the saved boundary");
    require(!run.resume(), "loaded world inherited the discarded pending target");
    corrupt.store(false);
    accept(run.advance(1));
    checkTransfer(settled(run), 3);
}

void checkReplacement(const std::filesystem::path& path, bool restart) {
    Hold third;
    Hold decoding;
    Capture capture{.saved = {}};
    std::vector<TransferStore::View> history;
    TransferRun run{TransferModel{history, &third}};
    TransferStorage storage{run, capture.codec()};
    accept(run.start({.targetStep = 2}));
    const auto original = settled(run);
    finished(storage, checked(storage.savePlanet(path)));
    capture.decoding = &decoding;
    accept(run.advance(1));
    third.wait();
    const auto number = checked(storage.loadPlanet(path));
    decoding.wait();
    if (restart) {
        accept(run.start({.seed = 43}));
    }
    decoding.proceed.release();
    const auto opened = finished(storage, number, restart ? OperationPhase::failed : OperationPhase::succeeded);
    third.proceed.release();

    if (restart) {
        require(opened.operation->error.contains("different planet"), "stale load did not explain replacement");
        const auto replacement = settled(run);
        checkTransfer(replacement, 0);
        require(replacement.configuration.seed == 43 && !replacement.origin, "stale load displaced the new run");
        accept(run.advance(1));
        checkTransfer(settled(run), 1);
    } else {
        checkTransfer(opened.run, 2);
        require(opened.run.phase == Phase::paused && opened.run.runIdentity != original.runIdentity &&
                    opened.run.origin == planetRun::describeRevision(*original.snapshot),
                "loading did not replace the active world before its old step returned");
        accept(run.advance(1));
        const auto later = settled(run);
        checkTransfer(later, 3);
        require(later.runIdentity == opened.run.runIdentity && later.origin == opened.run.origin && history.size() == 5,
                "late completion of the third step affected the loaded run");
    }
}

void checkFailureAndFreshIdentity(const Directory& directory) {
    Capture capture{.saved = {}};
    const auto path = directory.path / "fresh.planet";
    {
        std::vector<TransferStore::View> history;
        TransferRun run{TransferModel{history}};
        TransferStorage storage{run, capture.codec()};
        accept(run.start({}));
        const auto first = settled(run);
        const auto missing = finished(storage, checked(storage.loadPlanet(path)), OperationPhase::failed);
        require(missing.run.snapshot == first.snapshot && !missing.operation->error.empty(),
                "missing archive displaced the current snapshot");
        accept(run.advance(1));
        const auto next = settled(run);
        auto invalidDestination = directory.path / "existing-directory";
        require(std::filesystem::create_directory(invalidDestination), "missing test directory");
        const auto failed = finished(storage, checked(storage.savePlanet(invalidDestination)), OperationPhase::failed);
        require(failed.run.snapshot == next.snapshot && !failed.operation->error.empty(),
                "failed replacement displaced the current snapshot");
        // Shut down immediately after acceptance. The fresh controller must find this save on disk.
        static_cast<void>(checked(storage.savePlanet(path)));
    }
    std::vector<TransferStore::View> history;
    TransferRun run{TransferModel{history}};
    const auto commandThread = std::this_thread::get_id();
    auto resolve = [commandThread](const std::filesystem::path& slot,
                                   bool saving) -> std::expected<std::filesystem::path, std::string> {
        if (saving || std::this_thread::get_id() == commandThread) {
            return std::unexpected("Load slot must be resolved on the storage worker");
        }
        return slot;
    };
    TransferStorage storage{run, capture.codec(), resolve};
    const auto opened = finished(storage, checked(storage.loadPlanet(path))).run;
    checkTransfer(opened, 1);
    require(opened.origin && opened.origin->runIdentity == 1 && opened.runIdentity == 2,
            "empty controller reused the archived run's numeric identity");
    accept(run.advance(1));
    checkTransfer(settled(run), 2);
}
} // namespace

bool checkPlanetStorage() try {
    Directory directory;
    for (bool variant : {false, true}) {
        checkCapture(directory.path / "capture.planet", variant);
        checkReplacement(directory.path / "replace.planet", variant);
    }
    checkFailureAndFreshIdentity(directory);
    std::puts("S09a | committed capture, exclusive storage, load replacement, failure recovery, shutdown save and "
              "fresh identity PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09a storage failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
