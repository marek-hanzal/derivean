#pragma once
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-storage/fn/PrepareLoad.hpp"
#include "planet-storage/service/StorageController.hpp"

namespace derivean::engine::planetStorage {
template <class Model>
StorageController<Model>::StorageController(planetRun::RunController<Model>& run, StorageCodec<State> codec,
                                            PathResolver resolvePath)
    : run(run), codec(std::move(codec)), resolvePath(std::move(resolvePath)), worker([this] {
          work();
      }) {
}

template <class Model> StorageController<Model>::~StorageController() {
    {
        const std::lock_guard lock(mutex);
        closing = true;
    }
    changed.notify_one();
    // The last member joins before the pending operation and codec can be destroyed.
}

template <class Model> auto StorageController<Model>::savePlanet(std::filesystem::path path) -> Receipt {
    return requestOperation(std::move(path), OperationKind::save);
}

template <class Model> auto StorageController<Model>::loadPlanet(std::filesystem::path path) -> Receipt {
    return requestOperation(std::move(path), OperationKind::load);
}

template <class Model>
auto StorageController<Model>::requestOperation(std::filesystem::path path, OperationKind kind) -> Receipt {
    const std::lock_guard lock(mutex);
    if (operation && operation->phase == OperationPhase::pending) {
        return std::unexpected("A planet storage operation is already in progress");
    }
    constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
    if (operation && operation->number == maximum) {
        return std::unexpected("Planet storage operation number exhausted");
    }

    StorageRequest<State> accepted{std::move(path), 0, {}};
    Operation next{operation ? operation->number + 1 : 1, kind, OperationPhase::pending, {}, {}};
    if (kind == OperationKind::save) {
        auto base = run.read();
        if (!base.snapshot) {
            return std::unexpected("No committed planet to save");
        }
        accepted.runIdentity = base.runIdentity;
        next.revision = planetRun::describeRevision(*base.snapshot);
        const auto step = next.revision->time.step;
        base.configuration.targetStep = step;
        accepted.saved = planetRun::RunStatus<State>{
            base.runIdentity, base.configuration, step, planetRun::Phase::paused, {}, std::move(base.snapshot)};
    } else {
        accepted.runIdentity = run.readIdentity();
        if (accepted.runIdentity == maximum) {
            return std::unexpected("Planet run identity exhausted");
        }
    }
    request = std::move(accepted);
    operation = std::move(next);
    changed.notify_one();
    return operation->number;
}

template <class Model> auto StorageController<Model>::read() const -> StorageStatus<State> {
    const std::lock_guard lock(mutex);
    return {run.read(), operation};
}

template <class Model> void StorageController<Model>::pump() {
    const std::lock_guard lock(mutex);
    if (!prepared || prepared->processed) {
        return;
    }
    // A successful installation leaves the superseded status for the worker to retire.
    if (auto result = run.installRestored(prepared->replacedIdentity, prepared->status, prepared->replacement)) {
        operation->revision = std::move(prepared->origin);
        operation->byteCount = prepared->byteCount;
        operation->phase = OperationPhase::succeeded;
    } else {
        operation->error = std::move(result.error());
        operation->phase = OperationPhase::failed;
    }
    prepared->processed = true;
    changed.notify_one();
}

template <class Model> void StorageController<Model>::work() {
    for (;;) {
        std::unique_lock lock(mutex);
        changed.wait(lock, [this] {
            return closing || request.has_value();
        });
        if (closing && (!request || !request->saved)) {
            return;
        }
        auto accepted = std::move(*request);
        request.reset();
        lock.unlock();
        try {
            if (resolvePath) {
                auto resolved = resolvePath(accepted.path, accepted.saved.has_value());
                if (!resolved) {
                    fail(std::move(resolved.error()));
                    continue;
                }
                accepted.path = std::move(*resolved);
            }
            if (accepted.saved) {
                save(accepted);
            } else {
                load(accepted);
            }
        } catch (const std::exception& failure) {
            fail(failure.what());
        } catch (...) {
            fail("Unknown planet storage failure");
        }
    }
}

template <class Model> void StorageController<Model>::save(const StorageRequest<State>& accepted) {
    const auto encoded = codec.encode(*accepted.saved);
    if (!encoded) {
        return fail(encoded.error());
    }
    if (encoded->size() > codec.maximumBytes) {
        return fail("Planet archive exceeds the storage size limit");
    }
    auto written = planetFile::writePlanetFileAtomically(accepted.path, *encoded);
    if (!written) {
        return fail(std::move(written.error()));
    }
    const std::lock_guard lock(mutex);
    operation->byteCount = encoded->size();
    operation->phase = OperationPhase::succeeded;
}

template <class Model> void StorageController<Model>::load(const StorageRequest<State>& accepted) {
    auto result = prepareLoad(codec, accepted);
    if (!result) {
        return fail(std::move(result.error()));
    }
    std::unique_lock lock(mutex);
    prepared.emplace(std::move(*result));
    changed.wait(lock, [this] {
        return closing || prepared->processed;
    });
    *result = std::move(*prepared);
    prepared.reset();
    lock.unlock();
    // A shutdown may discard an unpublished load. A published load cancels the superseded calculation.
    result->replacement.request_stop();
}

template <class Model> void StorageController<Model>::fail(std::string error) {
    const std::lock_guard lock(mutex);
    operation->error = std::move(error);
    operation->phase = OperationPhase::failed;
}
} // namespace derivean::engine::planetStorage
