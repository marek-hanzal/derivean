#pragma once
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-storage/fn/PrepareLoad.hpp"
#include "planet-storage/service/StorageController.hpp"

namespace derivean::engine::planetStorage {
template <class Model>
StorageController<Model>::StorageController(planetRun::RunController<Model>& run, StorageCodec<State> codec)
    : run(run), codec(std::move(codec)), worker([this] {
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

    StorageRequest<State> accepted{};
    Operation next{operation ? operation->number + 1 : 1, kind, OperationPhase::pending, {}, {}};
    if (kind == OperationKind::save) {
        // Check availability without touching the slot and capture the boundary only after reserving it.
        if (!run.read().snapshot) {
            return std::unexpected("No committed planet to save");
        }
        auto reservation = planetFile::reservePlanetFile(path);
        if (!reservation) {
            return std::unexpected(std::move(reservation.error()));
        }
        auto base = run.read();
        if (!base.snapshot) {
            return std::unexpected("No committed planet to save");
        }
        next.revision = planetRun::describeRevision(*base.snapshot);
        const auto step = next.revision->time.step;
        base.configuration.targetStep = step;
        accepted.saved.emplace(
            std::move(*reservation),
            planetRun::RunStatus<State>{
                base.runIdentity, base.configuration, step, planetRun::Phase::paused, {}, std::move(base.snapshot)});
    } else {
        accepted.path = std::move(path);
        accepted.runIdentity = run.readIdentity();
        if (accepted.runIdentity == maximum) {
            return std::unexpected("Planet run identity exhausted");
        }
    }
    request.emplace(std::move(accepted));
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
            if (!accepted.saved) {
                load(accepted);
                continue;
            }
            // The writer releases the slot before any observer can see completion.
            auto written = save(accepted.saved->status, std::move(accepted.saved->reservation));
            if (!written) {
                fail(std::move(written.error()));
                continue;
            }
            const std::lock_guard completionLock(mutex);
            operation->byteCount = *written;
            operation->phase = OperationPhase::succeeded;
        } catch (const std::exception& failure) {
            fail(failure.what());
        } catch (...) {
            fail("Unknown planet storage failure");
        }
    }
}

template <class Model>
std::expected<std::size_t, std::string> StorageController<Model>::save(const planetRun::RunStatus<State>& status,
                                                                       planetFile::PlanetFileReservation reservation) {
    auto encoded = codec.encode(status);
    if (!encoded) {
        return std::unexpected(std::move(encoded.error()));
    }
    if (encoded->size() > codec.maximumBytes) {
        return std::unexpected("Planet archive exceeds the storage size limit");
    }
    auto written = planetFile::writePlanetFileAtomically(std::move(reservation), *encoded);
    if (!written) {
        return std::unexpected(std::move(written.error()));
    }
    return encoded->size();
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
