#pragma once
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-storage/fn/ValidateRestoredRun.hpp"
#include "planet-storage/schema/PreparedLoad.hpp"
#include "planet-storage/schema/StorageCodec.hpp"
#include "planet-storage/schema/StorageRequest.hpp"

namespace derivean::engine::planetStorage {
template <class State>
[[nodiscard]] std::expected<PreparedLoad<State>, std::string> prepareLoad(const StorageCodec<State>& codec,
                                                                          const StorageRequest<State>& accepted) {
    auto encoded = planetFile::readPlanetFile(accepted.path, codec.maximumBytes);
    if (!encoded) {
        return std::unexpected(std::move(encoded.error()));
    }
    const auto firstAvailableIdentity = accepted.runIdentity + 1;
    auto restored = codec.decode(*encoded, firstAvailableIdentity);
    if (!restored) {
        return std::unexpected(std::move(restored.error()));
    }
    if (auto valid = validateRestoredRun(*restored, firstAvailableIdentity); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    restored->phase = planetRun::Phase::paused;
    restored->error.clear();
    restored->targetStep = restored->snapshot->sample->time.step;
    restored->configuration.targetStep = restored->targetStep;
    auto origin = *restored->origin;
    return PreparedLoad<State>{accepted.runIdentity, encoded->size(), std::move(*restored), std::move(origin), {}};
}
} // namespace derivean::engine::planetStorage
