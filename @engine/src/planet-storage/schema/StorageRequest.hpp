#pragma once
#include "planet-run/schema/RunStatus.hpp"
#include <filesystem>

namespace derivean::engine::planetStorage {
template <class State> struct StorageRequest {
    std::filesystem::path path;
    std::uint64_t runIdentity;
    std::optional<planetRun::RunStatus<State>> saved;
};
} // namespace derivean::engine::planetStorage
