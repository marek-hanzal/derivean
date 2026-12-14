#pragma once
#include "planet-run/schema/RunStatus.hpp"
#include "planet-storage/schema/Operation.hpp"

namespace derivean::engine::planetStorage {
template <class State> struct StorageStatus {
    planetRun::RunStatus<State> run;
    std::optional<Operation> operation;
};
} // namespace derivean::engine::planetStorage
