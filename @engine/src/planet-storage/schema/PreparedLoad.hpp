#pragma once
#include "planet-run/schema/RunStatus.hpp"
#include <cstddef>
#include <stop_token>

namespace derivean::engine::planetStorage {
template <class State> struct PreparedLoad {
    std::uint64_t replacedIdentity;
    std::size_t byteCount;
    planetRun::RunStatus<State> status;
    planetRun::Revision origin;
    std::stop_source replacement;
    bool processed = false;
};
} // namespace derivean::engine::planetStorage
