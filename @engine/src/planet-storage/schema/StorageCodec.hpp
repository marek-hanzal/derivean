#pragma once
#include "planet-run/schema/RunStatus.hpp"
#include <cstddef>
#include <expected>
#include <functional>
#include <span>
#include <vector>

namespace derivean::engine::planetStorage {
template <class State> struct StorageCodec {
    std::size_t maximumBytes;
    std::function<std::expected<std::vector<std::byte>, std::string>(const planetRun::RunStatus<State>&)> encode;
    std::function<std::expected<planetRun::RunStatus<State>, std::string>(std::span<const std::byte>, std::uint64_t)>
        decode;
};
} // namespace derivean::engine::planetStorage
