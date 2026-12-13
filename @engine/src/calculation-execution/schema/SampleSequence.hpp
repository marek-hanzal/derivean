#pragma once
#include <cstdint>
#include <optional>
#include <type_traits>

namespace derivean::engine::execution {
// The remaining request is controller state. No part of it is published as material or time.
template <class View, class Factory> struct SampleSequence {
    View current;
    std::uint64_t remaining;
    Factory makeAttempt;
    std::optional<std::invoke_result_t<Factory&, const View&>> active{};
    bool failed = false;
};
} // namespace derivean::engine::execution
