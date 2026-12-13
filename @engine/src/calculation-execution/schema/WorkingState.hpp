#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include <vector>

namespace derivean::engine::execution {
template <typename Continuation> struct WorkingState {
    std::vector<world::MaterialPointInput> points;
    Continuation continuation;
};
} // namespace derivean::engine::execution
