#pragma once

#include "calculation-graph/schema/Diagnostic.hpp"

namespace derivean::core::graph::detail {

template <typename Storage> struct Compilation {
    Storage plan{};
    Diagnostic error{};
};

} // namespace derivean::core::graph::detail
