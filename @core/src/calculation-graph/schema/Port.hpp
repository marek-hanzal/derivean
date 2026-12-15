#pragma once

#include "calculation-graph/schema/PlannedField.hpp"

namespace derivean::core::graph::detail {

template <typename QuantityType> struct Port {
    PlannedField<QuantityType> field{};
    PlannedField<QuantityType> stock{};
    bool invalidAccess = false;
};

} // namespace derivean::core::graph::detail
