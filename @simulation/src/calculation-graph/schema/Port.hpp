#pragma once
#include "calculation-graph/schema/PlannedField.hpp"

namespace derivean::simulation::graph::detail {
struct Port {
    PlannedField field{};
    PlannedField stock{};
    bool invalidAccess = false;
};
} // namespace derivean::simulation::graph::detail
