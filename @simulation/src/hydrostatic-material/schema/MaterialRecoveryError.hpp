#pragma once
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <cstddef>
#include <optional>

namespace derivean::simulation::hydrostatic {
struct MaterialRecoveryError {
    // A malformed set of columns or a storage failure has no point.
    std::optional<std::size_t> point;
    thermodynamics::ThermodynamicError materialError;
};
} // namespace derivean::simulation::hydrostatic
