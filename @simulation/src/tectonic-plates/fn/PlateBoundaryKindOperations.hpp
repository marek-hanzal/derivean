#pragma once

#include "tectonic-plates/schema/PlateBoundaryKind.hpp"

#include <string_view>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] constexpr std::string_view plateBoundaryKindName(PlateBoundaryKind kind) noexcept {
    switch (kind) {
    case PlateBoundaryKind::Interior:
        return "interior";
    case PlateBoundaryKind::Divergent:
        return "divergent";
    case PlateBoundaryKind::Convergent:
        return "convergent";
    case PlateBoundaryKind::Transform:
        return "transform";
    case PlateBoundaryKind::Stationary:
        return "stationary";
    }
    return "interior";
}

} // namespace derivean::simulation::tectonicPlates
