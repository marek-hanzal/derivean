#pragma once
#include "refinement-flux/schema/FluxEnclosure.hpp"

namespace derivean::simulation::transfer::detail {
[[nodiscard]] inline FluxEnclosure scaleEnclosure(const FluxEnclosure& bounds,
                                                  const world::ExactMaterialFieldNumber& scale) {
    if (scale < 0) {
        return {scale * bounds.upper, scale * bounds.lower};
    }
    return {scale * bounds.lower, scale * bounds.upper};
}

[[nodiscard]] inline FluxEnclosure addEnclosures(const FluxEnclosure& first, const FluxEnclosure& second) {
    return {first.lower + second.lower, first.upper + second.upper};
}
} // namespace derivean::simulation::transfer::detail
