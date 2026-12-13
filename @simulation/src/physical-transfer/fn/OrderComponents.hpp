#pragma once
#include "matter/schema/ComponentMass.hpp"
#include <algorithm>
#include <span>
#include <string>

namespace derivean::simulation::transfer {
// A stock or proposal has one mass per key. Compare the same canonical order at both sides
// of a boundary and during allocation. The caller owns the working sequence.
[[nodiscard]] inline std::string orderComponents(std::span<world::ComponentMass> components) {
    if (components.size() > 1) {
        if (!std::ranges::is_sorted(components, {}, &world::ComponentMass::component)) {
            std::ranges::sort(components, {}, &world::ComponentMass::component);
        }
        if (std::ranges::adjacent_find(components, {}, &world::ComponentMass::component) != components.end()) {
            return "duplicate component";
        }
    }
    return {};
}
} // namespace derivean::simulation::transfer
