#pragma once

#include <cstddef>
#include <optional>
#include <vector>

namespace derivean::world {

// Ordinals refer to one root range. Several ordinals here explicitly share the same space.
struct MaterialFill {
    std::vector<std::size_t> ordinals;
    std::optional<std::size_t> poreHost{};
    auto operator<=>(const MaterialFill&) const = default;
};

} // namespace derivean::world
