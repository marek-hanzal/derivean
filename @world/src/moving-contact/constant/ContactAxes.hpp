#pragma once
#include "moving-contact/schema/ContactAxis.hpp"
#include <array>

namespace derivean::world::moving {
inline constexpr auto contactAxes = [] {
    std::array<ContactAxis, 44> result{};
    std::size_t next = 0;
    for (std::size_t offset : {0, 4}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto origin = offset + corner;
            result[next++] = {{origin, offset + (corner + 1) % 4}, {origin, offset + (corner + 2) % 4}};
        }
    }
    constexpr Edge edges[]{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    for (auto first : edges) {
        for (auto second : edges) {
            result[next++] = {first, {second[0] + 4, second[1] + 4}};
        }
    }
    return result;
}();
} // namespace derivean::world::moving
