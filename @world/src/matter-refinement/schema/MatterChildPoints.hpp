#pragma once
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::world {
struct MatterChildPoints {
    std::array<std::uint32_t, 4> points{};
    std::uint32_t count{};

    [[nodiscard]] std::size_t size() const {
        return count;
    }

    [[nodiscard]] const std::uint32_t* begin() const {
        return points.data();
    }

    [[nodiscard]] const std::uint32_t* end() const {
        return begin() + count;
    }

    [[nodiscard]] std::uint32_t operator[](std::size_t index) const {
        return points[index];
    }

    bool operator==(const MatterChildPoints&) const = default;
};
} // namespace derivean::world
