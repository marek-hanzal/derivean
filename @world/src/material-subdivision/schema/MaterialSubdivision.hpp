#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include <array>
#include <cstddef>
#include <span>

namespace derivean::world {
struct MaterialSubdivision {
    std::array<MaterialVolume, 4> extents{};
    std::size_t count{};

    [[nodiscard]] std::span<const MaterialVolume> children() const {
        return std::span(extents).first(count);
    }
};
} // namespace derivean::world
