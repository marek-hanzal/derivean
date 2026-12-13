#pragma once

#include "magma-map/fn/MagmaAppearance.hpp"

#include <cstdint>
#include <span>

namespace derivean::application::ui {

// Select the same trace as the renderer even if several markers share the opening cell.
[[nodiscard]] inline const simulation::planet::MagmaPath* selectMagmaPath(
    std::span<const simulation::planet::MagmaPath> paths, std::uint32_t cellIndex) noexcept {
    const simulation::planet::MagmaPath* selected = nullptr;
    for (const auto& path : paths) {
        if (path.cellIndex == cellIndex && (!selected || render::world::preferMagmaPath(path, *selected))) {
            selected = &path;
        }
    }
    return selected;
}

} // namespace derivean::application::ui
