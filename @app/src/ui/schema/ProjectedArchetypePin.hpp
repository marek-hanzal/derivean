#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <cstddef>

namespace derivean::application::ui {

// Screen-space projected representative archetype pin on the orbital globe or 2:1 flat map.
struct ProjectedArchetypePin {
    std::size_t catalogIndex = 0U;
    engine::terrainArchetypes::ArchetypeIdentifier identifier =
        engine::terrainArchetypes::ArchetypeIdentifier::Fallback;
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    double normalizedHorizontal = 0.0;
    double normalizedVertical = 0.0;
};

} // namespace derivean::application::ui
