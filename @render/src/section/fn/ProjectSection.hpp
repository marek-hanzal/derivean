#pragma once

#include "matter-section/schema/SectionReading.hpp"
#include <SDL3/SDL_render.h>
#include <expected>
#include <span>
#include <string>

namespace derivean::render {
// Diagnostic palette indexed by component. Each consecutive triple is one triangle.
[[nodiscard]] std::expected<std::vector<SDL_Vertex>, std::string> projectSection(const world::SectionReading& section,
                                                                                 SDL_FRect viewport,
                                                                                 std::span<const SDL_FColor> colors);

// Opaque diagnostic colors in point order, bound to the same committed inventory as the cut.
[[nodiscard]] std::expected<std::vector<SDL_Vertex>, std::string> projectFieldSection(
    const world::SectionReading& section, SDL_FRect viewport, const world::MaterialFields& fields,
    std::span<const SDL_FColor> colorsByPoint);
} // namespace derivean::render
