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
} // namespace derivean::render
