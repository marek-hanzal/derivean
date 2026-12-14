#pragma once
#include "opaque/schema/OpaqueSurface.hpp"
#include "section/fn/ProjectSection.hpp"
#include "section/schema/OrthographicView.hpp"
#include "section/schema/ThermalLighting.hpp"
#include "section/schema/ThermalProjection.hpp"

namespace derivean::render {
// All positions are relative to the center of the supplied view. The GPU clips to the view volume.
[[nodiscard]] std::expected<OpaqueSurface, std::string> projectThermalSurface(const ThermalProjection& projection,
                                                                              const ThermalLighting& lighting,
                                                                              const OrthographicView& view,
                                                                              SDL_Rect viewport);

[[nodiscard]] std::expected<std::vector<SDL_Vertex>, std::string> projectThermalSection(
    const ThermalProjection& projection, const ThermalLighting& lighting, const world::SectionReading& section,
    SDL_FRect viewport);
} // namespace derivean::render
