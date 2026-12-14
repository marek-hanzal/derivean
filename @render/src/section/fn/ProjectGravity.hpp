#pragma once
#include "section/fn/ProjectThermalSurface.hpp"
#include "section/schema/GravityProbe.hpp"

namespace derivean::render {
[[nodiscard]] std::expected<GravityProbe, std::string> readGravityProbe(const simulation::gravity::GravityView& field,
                                                                        world::Vector3Double positionMeters);

// arrowScaleSecondsSquared maps acceleration to a diagnostic length in metres. No displacement is applied.
[[nodiscard]] std::expected<OpaqueSurface, std::string> projectGravitySurface(
    const ThermalProjection& projection, const ThermalLighting& lighting, const OrthographicView& view,
    SDL_Rect viewport, const GravityProbe& probe, double arrowScaleSecondsSquared);

[[nodiscard]] std::expected<std::vector<SDL_Vertex>, std::string> projectGravitySection(
    const ThermalProjection& projection, const ThermalLighting& lighting, const world::SectionReading& section,
    SDL_Rect viewport, const GravityProbe& probe, double arrowScaleSecondsSquared);
} // namespace derivean::render
