#pragma once
#include "opaque/schema/OpaqueSurface.hpp"
#include "planet-view/schema/Camera.hpp"
#include "planetary-light/schema/PlanetaryLight.hpp"
#include "section/schema/ThermalBoundary.hpp"
#include "voxel-view/schema/Projection.hpp"
#include <expected>
#include <string>

namespace derivean::render {
// An angular background in the same camera basis. The globe's full silhouette is already in its depth pass.
[[nodiscard]] std::expected<void, std::string> appendStar(OpaqueSurface& surface,
                                                          const engine::planetView::Camera& camera,
                                                          const engine::planetaryLight::PlanetaryLight& light);

// The local depth pass stops after four metres. Include the rest of the committed boundary.
[[nodiscard]] std::expected<OpaqueSurface, std::string> projectLocalSky(
    SDL_Rect viewport, const engine::voxelView::Projection& projection,
    const engine::planetaryLight::PlanetaryLight& light, const std::shared_ptr<const world::MaterialFields>& fields,
    ThermalBoundary& boundary);
} // namespace derivean::render
