#include "surface-bolides/fn/ProjectBolideMapMarker.hpp"

#include "planet-view/fn/ProjectPlanetMapMarker.hpp"

namespace derivean::engine::surfaceBolides {

std::optional<ProjectedBolideMapMarker> projectBolideMapMarker(const core::Vector3Double& unitDirection,
                                                               double latitudeDegrees, double longitudeDegrees,
                                                               const planetView::View& view, double viewportWidthPixels,
                                                               double viewportHeightPixels) noexcept {
    const planetView::PlanetMapMarkerProjectionContext projectionContext =
        planetView::buildPlanetMapMarkerProjectionContext(view, viewportWidthPixels, viewportHeightPixels, 0.08, 0.06);
    const auto projected = planetView::projectPlanetMapMarkerWithContext(projectionContext, unitDirection,
                                                                         latitudeDegrees, longitudeDegrees);
    if (!projected.has_value()) {
        return std::nullopt;
    }
    return ProjectedBolideMapMarker{
        .screenHorizontalPixels = projected->screenHorizontalPixels,
        .screenVerticalPixels = projected->screenVerticalPixels,
        .normalizedHorizontal = projected->normalizedHorizontal,
        .normalizedVertical = projected->normalizedVertical,
    };
}

} // namespace derivean::engine::surfaceBolides
