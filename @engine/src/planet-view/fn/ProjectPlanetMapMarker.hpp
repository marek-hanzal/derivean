#pragma once

#include "planet-view/schema/View.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::planetView {

struct ProjectedPlanetMapMarker {
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    double normalizedHorizontal = 0.0;
    double normalizedVertical = 0.0;
};

struct PlanetMapMarkerProjectionContext {
    bool valid = false;
    bool flatMap = false;
    double viewportWidthPixels = 0.0;
    double viewportHeightPixels = 0.0;
    glm::vec2 flatMapScale{1.0F, 1.0F};
    double flatCenterLongitudeDegrees = 0.0;
    double flatCenterLatitudeDegrees = 0.0;
    glm::mat4 orbitalViewProjectionMatrix{1.0F};
    glm::dvec3 orbitalBackDirection{1.0, 0.0, 0.0};
    double minimumVisibleDotProduct = 0.08;
};

[[nodiscard]] PlanetMapMarkerProjectionContext buildPlanetMapMarkerProjectionContext(
    const View& view, double viewportWidthPixels, double viewportHeightPixels, double minimumHemisphereDotProduct,
    double perspectiveLimbMarginDotProduct) noexcept;

[[nodiscard]] std::optional<ProjectedPlanetMapMarker> projectPlanetMapMarkerWithContext(
    const PlanetMapMarkerProjectionContext& context, const core::Vector3Double& unitDirection, double latitudeDegrees,
    double longitudeDegrees) noexcept;

} // namespace derivean::engine::planetView
