#pragma once

#include "camera/schema/CameraState.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::application {

inline void centerSurfaceNavigationOn(engine::camera::CameraState& camera, glm::dvec3 unitDirection,
                                      float aspectRatio) noexcept {
    const auto latitude = static_cast<float>(std::asin(std::clamp(unitDirection.y, -1.0, 1.0)));
    camera.orbitalAzimuthRadians = std::atan2(unitDirection.z, unitDirection.x);
    camera.orbitalElevationRadians = std::clamp(latitude, -1.48f, 1.48f);
    camera.orbitalFlatCenterLongitudeRadians = static_cast<float>(-camera.orbitalAzimuthRadians);
    const auto mapScale = engine::globe::computeOrbitalFlatMapScale(aspectRatio, camera.orbitalFlatZoom);
    camera.orbitalFlatCenterLatitudeRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(latitude, mapScale.y);
}

} // namespace derivean::application
