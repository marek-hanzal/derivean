#pragma once

#include "camera/schema/CameraState.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Meters center-weighted physical scene luminance across the orbital globe or 2:1 natural flat map
// so incandescent molten planets stay readable while cold planets and pure deep-space skies remain
// identically at nominalCameraExposureScale.
[[nodiscard]] float evaluateOrbitalGlobeCameraExposure(
    const PlanetSurfaceMap* regionalMap, const engine::camera::CameraState& camera,
    const glm::mat4& inverseViewProjection, const glm::vec3& cameraPosition, float globeRadius, glm::vec2 flatMapScale,
    float emissivity, const SpaceSkyLayout& skyLayout, bool diagnosticOverlayActive) noexcept;

} // namespace derivean::render::world
