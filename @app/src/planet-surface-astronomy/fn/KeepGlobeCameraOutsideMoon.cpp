#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "lunar-orbit/schema/LunarOrbitState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::application {

void keepGlobeCameraOutsideMoon(engine::camera::CameraState& camera, const simulation::astronomy::LunarOrbitState& moon,
                                double planetRadiusMeters) noexcept {
    using namespace engine::globe;
    if (camera.orbitalFlatMapEnabled) {
        return;
    }
    const double orbitalUnitsPerMeter = orbitalGlobeRenderRadius / planetRadiusMeters;
    const auto& position = moon.earthCenteredPositionMeters;
    const glm::dvec3 moonCenter =
        glm::dvec3{position.coordinateX, position.coordinateY, position.coordinateZ} * orbitalUnitsPerMeter;
    const glm::dvec3 eye(engine::camera::computeActiveCameraPosition(camera));
    const double excludedRadius =
        simulation::astronomy::lunarMeanRadiusMeters * orbitalUnitsPerMeter + orbitalGlobeNearPlaneDistanceUnits;
    const glm::dvec3 toMoon = moonCenter - eye;
    if (glm::dot(toMoon, toMoon) >= excludedRadius * excludedRadius) {
        return;
    }

    // Keep the view axis. Along this ray, move to the closer allowed exterior,
    // leaving a near-plane margin and preserving the usual zoom limits.
    const auto outward = glm::normalize(eye);
    const double centerDistance = glm::dot(moonCenter, outward);
    const auto centerOffset = moonCenter - centerDistance * outward;
    const double halfWidth =
        std::sqrt(std::max(0.0, excludedRadius * excludedRadius - glm::dot(centerOffset, centerOffset)));
    const double nearBoundary = centerDistance - halfWidth;
    const double farBoundary = centerDistance + halfWidth;
    const bool chooseNear =
        nearBoundary > minimumOrbitalGlobeCameraDistanceUnits &&
        (camera.orbitalDistanceUnits <= centerDistance || farBoundary >= maximumOrbitalGlobeCameraDistanceUnits);
    constexpr float unbounded = std::numeric_limits<float>::infinity();
    camera.orbitalDistanceUnits = chooseNear ? std::nextafter(static_cast<float>(nearBoundary), -unbounded)
                                             : std::nextafter(static_cast<float>(farBoundary), unbounded);
}

} // namespace derivean::application
