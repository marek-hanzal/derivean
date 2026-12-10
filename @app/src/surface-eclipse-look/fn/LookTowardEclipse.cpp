#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"

#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application {

bool lookTowardEclipse(engine::surfaceExplorer::SurfaceExplorer& explorer, const SurfaceSkyObservation& observation,
                       double planetRadiusMeters) noexcept {
    using namespace simulation::astronomy;
    using namespace engine::surfaceExplorer;
    const bool solar = observation.solarEclipse.kind != SolarDiscOccultationKind::None;
    if (!solar && (observation.lunarEclipse == LunarEclipseKind::None || !observation.moonAboveHorizon)) {
        return false;
    }
    const auto& target = solar ? observation.solarEclipse.sunDirectionUnit : observation.moon.directionUnit;
    const glm::dvec3 worldTarget{target.coordinateX, target.coordinateY, target.coordinateZ};
    const auto view = readSurfaceExplorerView(explorer, planetRadiusMeters);
    const auto right = surfaceDirectionToWorld(explorer, view.right);
    const auto up = surfaceDirectionToWorld(explorer, view.radialUp);
    const auto forward = glm::cross(up, right);
    const double rightComponent = glm::dot(right, worldTarget);
    const double forwardComponent = glm::dot(forward, worldTarget);
    const double pitch = std::atan2(glm::dot(up, worldTarget), std::hypot(rightComponent, forwardComponent));
    turnSurfaceExplorer(explorer, std::atan2(rightComponent, forwardComponent), pitch - explorer.pitchRadians);
    return true;
}

} // namespace derivean::application
