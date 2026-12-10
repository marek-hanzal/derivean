#pragma once

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

namespace derivean::application::test {

inline render::world::EclipseGeometry centerSolarShadowOn(glm::vec3 surfacePoint, glm::vec3 solarDirection) {
    using namespace simulation::astronomy;
    constexpr double planetRadius = simulation::secularThermal::planetReferenceRadiusMeters;
    // Both spheres lie on the test point's Sun ray. The nearer Moon subtends a larger angle.
    constexpr float solarDistance = astronomicalUnitMeters / planetRadius;
    constexpr float lunarDistance =
        0.9 * astronomicalUnitMeters * lunarMeanRadiusMeters / (nominalSolarRadiusMeters * planetRadius);
    return {{surfacePoint + solarDirection * solarDistance, nominalSolarRadiusMeters / planetRadius},
            {surfacePoint + solarDirection * lunarDistance, lunarMeanRadiusMeters / planetRadius}};
}

} // namespace derivean::application::test
