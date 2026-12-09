#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"

#include <cmath>

namespace derivean::render::world {

SpaceSkyLayout buildPlanetSpaceSkyLayout(const ::derivean::simulation::astronomy::PlanetSkyAstronomyState& sky,
    const ::derivean::simulation::astronomy::LunarObservation& moon) noexcept {
    const auto& astronomy = sky.planet;
    const auto packDirection = [](const ::derivean::simulation::math::Vector3Double& direction, double value) {
        return glm::vec4{static_cast<float>(direction.coordinateX), static_cast<float>(direction.coordinateY),
            static_cast<float>(direction.coordinateZ), static_cast<float>(value)};
    };
    const double cosineSpinPhase = std::cos(astronomy.wrappedSpinPhaseRadians);
    const double sineSpinPhase = std::sin(astronomy.wrappedSpinPhaseRadians);
    const auto projectGalacticAxis = [&](double equatorialX, double equatorialY, double equatorialZ) {
        // Convert conventional Z-up equatorial coordinates to DeRivean's Y-up frame,
        // then rotate an inertial direction into the frame fixed to the planet.
        return glm::vec4{
            static_cast<float>(equatorialX * cosineSpinPhase + equatorialY * sineSpinPhase),
            static_cast<float>(equatorialZ),
            static_cast<float>(equatorialX * sineSpinPhase - equatorialY * cosineSpinPhase),
            0.0f,
        };
    };
    const float irradianceScale = static_cast<float>(computeAuthoritativeSolarIrradianceScale(
        astronomy.solarConstantWattsPerSquareMeter
    ));
    // IAU Galactic axis directions in J2000, from the original DeRivean sky (see credits).
    return {
        .sunDirectionAndIrradianceScale = packDirection(astronomy.sunDirectionUnit, irradianceScale),
        .moonDirectionAndAngularRadius = packDirection(moon.directionUnit, moon.angularRadiusRadians),
        .moonSunwardDirectionAndIrradianceScale = packDirection(moon.sunwardDirectionUnit,
            computeAuthoritativeSolarIrradianceScale(moon.incidentSolarWattsPerSquareMeter)),
        .moonPrimeMeridianDirectionAndDistanceMeters = packDirection(sky.moon.primeMeridianDirectionUnit, moon.distanceMeters),
        .moonNorthDirectionAndFill = packDirection(sky.moon.northDirectionUnit, 0.0),
        .galacticAxisCenter = projectGalacticAxis(-0.05487556, -0.87343709, -0.48383502),
        .galacticAxisEast = projectGalacticAxis(0.49410943, -0.44482963, 0.74698224),
        .galacticAxisNorth = projectGalacticAxis(-0.86766615, -0.19807637, 0.45598378),
    };
}

} // namespace derivean::render::world
