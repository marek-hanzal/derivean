#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"

#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application {

SurfaceSkyObservation observeSurfaceSky(const simulation::astronomy::PlanetSkyAstronomyState& sky,
                                        const simulation::math::Vector3Double& observerPositionMeters,
                                        double planetRadiusMeters) noexcept {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    const auto moon = observeMoon(sky, observerPositionMeters);
    const double observerDistance = computeVectorLength(observerPositionMeters);
    const double horizonDepression = std::acos(planetRadiusMeters / std::max(planetRadiusMeters, observerDistance));
    const double moonAltitude = std::asin(
        std::clamp(computeDotProduct(normalizeVector(observerPositionMeters), moon.directionUnit), -1.0, 1.0));
    return {moon, observeSolarEclipse(sky, observerPositionMeters, planetRadiusMeters),
            evaluateLunarEclipse(sky, planetRadiusMeters),
            moonAltitude + moon.angularRadiusRadians > -horizonDepression};
}

} // namespace derivean::application
