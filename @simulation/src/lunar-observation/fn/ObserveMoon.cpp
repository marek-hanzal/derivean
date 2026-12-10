#include "lunar-observation/fn/ObserveMoon.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "lunar-observation/fn/ComputeIlluminatedLunarDiscFraction.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

LunarObservation observeMoon(const PlanetSkyAstronomyState& sky,
                             const math::Vector3Double& observerPositionMeters) noexcept {
    using namespace math;
    const auto toMoon = subtractVectors(sky.moon.earthCenteredPositionMeters, observerPositionMeters);
    const auto moonToSun = subtractVectors(sky.earthCenteredSunPositionMeters, sky.moon.earthCenteredPositionMeters);
    const double distanceMeters = computeVectorLength(toMoon);
    const auto direction = normalizeVector(toMoon);
    const auto sunward = normalizeVector(moonToSun);
    const double incidenceCosine = std::clamp(computeDotProduct(scaleVector(direction, -1.0), sunward), -1.0, 1.0);
    const double distanceScale = astronomicalUnitMeters / computeVectorLength(moonToSun);
    const double sineAngularRadius =
        distanceMeters > lunarMeanRadiusMeters ? lunarMeanRadiusMeters / distanceMeters : 0.0;

    // USNO defines the primary phases by geocentric ecliptic elongation. The HUD
    // uses the nearest of eight named stages. The illuminated fraction is topocentric.
    constexpr int phasesPerCycle = 8;
    const double elongation = std::remainder(
        sky.moon.eclipticLongitudeRadians - sky.planet.wrappedOrbitalLongitudeRadians, orbitalRevolutionRadians);
    const auto nearestStage = static_cast<int>(std::lround(elongation * phasesPerCycle / orbitalRevolutionRadians));
    return {
        direction,
        sunward,
        distanceMeters,
        std::asin(sineAngularRadius),
        computeIlluminatedLunarDiscFraction(incidenceCosine, sineAngularRadius),
        sky.planet.solarConstantWattsPerSquareMeter * distanceScale * distanceScale,
        static_cast<LunarPhase>((nearestStage + phasesPerCycle) % phasesPerCycle),
    };
}

} // namespace derivean::simulation::astronomy
