#include "solar-corona/fn/SampleCoronalElectronDensity.hpp"

#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-corona/constant/SaitoQuietSunDensity.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::astronomy {

std::optional<double> sampleCoronalElectronsPerCubicMeter(
    const SolarCoronaState& corona, const math::Vector3Double& sunCenteredDisplacementMeters) noexcept {
    if (corona.densityModel != SolarCoronaDensityModel::SaitoQuietSun) {
        return std::nullopt;
    }

    const double distanceMeters = math::computeVectorLength(sunCenteredDisplacementMeters);
    const double measuredRadiusInSolarRadii = distanceMeters / nominalSolarRadiusMeters;
    // Rotation and the vector norm can round a shell endpoint outward by a few ulps.
    constexpr double roundingMargin = 8.0 * std::numeric_limits<double>::epsilon() * saitoMaximumRadiusInSolarRadii;
    if (!(measuredRadiusInSolarRadii >= saitoMinimumRadiusInSolarRadii - roundingMargin &&
          measuredRadiusInSolarRadii <= saitoMaximumRadiusInSolarRadii + roundingMargin)) {
        return std::nullopt;
    }
    const double radiusInSolarRadii =
        std::clamp(measuredRadiusInSolarRadii, saitoMinimumRadiusInSolarRadii, saitoMaximumRadiusInSolarRadii);

    const double sineAbsoluteLatitude = std::clamp(
        std::abs(math::computeDotProduct(sunCenteredDisplacementMeters, corona.northDirectionUnit) / distanceMeters),
        0.0, 1.0);
    double electronsPerCubicMeter = 0.0;
    for (const auto& term : saitoQuietSunDensityTerms) {
        const double latitudeFactor =
            1.0 - term.latitudeReduction * std::pow(sineAbsoluteLatitude, term.latitudeSineExponent);
        electronsPerCubicMeter += term.equatorialElectronsPerCubicMeter *
                                  std::pow(radiusInSolarRadii, -term.inverseRadiusExponent) * latitudeFactor;
    }
    return electronsPerCubicMeter;
}

} // namespace derivean::simulation::astronomy
