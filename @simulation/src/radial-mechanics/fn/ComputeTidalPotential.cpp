#include "radial-mechanics/fn/ComputeTidalPotential.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

[[nodiscard]] constexpr double legendreSecondDegree(double cosineAngle) noexcept {
    return 0.5 * (3.0 * cosineAngle * cosineAngle - 1.0);
}

[[nodiscard]] double computeConfiguredSolarSemiMajorAxisMeters(
    const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration) noexcept {
    if (!std::isfinite(orbitConfiguration.orbitalPeriodSeconds) || !(orbitConfiguration.orbitalPeriodSeconds > 0.0)) {
        return astronomy::astronomicalUnitMeters;
    }
    const double periodOverTwoPiSeconds = orbitConfiguration.orbitalPeriodSeconds / (2.0 * std::numbers::pi);
    return std::cbrt(solarGravitationalParameterCubicMetersPerSecondSquared * periodOverTwoPiSeconds *
                     periodOverTwoPiSeconds);
}

[[nodiscard]] double computeVectorDotProduct(const core::Vector3Double& first,
                                             const math::Vector3Double& second) noexcept {
    return first.coordinateX * second.coordinateX + first.coordinateY * second.coordinateY +
           first.coordinateZ * second.coordinateZ;
}

[[nodiscard]] double computeInverseCubedDistance(double distanceMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !(distanceMeters > 0.0)) {
        return 0.0;
    }
    const double inverse = 1.0 / distanceMeters;
    return inverse * inverse * inverse;
}

[[nodiscard]] double computeEccentricityCubedAverageFactor(double eccentricity) noexcept {
    const double clamped = std::clamp(eccentricity, 0.0, 0.999999);
    const double oneMinusSquared = 1.0 - clamped * clamped;
    return 1.0 / (oneMinusSquared * std::sqrt(oneMinusSquared));
}

} // namespace

std::expected<std::vector<double>, std::string> computeColumnTidalRadialCoefficients(
    const world::MaterialFields& fields, const time::PhysicalInterval& interval,
    const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration) {
    if (!fields.grid || fields.grid->totalCellCount == 0U) {
        return std::unexpected("Tidal potential requires a non-empty Voronoi sphere grid");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Tidal potential requires a positive finite physical interval");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    std::vector<double> radialCoefficientsPerSecondSquared(columnCount, 0.0);

    const time::ExactSeconds endSeconds = interval.beginSeconds + interval.durationSeconds;
    const astronomy::PlanetSkyAstronomyState skyState =
        astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, endSeconds.toSimulationClock());

    const double lunarGravitationalParameter =
        gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        std::max(0.0, orbitConfiguration.moonMassKilograms);
    const bool useRotationAveragedRegime = durationSeconds > skyState.planet.solarDaySeconds;

    const double configuredSolarSemiMajorAxisMeters = computeConfiguredSolarSemiMajorAxisMeters(orbitConfiguration);

    if (useRotationAveragedRegime) {
        // Exact diurnal + orbital + nodal average of P_2(u_column . u_body):
        //   <P_2> = -1/2 * P_2(sin(latitude)) * P_2(cos(obliquity)) * P_2(cos(inclination))
        // weighted by exact Kepler time-average <(a/r)^3> = (1 - e^2)^(-3/2).
        // Strictly zonal in latitude (zero spurious frozen longitude bulge in Deep Time).
        const double obliquityCosine = std::cos(skyState.planet.solarOrbit.axialObliquityRadians);
        const double obliquityFactor = legendreSecondDegree(obliquityCosine);
        const double lunarInclinationFactor = legendreSecondDegree(std::cos(astronomy::lunarOrbitInclinationRadians));

        const double lunarScale = 2.0 * lunarGravitationalParameter *
                                  computeInverseCubedDistance(skyState.planet.earthMoonDistanceMeters) *
                                  computeEccentricityCubedAverageFactor(astronomy::lunarOrbitEccentricity);
        const double solarScale = 2.0 * solarGravitationalParameterCubicMetersPerSecondSquared *
                                  computeInverseCubedDistance(configuredSolarSemiMajorAxisMeters) *
                                  computeEccentricityCubedAverageFactor(skyState.planet.solarOrbit.eccentricity);

        const double zonalAmplitude = -0.5 * obliquityFactor * (lunarScale * lunarInclinationFactor + solarScale);

        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            // Planet spin axis is +Y (PlanetaryAstronomy.cpp).
            const double sineLatitude = std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0);
            radialCoefficientsPerSecondSquared[columnIndex] = zonalAmplitude * legendreSecondDegree(sineLatitude);
        }
        return radialCoefficientsPerSecondSquared;
    }

    // Short-step / Day-Time regime: exact instantaneous degree-2 prolate lunar + solar tidal potential.
    const auto& moonPosition = skyState.moon.earthCenteredPositionMeters;
    const double moonDistanceMeters = std::sqrt(moonPosition.coordinateX * moonPosition.coordinateX +
                                                moonPosition.coordinateY * moonPosition.coordinateY +
                                                moonPosition.coordinateZ * moonPosition.coordinateZ);
    const math::Vector3Double moonDirectionUnit =
        moonDistanceMeters > 0.0 ? math::Vector3Double{moonPosition.coordinateX / moonDistanceMeters,
                                                       moonPosition.coordinateY / moonDistanceMeters,
                                                       moonPosition.coordinateZ / moonDistanceMeters}
                                 : math::Vector3Double{1.0, 0.0, 0.0};
    const double lunarInstantaneousScale =
        2.0 * lunarGravitationalParameter * computeInverseCubedDistance(moonDistanceMeters);
    const double sunDistanceInSemiMajorAxes = skyState.planet.sunDistanceMeters / astronomy::astronomicalUnitMeters;
    const double configuredSunDistanceMeters = configuredSolarSemiMajorAxisMeters * sunDistanceInSemiMajorAxes;
    const double solarInstantaneousScale = 2.0 * solarGravitationalParameterCubicMetersPerSecondSquared *
                                           computeInverseCubedDistance(configuredSunDistanceMeters);

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto& columnDirection = grid.cellDirections[columnIndex];
        const double lunarCosine = std::clamp(computeVectorDotProduct(columnDirection, moonDirectionUnit), -1.0, 1.0);
        const double solarCosine =
            std::clamp(computeVectorDotProduct(columnDirection, skyState.planet.sunDirectionUnit), -1.0, 1.0);
        radialCoefficientsPerSecondSquared[columnIndex] = lunarInstantaneousScale * legendreSecondDegree(lunarCosine) +
                                                          solarInstantaneousScale * legendreSecondDegree(solarCosine);
    }
    return radialCoefficientsPerSecondSquared;
}

} // namespace derivean::simulation::radialMechanics
