#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/AerodynamicDeflationForcing.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] inline std::pair<double, double> evaluateLocalWindVelocityMetersPerSecond(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::uint32_t eastIndex, std::uint32_t northIndex,
    const AerodynamicDeflationForcing& forcing) noexcept {
    double windEast = forcing.meanWindVelocityEastMetersPerSecond;
    double windNorth = forcing.meanWindVelocityNorthMetersPerSecond;
    if (forcing.enableLocalizedVortexField && forcing.vortexPeakTangentialSpeedMetersPerSecond != 0.0 &&
        forcing.vortexCoreRadiusMeters > 0.0) {
        const double eastMeters =
            volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * volume.columnSpacingMeters;
        const double northMeters =
            volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * volume.columnSpacingMeters;
        const double offsetEast = eastMeters - forcing.vortexCenterEastMeters;
        const double offsetNorth = northMeters - forcing.vortexCenterNorthMeters;
        const double radialDistance = std::hypot(offsetEast, offsetNorth);
        if (radialDistance > 1.0e-6) {
            const double normalizedRadius = radialDistance / forcing.vortexCoreRadiusMeters;
            const double tangentialSpeed = forcing.vortexPeakTangentialSpeedMetersPerSecond * (2.0 * normalizedRadius) /
                                           (1.0 + normalizedRadius * normalizedRadius);
            windEast += tangentialSpeed * (-offsetNorth / radialDistance);
            windNorth += tangentialSpeed * (offsetEast / radialDistance);
        }
    }
    return {windEast, windNorth};
}

[[nodiscard]] inline stratifiedContinuum::detail::DetachedTalusDeposit scaleDetachedDeposit(
    const stratifiedContinuum::detail::DetachedTalusDeposit& source, double weight) noexcept {
    stratifiedContinuum::detail::DetachedTalusDeposit scaled = source;
    scaled.solidMassPerAreaKilogramsPerSquareMeter *= weight;
    scaled.solidVolumeDepthMeters *= weight;
    scaled.carrierFluidMassPerAreaKilogramsPerSquareMeter *= weight;
    scaled.weightedTemperatureSum *= weight;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        scaled.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] *= weight;
    }
    return scaled;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
