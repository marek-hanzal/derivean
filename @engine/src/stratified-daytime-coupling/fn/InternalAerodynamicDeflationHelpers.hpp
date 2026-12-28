#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/schema/AerodynamicDeflationForcing.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct DeflationSplitFlux {
    bool hasDestination = false;
    std::size_t destinationColumnIndex = 0U;
    MultiFluidDetachedDeposit deposit{};
};

inline void populateUpwindDeflationSplitTransfers(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                                  std::uint32_t eastIndex, std::uint32_t northIndex, double windEast,
                                                  double windNorth, const MultiFluidDetachedDeposit& detached,
                                                  std::array<DeflationSplitFlux, 2U>& emittedTransfersOut) noexcept {
    const double weightDenominator = std::abs(windEast) + std::abs(windNorth);
    const std::array<std::pair<std::int64_t, double>, 2U> axisSteps{{
        {windEast >= 0.0 ? 1 : -1, std::abs(windEast) / weightDenominator},
        {windNorth >= 0.0 ? 1 : -1, std::abs(windNorth) / weightDenominator},
    }};
    for (std::size_t axisIndex = 0U; axisIndex < 2U; ++axisIndex) {
        const double weight = axisSteps[axisIndex].second;
        if (!(weight > 0.0)) {
            continue;
        }
        const std::int64_t targetEast =
            static_cast<std::int64_t>(eastIndex) + (axisIndex == 0U ? axisSteps[0U].first : 0);
        const std::int64_t targetNorth =
            static_cast<std::int64_t>(northIndex) + (axisIndex == 1U ? axisSteps[1U].first : 0);
        const bool inside = targetEast >= 0 && targetNorth >= 0 &&
                            targetEast < static_cast<std::int64_t>(volume.columnCountEast) &&
                            targetNorth < static_cast<std::int64_t>(volume.columnCountNorth);
        emittedTransfersOut[axisIndex] = DeflationSplitFlux{
            .hasDestination = inside,
            .destinationColumnIndex = inside ? (static_cast<std::size_t>(targetNorth) * volume.columnCountEast +
                                                static_cast<std::size_t>(targetEast))
                                             : 0U,
            .deposit = scaleMultiFluidDetachedDeposit(detached, weight),
        };
    }
}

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

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
