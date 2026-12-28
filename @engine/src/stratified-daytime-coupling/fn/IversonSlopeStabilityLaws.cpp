#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

double computeIversonTransientPressureHeadResponse(double normalizedTime) noexcept {
    if (!std::isfinite(normalizedTime) || !(normalizedTime > 0.0)) {
        return 0.0;
    }
    const double inverseNormalizedTime = 1.0 / normalizedTime;
    return std::max(0.0, std::sqrt(normalizedTime / std::numbers::pi) * std::exp(-inverseNormalizedTime) -
                             std::erfc(std::sqrt(inverseNormalizedTime)));
}

double computeIversonSlopeFactorOfSafety(double effectiveCohesionPascals, double bulkDensityKilogramsPerCubicMeter,
                                         double poreFluidDensityKilogramsPerCubicMeter, double poreSaturationFraction,
                                         double surfaceGravityMetersPerSecondSquared, double slopeNormalThicknessMeters,
                                         double slipSlopeAngleRadians, double internalFrictionTangent,
                                         double seismicNormalAccelerationMetersPerSecondSquared,
                                         double seismicTangentialAccelerationMetersPerSecondSquared) noexcept {
    const double boundedSlopeRadians = std::clamp(slipSlopeAngleRadians, 0.0, 0.499 * std::numbers::pi);
    const double cosineSlope = std::cos(boundedSlopeRadians);
    const double sineSlope = std::sin(boundedSlopeRadians);
    const double boundedBulkDensity = std::max(bulkDensityKilogramsPerCubicMeter, 1.0);
    const double boundedFluidDensity = std::max(poreFluidDensityKilogramsPerCubicMeter, 0.0);
    const double boundedSaturation = std::clamp(poreSaturationFraction, 0.0, 1.0);
    const double boundedThickness = std::max(slopeNormalThicknessMeters, minimumSpanThicknessMeters);
    const double boundedGravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);
    const double boundedFriction = std::max(internalFrictionTangent, 0.0);

    const double effectiveNormalStressPascals =
        std::max(0.0, (boundedBulkDensity - boundedSaturation * boundedFluidDensity) * boundedGravity *
                              boundedThickness * cosineSlope -
                          boundedBulkDensity * std::max(0.0, seismicNormalAccelerationMetersPerSecondSquared) *
                              boundedThickness);
    const double resistingShearStressPascals =
        std::max(0.0, effectiveCohesionPascals) + effectiveNormalStressPascals * boundedFriction;
    const double drivingShearStressPascals = std::max(
        minimumSlopeDrivingShearStressPascals,
        boundedBulkDensity * boundedGravity * boundedThickness * sineSlope +
            boundedBulkDensity * std::max(0.0, seismicTangentialAccelerationMetersPerSecondSquared) * boundedThickness);
    return resistingShearStressPascals / drivingShearStressPascals;
}

double computeDataDrivenInternalFrictionTangent(const SolidMatrixPropertyRow& solidRow, double brittleDamageFraction,
                                                double internalFrictionAngleOverrideRadians) noexcept {
    if (std::isfinite(internalFrictionAngleOverrideRadians) && internalFrictionAngleOverrideRadians > 0.0) {
        return std::tan(std::clamp(internalFrictionAngleOverrideRadians, 0.01, 0.48 * std::numbers::pi));
    }
    const double interlockTerm =
        interlockFrictionRatioScale * std::clamp(solidRow.shearToTensileStrengthRatio - 1.5, 0.0, 2.0);
    const double damagePenalty = damageFrictionReductionScale * std::clamp(brittleDamageFraction, 0.0, 1.0);
    return std::clamp(baseGranularInternalFrictionTangent + interlockTerm - damagePenalty,
                      minimumInternalFrictionTangent, maximumInternalFrictionTangent);
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
