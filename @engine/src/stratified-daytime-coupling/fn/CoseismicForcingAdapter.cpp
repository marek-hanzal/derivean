#include "stratified-daytime-coupling/fn/CoseismicSpanLoading.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::stratifiedDaytimeCoupling {

CoseismicLoadingForcing makeCoseismicForcingFromGroundMotion(
    const seismicMechanics::SeismicGroundMotionSample& groundMotionSample, double coseismicShearStrain,
    bool exportCollapsedMassToBallisticQueue) noexcept {
    CoseismicLoadingForcing forcing{};
    // SeismicGroundMotionSample chart axes are (east, up, south), so north = -z.
    const double eastAcceleration = groundMotionSample.accelerationChartMetersPerSecondSquared.x;
    const double upAcceleration = groundMotionSample.accelerationChartMetersPerSecondSquared.y;
    const double northAcceleration = -groundMotionSample.accelerationChartMetersPerSecondSquared.z;
    const double horizontalFromVector = std::hypot(eastAcceleration, northAcceleration);
    const double horizontalPeak =
        std::max(horizontalFromVector, std::max(0.0, groundMotionSample.peakGroundAccelerationMetersPerSecondSquared));
    const double verticalPeak = std::abs(upAcceleration);
    const double dynamicShear = std::max(0.0, groundMotionSample.dynamicShearStressPascals);
    const double shearStrain = std::max(0.0, coseismicShearStrain);

    forcing.enableCoseismicLoading =
        (horizontalPeak > 0.0 || verticalPeak > 0.0 || dynamicShear > 0.0 || shearStrain > 0.0);
    forcing.peakGroundAccelerationHorizontalMetersPerSecondSquared = horizontalPeak;
    forcing.peakGroundAccelerationVerticalMetersPerSecondSquared = verticalPeak;
    forcing.groundAccelerationEastMetersPerSecondSquared = eastAcceleration;
    forcing.groundAccelerationNorthMetersPerSecondSquared = northAcceleration;
    forcing.groundAccelerationUpMetersPerSecondSquared = upAcceleration;
    forcing.dynamicShearStressPascals = dynamicShear;
    forcing.coseismicShearStrain = shearStrain;
    forcing.exportCollapsedMassToBallisticQueue = exportCollapsedMassToBallisticQueue;
    return forcing;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
