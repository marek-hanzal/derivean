#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnTectonics::detail {

double computeSignedFaceSubductionPolarity(double loadFirst, double loadSecond, double elevationFirst,
                                           double elevationSecond, const core::Vector3Double& mantleVelocityFirst,
                                           const core::Vector3Double& mantleVelocitySecond,
                                           const core::Vector3Double& outwardTangentFromFirst,
                                           const core::Vector3Double& outwardTangentFromSecond) noexcept {
    const bool firstNegativelyBuoyant = loadFirst > 1.0;
    const bool secondNegativelyBuoyant = loadSecond > 1.0;
    if (!firstNegativelyBuoyant && !secondNegativelyBuoyant) {
        return 0.0;
    }

    const double firstMantleInward = core::computeDotProduct(mantleVelocityFirst, outwardTangentFromFirst);
    const double secondMantleInward = core::computeDotProduct(mantleVelocitySecond, outwardTangentFromSecond);

    const auto oneSidedMagnitude = [&](double subductingLoad, double overridingLoad, double subductingElevation,
                                       double overridingElevation, double subductingInward,
                                       double overridingInward) noexcept -> double {
        const double buoyancyAdvantage = std::max(0.0, subductingLoad - overridingLoad);
        const double elevationAdvantage = std::max(0.0, overridingElevation - subductingElevation);
        const double mantleAdvantage = std::max(0.0, subductingInward - overridingInward);
        return std::clamp(buoyancyAdvantage / std::max(subductingLoad, 1.0) +
                              elevationAdvantage / oceanicBathymetryContrastScaleMeters +
                              mantleAdvantage / mantleConvergenceSymmetryVelocityMetersPerSecond,
                          0.0, 1.0);
    };

    if (!secondNegativelyBuoyant || loadFirst > loadSecond + 1.0e5) {
        return oneSidedMagnitude(loadFirst, loadSecond, elevationFirst, elevationSecond, firstMantleInward,
                                 secondMantleInward);
    }
    if (!firstNegativelyBuoyant || loadSecond > loadFirst + 1.0e5) {
        return -oneSidedMagnitude(loadSecond, loadFirst, elevationSecond, elevationFirst, secondMantleInward,
                                  firstMantleInward);
    }

    // Both plates are dense oceanic lithosphere within 1e5 kg/m^2: resolve one signed winner deterministically.
    const double maximumLoad = std::max(loadFirst, loadSecond);
    const double signedAdvantage =
        (loadFirst - loadSecond) / std::max(maximumLoad, 1.0) +
        (elevationSecond - elevationFirst) / oceanicBathymetryContrastScaleMeters +
        (firstMantleInward - secondMantleInward) / mantleConvergenceSymmetryVelocityMetersPerSecond;
    return std::clamp(signedAdvantage, -1.0, 1.0);
}

double projectAndClampTangentForce(core::Vector3Double& forceVector, const core::Vector3Double& surfaceNormal,
                                   double maximumMagnitudeNewtons) noexcept {
    forceVector = core::subtractVectors(
        forceVector, core::scaleVector(surfaceNormal, core::computeDotProduct(forceVector, surfaceNormal)));
    double magnitude = core::computeVectorLength(forceVector);
    if (magnitude > maximumMagnitudeNewtons && maximumMagnitudeNewtons > 0.0) {
        forceVector = core::scaleVector(forceVector, maximumMagnitudeNewtons / magnitude);
        magnitude = maximumMagnitudeNewtons;
    }
    return magnitude;
}

} // namespace derivean::simulation::columnTectonics::detail
