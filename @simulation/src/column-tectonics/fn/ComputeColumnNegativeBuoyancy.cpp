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
    // Strictly continuous (C^0), piecewise-smooth, strictly antisymmetric subduction polarity in [-1, +1] with zero
    // discontinuous branch flip across competing oceanic buoyancy loads:
    //   - Buoyant plates (load <= 0) have eligibility 0 and can never subduct.
    //   - When one side is dense and the other is buoyant, jointEligibility == 0 so buoyancy contrast alone selects
    //     full one-sided subduction polarity without auxiliary elevation/mantle inversion.
    //   - When both sides are negatively buoyant oceanic plates, buoyancy contrast, bathymetry step, and inward mantle
    //     flow blend continuously through tanh without any hard threshold discontinuity.
    constexpr double buoyancyEligibilityScaleKilogramsPerSquareMeter = 5.0e4;
    constexpr double buoyancyContrastGain = 3.0;

    const double clampedLoadFirst = std::max(0.0, loadFirst);
    const double clampedLoadSecond = std::max(0.0, loadSecond);
    if (!(clampedLoadFirst > 1.0) && !(clampedLoadSecond > 1.0)) {
        return 0.0;
    }

    const double eligibilityFirst =
        clampedLoadFirst / (clampedLoadFirst + buoyancyEligibilityScaleKilogramsPerSquareMeter);
    const double eligibilitySecond =
        clampedLoadSecond / (clampedLoadSecond + buoyancyEligibilityScaleKilogramsPerSquareMeter);
    const double jointEligibility = eligibilityFirst * eligibilitySecond;
    const double maximumLoad = std::max(clampedLoadFirst, clampedLoadSecond);

    const double firstMantleInward = core::computeDotProduct(mantleVelocityFirst, outwardTangentFromFirst);
    const double secondMantleInward = core::computeDotProduct(mantleVelocitySecond, outwardTangentFromSecond);

    const double signedAdvantage =
        buoyancyContrastGain * ((clampedLoadFirst - clampedLoadSecond) / std::max(maximumLoad, 1.0)) +
        jointEligibility *
            ((elevationSecond - elevationFirst) / oceanicBathymetryContrastScaleMeters +
             (firstMantleInward - secondMantleInward) / mantleConvergenceSymmetryVelocityMetersPerSecond);
    const double rawPolarity = std::tanh(signedAdvantage);
    if (rawPolarity > 0.0) {
        return eligibilityFirst * rawPolarity;
    }
    if (rawPolarity < 0.0) {
        return eligibilitySecond * rawPolarity;
    }
    return 0.0;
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
