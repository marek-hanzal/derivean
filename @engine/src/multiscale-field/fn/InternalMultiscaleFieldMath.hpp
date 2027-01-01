// Cohesive multiscale-field spherical potential math (346 lines): seed-rotated C^4 degree-9 nonic 3D potential,
// exact analytical spherical surface Laplacian (-Delta_S Phi), tangent gradient/Hessian, and orthonormal frame helpers.
#pragma once

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::multiscaleField::detail {

struct OrthogonalMatrixThreeByThree {
    core::Vector3Double rowZero{1.0, 0.0, 0.0};
    core::Vector3Double rowOne{0.0, 1.0, 0.0};
    core::Vector3Double rowTwo{0.0, 0.0, 1.0};
};

struct NonicFadeDerivatives {
    double value = 0.0;
    double firstDerivative = 0.0;
    double secondDerivative = 0.0;
};

struct RotatedPotentialSample {
    double potentialValue = 0.0;
    double dimensionlessSurfaceLaplacian = 0.0;
    double dimensionlessTangentSlope = 0.0;
    core::Vector3Double worldTangentGradient{};
    OrthogonalMatrixThreeByThree rotationMatrix{};
    double hessianXX = 0.0;
    double hessianYY = 0.0;
    double hessianZZ = 0.0;
    double hessianXY = 0.0;
    double hessianXZ = 0.0;
    double hessianYZ = 0.0;
};

[[nodiscard]] inline double sanitizeFiniteScalar(double rawValue, double fallbackValue = 0.0) noexcept {
    return std::isfinite(rawValue) ? rawValue : fallbackValue;
}

[[nodiscard]] inline double sanitizeNonNegativeScalar(double rawValue) noexcept {
    return (std::isfinite(rawValue) && rawValue > 0.0) ? rawValue : 0.0;
}

[[nodiscard]] inline double sanitizeUnitScalar(double rawValue) noexcept {
    return std::isfinite(rawValue) ? std::clamp(rawValue, 0.0, 1.0) : 0.0;
}

[[nodiscard]] inline double evaluateSmoothStep(double lowerEdge, double upperEdge, double sampleValue) noexcept {
    if (!std::isfinite(sampleValue)) {
        return 0.0;
    }
    const double span = upperEdge - lowerEdge;
    if (!(span > 0.0)) {
        return sampleValue >= upperEdge ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((sampleValue - lowerEdge) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] inline double evaluateSubmergedAttenuation(double waterDepthMeters) noexcept {
    const double clampedDepthMeters = sanitizeNonNegativeScalar(waterDepthMeters);
    return 1.0 - evaluateSmoothStep(shallowSubmergedFadeStartMeters, deepSubmergedCutoffMeters, clampedDepthMeters);
}

[[nodiscard]] inline std::uint64_t mixDeterministicSeedBits(std::uint64_t rawState) noexcept {
    std::uint64_t state = rawState + 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline double convertHashToUnit(std::uint64_t hashBits) noexcept {
    constexpr double inverseMantissaScale = 1.0 / 9'007'199'254'740'992.0; // 2^-53
    return static_cast<double>(hashBits >> 11U) * inverseMantissaScale;
}

[[nodiscard]] inline double convertHashToSignedUnit(std::uint64_t hashBits) noexcept {
    return 2.0 * convertHashToUnit(hashBits) - 1.0;
}

[[nodiscard]] inline std::uint64_t hashThreeDimensionalLatticeNode(std::int64_t latticeIndexX,
                                                                   std::int64_t latticeIndexY,
                                                                   std::int64_t latticeIndexZ,
                                                                   std::uint64_t octaveSeed) noexcept {
    const std::uint64_t termX = static_cast<std::uint64_t>(latticeIndexX) * 0xD6E8FEB86659FD93ULL;
    const std::uint64_t termY = static_cast<std::uint64_t>(latticeIndexY) * 0xA5A3564E27F8862DULL;
    const std::uint64_t termZ = static_cast<std::uint64_t>(latticeIndexZ) * 0x9E3779B97F4A7C15ULL;
    return mixDeterministicSeedBits(octaveSeed ^ termX ^ (termY << 1U) ^ (termZ << 2U));
}

[[nodiscard]] inline core::Vector3Double resolveSurfaceUnitNormal(
    const core::Vector3Double& candidateNormal, const core::Vector3Double& surfacePointMeters) noexcept {
    if (core::finitePosition(candidateNormal)) {
        const double normalLength = core::computeVectorLength(candidateNormal);
        if (normalLength > 1.0e-12) {
            return core::scaleVector(candidateNormal, 1.0 / normalLength);
        }
    }
    if (core::finitePosition(surfacePointMeters)) {
        const double pointLength = core::computeVectorLength(surfacePointMeters);
        if (pointLength > 1.0e-12) {
            return core::scaleVector(surfacePointMeters, 1.0 / pointLength);
        }
    }
    return core::Vector3Double{0.0, 1.0, 0.0};
}

[[nodiscard]] inline core::Vector3Double projectTangentUnitVector(const core::Vector3Double& rawVector,
                                                                  const core::Vector3Double& unitNormal,
                                                                  bool& validOut) noexcept {
    validOut = false;
    if (!core::finitePosition(rawVector)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    const core::Vector3Double tangent =
        core::subtractVectors(rawVector, core::scaleVector(unitNormal, core::computeDotProduct(rawVector, unitNormal)));
    const double tangentLength = core::computeVectorLength(tangent);
    if (!(tangentLength > 1.0e-12)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    validOut = true;
    return core::scaleVector(tangent, 1.0 / tangentLength);
}

[[nodiscard]] inline core::Vector3Double rotateUnitTangentAroundNormal(const core::Vector3Double& unitTangent,
                                                                       const core::Vector3Double& unitNormal,
                                                                       double rotationAngleRadians) noexcept {
    const double cosineAngle = std::cos(rotationAngleRadians);
    const double sineAngle = std::sin(rotationAngleRadians);
    const core::Vector3Double perpendicularTangent = core::computeCrossProduct(unitNormal, unitTangent);
    const core::Vector3Double rotated = core::addVectors(core::scaleVector(unitTangent, cosineAngle),
                                                         core::scaleVector(perpendicularTangent, sineAngle));
    bool valid = false;
    const core::Vector3Double normalized = projectTangentUnitVector(rotated, unitNormal, valid);
    return valid ? normalized : unitTangent;
}

[[nodiscard]] inline OrthogonalMatrixThreeByThree buildDeterministicRotationMatrix(std::uint64_t planetSeed,
                                                                                   std::uint64_t domainSalt) noexcept {
    const std::uint64_t seedZero = mixDeterministicSeedBits(planetSeed ^ domainSalt);
    const std::uint64_t seedOne = mixDeterministicSeedBits(seedZero ^ 0x517CC1B727220A95ULL);
    const std::uint64_t seedTwo = mixDeterministicSeedBits(seedOne ^ 0x2545F4914F6CDD1DULL);
    const std::uint64_t seedThree = mixDeterministicSeedBits(seedTwo ^ 0x94D049BB133111EBULL);

    double componentW = convertHashToSignedUnit(seedZero);
    double componentX = convertHashToSignedUnit(seedOne);
    double componentY = convertHashToSignedUnit(seedTwo);
    double componentZ = convertHashToSignedUnit(seedThree);
    const double squaredLength =
        componentW * componentW + componentX * componentX + componentY * componentY + componentZ * componentZ;
    if (!(squaredLength > 1.0e-9)) {
        return OrthogonalMatrixThreeByThree{};
    }
    const double inverseLength = 1.0 / std::sqrt(squaredLength);
    componentW *= inverseLength;
    componentX *= inverseLength;
    componentY *= inverseLength;
    componentZ *= inverseLength;

    return OrthogonalMatrixThreeByThree{
        .rowZero = {1.0 - 2.0 * (componentY * componentY + componentZ * componentZ),
                    2.0 * (componentX * componentY - componentW * componentZ),
                    2.0 * (componentX * componentZ + componentW * componentY)},
        .rowOne = {2.0 * (componentX * componentY + componentW * componentZ),
                   1.0 - 2.0 * (componentX * componentX + componentZ * componentZ),
                   2.0 * (componentY * componentZ - componentW * componentX)},
        .rowTwo = {2.0 * (componentX * componentZ - componentW * componentY),
                   2.0 * (componentY * componentZ + componentW * componentX),
                   1.0 - 2.0 * (componentX * componentX + componentY * componentY)},
    };
}

[[nodiscard]] inline core::Vector3Double multiplyMatrixVector(const OrthogonalMatrixThreeByThree& matrix,
                                                              const core::Vector3Double& vector) noexcept {
    return core::Vector3Double{
        core::computeDotProduct(matrix.rowZero, vector),
        core::computeDotProduct(matrix.rowOne, vector),
        core::computeDotProduct(matrix.rowTwo, vector),
    };
}

[[nodiscard]] inline core::Vector3Double multiplyTransposedMatrixVector(const OrthogonalMatrixThreeByThree& matrix,
                                                                        const core::Vector3Double& vector) noexcept {
    return core::Vector3Double{
        matrix.rowZero.coordinateX * vector.coordinateX + matrix.rowOne.coordinateX * vector.coordinateY +
            matrix.rowTwo.coordinateX * vector.coordinateZ,
        matrix.rowZero.coordinateY * vector.coordinateX + matrix.rowOne.coordinateY * vector.coordinateY +
            matrix.rowTwo.coordinateY * vector.coordinateZ,
        matrix.rowZero.coordinateZ * vector.coordinateX + matrix.rowOne.coordinateZ * vector.coordinateY +
            matrix.rowTwo.coordinateZ * vector.coordinateZ,
    };
}

// Degree-9 nonic Hermite fade: C^4 value, C^3 first derivative, and C^2 second derivative across lattice boundaries.
[[nodiscard]] inline NonicFadeDerivatives evaluateNonicFade(double fraction) noexcept {
    const double clamped = std::clamp(fraction, 0.0, 1.0);
    const double complement = 1.0 - clamped;
    const double clampedSquared = clamped * clamped;
    const double clampedCubed = clampedSquared * clamped;
    const double clampedFourth = clampedSquared * clampedSquared;
    const double complementCubed = complement * complement * complement;
    const double complementFourth = complementCubed * complement;
    return NonicFadeDerivatives{
        .value = clampedFourth * clamped *
                 (126.0 + clamped * (-420.0 + clamped * (540.0 + clamped * (-315.0 + 70.0 * clamped)))),
        .firstDerivative = 630.0 * clampedFourth * complementFourth,
        .secondDerivative = 2'520.0 * clampedCubed * complementCubed * (1.0 - 2.0 * clamped),
    };
}

// Evaluates a seed-rotated C^4 3D potential along with its exact analytical spherical surface Laplacian (strictly
// zero-mean over the sphere by Gauss's Divergence Theorem), tangent slope magnitude, and directional Hessian.
[[nodiscard]] inline RotatedPotentialSample evaluateRotatedNonicPotential(const core::Vector3Double& surfacePointMeters,
                                                                          const core::Vector3Double& unitNormal,
                                                                          double wavelengthMeters,
                                                                          std::uint64_t planetSeed,
                                                                          std::uint64_t domainSalt) noexcept {
    RotatedPotentialSample sample{};
    if (!(wavelengthMeters > 1.0e-6) || !core::finitePosition(surfacePointMeters)) {
        return sample;
    }

    const OrthogonalMatrixThreeByThree rotationMatrix = buildDeterministicRotationMatrix(planetSeed, domainSalt);
    const core::Vector3Double rotatedPointMeters = multiplyMatrixVector(rotationMatrix, surfacePointMeters);
    const core::Vector3Double rotatedNormal = multiplyMatrixVector(rotationMatrix, unitNormal);
    const double inverseWavelength = 1.0 / wavelengthMeters;

    const double scaledX = rotatedPointMeters.coordinateX * inverseWavelength;
    const double scaledY = rotatedPointMeters.coordinateY * inverseWavelength;
    const double scaledZ = rotatedPointMeters.coordinateZ * inverseWavelength;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto baseIndexX = static_cast<std::int64_t>(floorX);
    const auto baseIndexY = static_cast<std::int64_t>(floorY);
    const auto baseIndexZ = static_cast<std::int64_t>(floorZ);

    const NonicFadeDerivatives fadeX = evaluateNonicFade(scaledX - floorX);
    const NonicFadeDerivatives fadeY = evaluateNonicFade(scaledY - floorY);
    const NonicFadeDerivatives fadeZ = evaluateNonicFade(scaledZ - floorZ);

    const std::uint64_t octaveSeed = mixDeterministicSeedBits(planetSeed ^ (domainSalt * 0x9E3779B97F4A7C15ULL));
    const auto cornerScalar = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return convertHashToSignedUnit(hashThreeDimensionalLatticeNode(baseIndexX + offsetX, baseIndexY + offsetY,
                                                                       baseIndexZ + offsetZ, octaveSeed));
    };

    const double corner000 = cornerScalar(0, 0, 0);
    const double corner100 = cornerScalar(1, 0, 0);
    const double corner010 = cornerScalar(0, 1, 0);
    const double corner110 = cornerScalar(1, 1, 0);
    const double corner001 = cornerScalar(0, 0, 1);
    const double corner101 = cornerScalar(1, 0, 1);
    const double corner011 = cornerScalar(0, 1, 1);
    const double corner111 = cornerScalar(1, 1, 1);

    const double deltaX00 = corner100 - corner000;
    const double deltaX10 = corner110 - corner010;
    const double deltaX01 = corner101 - corner001;
    const double deltaX11 = corner111 - corner011;

    const double blendX00 = corner000 + fadeX.value * deltaX00;
    const double blendX10 = corner010 + fadeX.value * deltaX10;
    const double blendX01 = corner001 + fadeX.value * deltaX01;
    const double blendX11 = corner011 + fadeX.value * deltaX11;

    const double blendXY0 = blendX00 + fadeY.value * (blendX10 - blendX00);
    const double blendXY1 = blendX01 + fadeY.value * (blendX11 - blendX01);
    const double gradientX0 = (deltaX00 + fadeY.value * (deltaX10 - deltaX00)) * fadeX.firstDerivative;
    const double gradientX1 = (deltaX01 + fadeY.value * (deltaX11 - deltaX01)) * fadeX.firstDerivative;
    const double gradientY0 = (blendX10 - blendX00) * fadeY.firstDerivative;
    const double gradientY1 = (blendX11 - blendX01) * fadeY.firstDerivative;

    const double hessianXX0 = (deltaX00 + fadeY.value * (deltaX10 - deltaX00)) * fadeX.secondDerivative;
    const double hessianXX1 = (deltaX01 + fadeY.value * (deltaX11 - deltaX01)) * fadeX.secondDerivative;
    const double hessianYY0 = (blendX10 - blendX00) * fadeY.secondDerivative;
    const double hessianYY1 = (blendX11 - blendX01) * fadeY.secondDerivative;
    const double hessianXY0 = (deltaX10 - deltaX00) * fadeX.firstDerivative * fadeY.firstDerivative;
    const double hessianXY1 = (deltaX11 - deltaX01) * fadeX.firstDerivative * fadeY.firstDerivative;

    const core::Vector3Double dimensionlessGradient{
        gradientX0 + fadeZ.value * (gradientX1 - gradientX0),
        gradientY0 + fadeZ.value * (gradientY1 - gradientY0),
        (blendXY1 - blendXY0) * fadeZ.firstDerivative,
    };

    const double hessianXX = hessianXX0 + fadeZ.value * (hessianXX1 - hessianXX0);
    const double hessianYY = hessianYY0 + fadeZ.value * (hessianYY1 - hessianYY0);
    const double hessianZZ = (blendXY1 - blendXY0) * fadeZ.secondDerivative;
    const double hessianXY = hessianXY0 + fadeZ.value * (hessianXY1 - hessianXY0);
    const double hessianXZ = (gradientX1 - gradientX0) * fadeZ.firstDerivative;
    const double hessianYZ = (gradientY1 - gradientY0) * fadeZ.firstDerivative;

    const double normalHessianQuadratic = rotatedNormal.coordinateX * rotatedNormal.coordinateX * hessianXX +
                                          rotatedNormal.coordinateY * rotatedNormal.coordinateY * hessianYY +
                                          rotatedNormal.coordinateZ * rotatedNormal.coordinateZ * hessianZZ +
                                          2.0 * (rotatedNormal.coordinateX * rotatedNormal.coordinateY * hessianXY +
                                                 rotatedNormal.coordinateX * rotatedNormal.coordinateZ * hessianXZ +
                                                 rotatedNormal.coordinateY * rotatedNormal.coordinateZ * hessianYZ);
    const double normalGradientDot = core::computeDotProduct(rotatedNormal, dimensionlessGradient);
    const double sphereRadiusMeters = core::computeVectorLength(surfacePointMeters);
    const double curvatureCorrection =
        sphereRadiusMeters > 1.0 ? ((2.0 * wavelengthMeters / sphereRadiusMeters) * normalGradientDot) : 0.0;

    const double squaredGradientMagnitude = core::computeDotProduct(dimensionlessGradient, dimensionlessGradient);
    const core::Vector3Double worldGradient =
        core::scaleVector(multiplyTransposedMatrixVector(rotationMatrix, dimensionlessGradient), inverseWavelength);
    const core::Vector3Double worldTangentGradient = core::subtractVectors(
        worldGradient, core::scaleVector(unitNormal, core::computeDotProduct(worldGradient, unitNormal)));

    sample.potentialValue = blendXY0 + fadeZ.value * (blendXY1 - blendXY0);
    sample.dimensionlessSurfaceLaplacian =
        (hessianXX + hessianYY + hessianZZ) - normalHessianQuadratic - curvatureCorrection;
    sample.dimensionlessTangentSlope =
        std::sqrt(std::max(0.0, squaredGradientMagnitude - normalGradientDot * normalGradientDot));
    sample.worldTangentGradient = worldTangentGradient;
    sample.rotationMatrix = rotationMatrix;
    sample.hessianXX = hessianXX;
    sample.hessianYY = hessianYY;
    sample.hessianZZ = hessianZZ;
    sample.hessianXY = hessianXY;
    sample.hessianXZ = hessianXZ;
    sample.hessianYZ = hessianYZ;
    return sample;
}

[[nodiscard]] inline double evaluateDirectionalConvexity(const RotatedPotentialSample& sample,
                                                         const core::Vector3Double& worldUnitDirection) noexcept {
    const core::Vector3Double rotatedDirection = multiplyMatrixVector(sample.rotationMatrix, worldUnitDirection);
    const double quadraticForm = rotatedDirection.coordinateX * rotatedDirection.coordinateX * sample.hessianXX +
                                 rotatedDirection.coordinateY * rotatedDirection.coordinateY * sample.hessianYY +
                                 rotatedDirection.coordinateZ * rotatedDirection.coordinateZ * sample.hessianZZ +
                                 2.0 * (rotatedDirection.coordinateX * rotatedDirection.coordinateY * sample.hessianXY +
                                        rotatedDirection.coordinateX * rotatedDirection.coordinateZ * sample.hessianXZ +
                                        rotatedDirection.coordinateY * rotatedDirection.coordinateZ * sample.hessianYZ);
    return -quadraticForm;
}

} // namespace derivean::engine::multiscaleField::detail
