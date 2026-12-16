// Cohesive world-fixed 3D crustal rock-strength and foliation heterogeneity field (~340 lines): deterministic,
// non-periodic C^2 quintic-Hermite spherical gradient noise (zero periodic waves, zero cube-face or grid alignment)
// feeding multi-scale cohesion & strike-curvature heterogeneity directly into Stage A/B/C PDE solvers (Scholz 2002;
// Buck 1991; Bercovici & Ricard 2014).
#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

struct SeededRotationMatrix3D {
    core::Vector3Double rowX{1.0, 0.0, 0.0};
    core::Vector3Double rowY{0.0, 1.0, 0.0};
    core::Vector3Double rowZ{0.0, 0.0, 1.0};
};

struct CrustalFabricBasisSet {
    std::uint64_t macroSeed = 0U;
    std::uint64_t mesoSeed = 0U;
    std::uint64_t relaySeed = 0U;
    std::uint64_t microSeed = 0U;
    SeededRotationMatrix3D macroRotation{};
    SeededRotationMatrix3D mesoRotation{};
    SeededRotationMatrix3D relayRotation{};
    SeededRotationMatrix3D microRotation{};
};

struct GradientNoiseSample3D {
    double value = 0.0;
    core::Vector3Double gradient3D{0.0, 0.0, 0.0};
};

struct CrustalFabricHeterogeneitySample {
    double macroFabricValue = 0.0;
    double mesoFabricValue = 0.0;
    double relayFabricValue = 0.0;
    core::Vector3Double macroGradient3D{0.0, 0.0, 0.0};
    core::Vector3Double relayGradient3D{0.0, 0.0, 0.0};
    double cohesionStrengthMultiplier = 1.0;
};

[[nodiscard]] inline std::uint64_t advanceFabricSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline double fabricHashToSignedUnitDouble(std::uint64_t hashBits) noexcept {
    return (static_cast<double>(hashBits >> 11U) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

[[nodiscard]] inline std::uint64_t resolveRegionalCrustFabricSeed(const RegionalCrustSourceView& sourceView) noexcept {
    if (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->bombardmentSeed != 0U) {
        return sourceView.impactCatalog->bombardmentSeed;
    }
    return sourceView.sourceRunIdentity * 0x9E3779B97F4A7C15ULL + 0x517CC1B727220A95ULL;
}

[[nodiscard]] inline SeededRotationMatrix3D buildSeededRotationMatrix3D(std::uint64_t rotationSeed) noexcept {
    const auto drawUnitVector = [&](std::uint64_t& stateInOut) noexcept -> core::Vector3Double {
        for (int attempt = 0; attempt < 8; ++attempt) {
            stateInOut = advanceFabricSplitMix64(stateInOut);
            const double componentX = fabricHashToSignedUnitDouble(stateInOut);
            stateInOut = advanceFabricSplitMix64(stateInOut);
            const double componentY = fabricHashToSignedUnitDouble(stateInOut);
            stateInOut = advanceFabricSplitMix64(stateInOut);
            const double componentZ = fabricHashToSignedUnitDouble(stateInOut);
            const core::Vector3Double candidate{componentX, componentY, componentZ};
            const double length = core::computeVectorLength(candidate);
            if (length > 0.25) {
                return core::scaleVector(candidate, 1.0 / length);
            }
        }
        return {0.5773502691896258, 0.5773502691896258, 0.5773502691896258};
    };

    std::uint64_t state = advanceFabricSplitMix64(rotationSeed);
    const core::Vector3Double firstAxis = drawUnitVector(state);
    core::Vector3Double secondCandidate = drawUnitVector(state);
    secondCandidate = core::subtractVectors(
        secondCandidate, core::scaleVector(firstAxis, core::computeDotProduct(secondCandidate, firstAxis)));
    double secondLength = core::computeVectorLength(secondCandidate);
    if (!(secondLength > 0.1)) {
        const core::Vector3Double fallbackReference = std::abs(firstAxis.coordinateX) < 0.8
                                                          ? core::Vector3Double{1.0, 0.0, 0.0}
                                                          : core::Vector3Double{0.0, 1.0, 0.0};
        secondCandidate = core::computeCrossProduct(firstAxis, fallbackReference);
        secondLength = core::computeVectorLength(secondCandidate);
    }
    const core::Vector3Double secondAxis = core::scaleVector(secondCandidate, 1.0 / secondLength);
    const core::Vector3Double thirdAxis = core::computeCrossProduct(firstAxis, secondAxis);
    return SeededRotationMatrix3D{.rowX = firstAxis, .rowY = secondAxis, .rowZ = thirdAxis};
}

[[nodiscard]] inline CrustalFabricBasisSet buildCrustalFabricBasisSet(std::uint64_t fabricSeed) noexcept {
    const std::uint64_t macroSeed = advanceFabricSplitMix64(fabricSeed ^ 0x4CF5AD432745937FULL);
    const std::uint64_t mesoSeed = advanceFabricSplitMix64(fabricSeed ^ 0xA24BAED4963EE407ULL);
    const std::uint64_t relaySeed = advanceFabricSplitMix64(fabricSeed ^ 0xD1B54A32D192ED03ULL);
    const std::uint64_t microSeed = advanceFabricSplitMix64(fabricSeed ^ 0x6C62272E07BB0142ULL);
    return CrustalFabricBasisSet{
        .macroSeed = macroSeed,
        .mesoSeed = mesoSeed,
        .relaySeed = relaySeed,
        .microSeed = microSeed,
        .macroRotation = buildSeededRotationMatrix3D(macroSeed),
        .mesoRotation = buildSeededRotationMatrix3D(mesoSeed),
        .relayRotation = buildSeededRotationMatrix3D(relaySeed),
        .microRotation = buildSeededRotationMatrix3D(microSeed),
    };
}

// 12 unit-length edge-midpoint gradient directions (Perlin 2002) scaled by 1/sqrt(2) for isotropic 3D gradient fields.
inline constexpr double inverseSquareRootTwoConstant = 0.70710678118654752440;
inline constexpr std::array<core::Vector3Double, 12U> latticeGradientDirections3D{{
    {+inverseSquareRootTwoConstant, +inverseSquareRootTwoConstant, 0.0},
    {-inverseSquareRootTwoConstant, +inverseSquareRootTwoConstant, 0.0},
    {+inverseSquareRootTwoConstant, -inverseSquareRootTwoConstant, 0.0},
    {-inverseSquareRootTwoConstant, -inverseSquareRootTwoConstant, 0.0},
    {+inverseSquareRootTwoConstant, 0.0, +inverseSquareRootTwoConstant},
    {-inverseSquareRootTwoConstant, 0.0, +inverseSquareRootTwoConstant},
    {+inverseSquareRootTwoConstant, 0.0, -inverseSquareRootTwoConstant},
    {-inverseSquareRootTwoConstant, 0.0, -inverseSquareRootTwoConstant},
    {0.0, +inverseSquareRootTwoConstant, +inverseSquareRootTwoConstant},
    {0.0, -inverseSquareRootTwoConstant, +inverseSquareRootTwoConstant},
    {0.0, +inverseSquareRootTwoConstant, -inverseSquareRootTwoConstant},
    {0.0, -inverseSquareRootTwoConstant, -inverseSquareRootTwoConstant},
}};

[[nodiscard]] inline const core::Vector3Double& hashLatticeGradient3D(std::uint64_t fieldSeed, std::int64_t latticeX,
                                                                      std::int64_t latticeY,
                                                                      std::int64_t latticeZ) noexcept {
    std::uint64_t mixed = fieldSeed ^ (static_cast<std::uint64_t>(latticeX) * 0x9E3779B97F4A7C15ULL) ^
                          (static_cast<std::uint64_t>(latticeY) * 0xBF58476D1CE4E5B9ULL) ^
                          (static_cast<std::uint64_t>(latticeZ) * 0x94D049BB133111EBULL);
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed ^= (mixed >> 31U);
    return latticeGradientDirections3D[static_cast<std::size_t>(mixed % 12U)];
}

// Evaluates C^2 quintic-Hermite 3D gradient noise in a seed-rotated world frame, returning scalar value in [-1, 1] and
// its exact analytical 3D spatial gradient in world coordinates (dimensionless per characteristic length scale).
[[nodiscard]] inline GradientNoiseSample3D evaluateRotatedSphericalGradientField3D(
    const core::Vector3Double& unitDirection, double planetRadiusMeters, double correlationLengthMeters,
    const SeededRotationMatrix3D& rotation, std::uint64_t fieldSeed) noexcept {
    const double coordinateScale = std::max(planetRadiusMeters, 1'000.0) / std::max(correlationLengthMeters, 1.0);
    const double scaledX = core::computeDotProduct(rotation.rowX, unitDirection) * coordinateScale;
    const double scaledY = core::computeDotProduct(rotation.rowY, unitDirection) * coordinateScale;
    const double scaledZ = core::computeDotProduct(rotation.rowZ, unitDirection) * coordinateScale;

    const std::int64_t cellX = static_cast<std::int64_t>(std::floor(scaledX));
    const std::int64_t cellY = static_cast<std::int64_t>(std::floor(scaledY));
    const std::int64_t cellZ = static_cast<std::int64_t>(std::floor(scaledZ));

    const double fractionX = scaledX - static_cast<double>(cellX);
    const double fractionY = scaledY - static_cast<double>(cellY);
    const double fractionZ = scaledZ - static_cast<double>(cellZ);

    const auto quinticFade = [](double coordinate) noexcept {
        return coordinate * coordinate * coordinate * (coordinate * (coordinate * 6.0 - 15.0) + 10.0);
    };
    const auto quinticFadeDerivative = [](double coordinate) noexcept {
        const double complement = coordinate - 1.0;
        return 30.0 * coordinate * coordinate * complement * complement;
    };

    const double fadeX = quinticFade(fractionX);
    const double fadeY = quinticFade(fractionY);
    const double fadeZ = quinticFade(fractionZ);
    const double derivativeFadeX = quinticFadeDerivative(fractionX);
    const double derivativeFadeY = quinticFadeDerivative(fractionY);
    const double derivativeFadeZ = quinticFadeDerivative(fractionZ);

    double accumulatedValue = 0.0;
    double localGradientX = 0.0;
    double localGradientY = 0.0;
    double localGradientZ = 0.0;

    for (int offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const double weightZ = offsetZ == 0 ? (1.0 - fadeZ) : fadeZ;
        const double derivativeWeightZ = offsetZ == 0 ? -derivativeFadeZ : derivativeFadeZ;
        const double deltaZ = fractionZ - static_cast<double>(offsetZ);
        for (int offsetY = 0; offsetY <= 1; ++offsetY) {
            const double weightY = offsetY == 0 ? (1.0 - fadeY) : fadeY;
            const double derivativeWeightY = offsetY == 0 ? -derivativeFadeY : derivativeFadeY;
            const double deltaY = fractionY - static_cast<double>(offsetY);
            for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                const double weightX = offsetX == 0 ? (1.0 - fadeX) : fadeX;
                const double derivativeWeightX = offsetX == 0 ? -derivativeFadeX : derivativeFadeX;
                const double deltaX = fractionX - static_cast<double>(offsetX);

                const auto& cornerGradient =
                    hashLatticeGradient3D(fieldSeed, cellX + offsetX, cellY + offsetY, cellZ + offsetZ);
                const double dotValue = cornerGradient.coordinateX * deltaX + cornerGradient.coordinateY * deltaY +
                                        cornerGradient.coordinateZ * deltaZ;
                const double weightYZ = weightY * weightZ;
                const double weightXZ = weightX * weightZ;
                const double weightXY = weightX * weightY;

                accumulatedValue += weightX * weightYZ * dotValue;
                localGradientX +=
                    derivativeWeightX * weightYZ * dotValue + weightX * weightYZ * cornerGradient.coordinateX;
                localGradientY +=
                    weightXZ * derivativeWeightY * dotValue + weightX * weightYZ * cornerGradient.coordinateY;
                localGradientZ +=
                    weightXY * derivativeWeightZ * dotValue + weightX * weightYZ * cornerGradient.coordinateZ;
            }
        }
    }

    // Scale to bounded ~[-1, 1] range (3D Perlin gradient field theoretical peak is ~0.707).
    constexpr double amplitudeNormalization = 1.35;
    const double normalizedValue = std::clamp(amplitudeNormalization * accumulatedValue, -1.0, 1.0);
    const core::Vector3Double worldGradient =
        core::addVectors(core::addVectors(core::scaleVector(rotation.rowX, amplitudeNormalization * localGradientX),
                                          core::scaleVector(rotation.rowY, amplitudeNormalization * localGradientY)),
                         core::scaleVector(rotation.rowZ, amplitudeNormalization * localGradientZ));
    return GradientNoiseSample3D{.value = normalizedValue, .gradient3D = worldGradient};
}

// Value-only evaluation of the exact same C^2 quintic-Hermite 3D gradient field (bit-exact with value returned by
// evaluateRotatedSphericalGradientField3D without computing unused spatial derivatives).
[[nodiscard]] inline double evaluateRotatedSphericalScalarField3D(const core::Vector3Double& unitDirection,
                                                                  double planetRadiusMeters,
                                                                  double correlationLengthMeters,
                                                                  const SeededRotationMatrix3D& rotation,
                                                                  std::uint64_t fieldSeed) noexcept {
    const double coordinateScale = std::max(planetRadiusMeters, 1'000.0) / std::max(correlationLengthMeters, 1.0);
    const double scaledX = core::computeDotProduct(rotation.rowX, unitDirection) * coordinateScale;
    const double scaledY = core::computeDotProduct(rotation.rowY, unitDirection) * coordinateScale;
    const double scaledZ = core::computeDotProduct(rotation.rowZ, unitDirection) * coordinateScale;

    const std::int64_t cellX = static_cast<std::int64_t>(std::floor(scaledX));
    const std::int64_t cellY = static_cast<std::int64_t>(std::floor(scaledY));
    const std::int64_t cellZ = static_cast<std::int64_t>(std::floor(scaledZ));

    const double fractionX = scaledX - static_cast<double>(cellX);
    const double fractionY = scaledY - static_cast<double>(cellY);
    const double fractionZ = scaledZ - static_cast<double>(cellZ);
    const auto quinticFade = [](double coordinate) noexcept {
        return coordinate * coordinate * coordinate * (coordinate * (coordinate * 6.0 - 15.0) + 10.0);
    };
    const double fadeX = quinticFade(fractionX);
    const double fadeY = quinticFade(fractionY);
    const double fadeZ = quinticFade(fractionZ);

    double accumulatedValue = 0.0;
    for (int offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const double weightZ = offsetZ == 0 ? (1.0 - fadeZ) : fadeZ;
        const double deltaZ = fractionZ - static_cast<double>(offsetZ);
        for (int offsetY = 0; offsetY <= 1; ++offsetY) {
            const double weightYZ = weightZ * (offsetY == 0 ? (1.0 - fadeY) : fadeY);
            const double deltaY = fractionY - static_cast<double>(offsetY);
            for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                const double weightX = offsetX == 0 ? (1.0 - fadeX) : fadeX;
                const double deltaX = fractionX - static_cast<double>(offsetX);
                const auto& cornerGradient =
                    hashLatticeGradient3D(fieldSeed, cellX + offsetX, cellY + offsetY, cellZ + offsetZ);
                const double dotValue = cornerGradient.coordinateX * deltaX + cornerGradient.coordinateY * deltaY +
                                        cornerGradient.coordinateZ * deltaZ;
                accumulatedValue += weightX * weightYZ * dotValue;
            }
        }
    }
    constexpr double amplitudeNormalization = 1.35;
    return std::clamp(amplitudeNormalization * accumulatedValue, -1.0, 1.0);
}

// Evaluates multi-scale Stage A crustal rock-strength heterogeneity (22 km macro suture foliation, 6.5 km mesoscale
// lithologic competence, and 11 km independent relay-ramp foliation) giving +/- 30% cohesion variation on PDE input.
[[nodiscard]] inline CrustalFabricHeterogeneitySample evaluateStageACrustalFabricHeterogeneity(
    const CrustalFabricBasisSet& basis, const core::Vector3Double& unitDirection, double planetRadiusMeters) noexcept {
    constexpr double macroCorrelationLengthMeters = 22'000.0;
    constexpr double mesoCorrelationLengthMeters = 6'500.0;
    constexpr double relayCorrelationLengthMeters = 11'000.0;

    const auto macroSample = evaluateRotatedSphericalGradientField3D(
        unitDirection, planetRadiusMeters, macroCorrelationLengthMeters, basis.macroRotation, basis.macroSeed);
    const double mesoValue = evaluateRotatedSphericalScalarField3D(
        unitDirection, planetRadiusMeters, mesoCorrelationLengthMeters, basis.mesoRotation, basis.mesoSeed);
    const auto relaySample = evaluateRotatedSphericalGradientField3D(
        unitDirection, planetRadiusMeters, relayCorrelationLengthMeters, basis.relayRotation, basis.relaySeed);

    const double strengthMultiplier = std::clamp(1.0 + 0.16 * macroSample.value + 0.15 * mesoValue, 0.68, 1.32);
    return CrustalFabricHeterogeneitySample{
        .macroFabricValue = macroSample.value,
        .mesoFabricValue = mesoValue,
        .relayFabricValue = relaySample.value,
        .macroGradient3D = macroSample.gradient3D,
        .relayGradient3D = relaySample.gradient3D,
        .cohesionStrengthMultiplier = strengthMultiplier,
    };
}

// Evaluates band-limited Stage A rock-strength heterogeneity multiplier (+/- 31% around 1.0) at 22 km macro + 6.5 km
// mesoscale correlation lengths for direct input to Stage A brittle yield, flexure, and Culmann cliff stability.
[[nodiscard]] inline double evaluateStageACrustalCohesionMultiplier(const CrustalFabricBasisSet& basis,
                                                                    const core::Vector3Double& unitDirection,
                                                                    double planetRadiusMeters) noexcept {
    constexpr double macroCorrelationLengthMeters = 22'000.0;
    constexpr double mesoCorrelationLengthMeters = 6'500.0;
    const double macroValue = evaluateRotatedSphericalScalarField3D(
        unitDirection, planetRadiusMeters, macroCorrelationLengthMeters, basis.macroRotation, basis.macroSeed);
    const double mesoValue = evaluateRotatedSphericalScalarField3D(
        unitDirection, planetRadiusMeters, mesoCorrelationLengthMeters, basis.mesoRotation, basis.mesoSeed);
    return std::clamp(1.0 + 0.16 * macroValue + 0.15 * mesoValue, 0.68, 1.32);
}

// Evaluates world-fixed Stage B / Stage C rock-strength heterogeneity multiplier (+/- 30% around 1.0) combining
// inherited mesoscale (6.5 km) and outcrop-scale (900 m) lithologic competence knots directly on PDE input.
[[nodiscard]] inline double evaluateStageBCrustalCohesionMultiplier(const CrustalFabricBasisSet& basis,
                                                                    const core::Vector3Double& unitDirection,
                                                                    double planetRadiusMeters) noexcept {
    constexpr double mesoCorrelationLengthMeters = 6'500.0;
    constexpr double microCorrelationLengthMeters = 900.0;
    const double mesoValue = evaluateRotatedSphericalScalarField3D(
        unitDirection, planetRadiusMeters, mesoCorrelationLengthMeters, basis.mesoRotation, basis.mesoSeed);
    const double microValue = evaluateRotatedSphericalScalarField3D(
        unitDirection, planetRadiusMeters, microCorrelationLengthMeters, basis.microRotation, basis.microSeed);
    return std::clamp(1.0 + 0.15 * mesoValue + 0.16 * microValue, 0.68, 1.32);
}

// Evaluates short-wavelength Stage B/C fracture-spur competence value in [-1, 1] at 240 m spur/couloir scale.
[[nodiscard]] inline double evaluateOutcropSpurCompetenceField(const CrustalFabricBasisSet& basis,
                                                               const core::Vector3Double& unitDirection,
                                                               double planetRadiusMeters) noexcept {
    constexpr double spurCorrelationLengthMeters = 240.0;
    return evaluateRotatedSphericalScalarField3D(unitDirection, planetRadiusMeters, spurCorrelationLengthMeters,
                                                 basis.microRotation, basis.microSeed ^ 0x9E3779B97F4A7C15ULL);
}

} // namespace derivean::engine::regionalCrustCascade
