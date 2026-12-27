#pragma once

#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic {

[[nodiscard]] inline std::uint64_t mixVolcanicAttributeHash(std::uint64_t cellHash, std::uint64_t salt) noexcept {
    std::uint64_t value = cellHash ^ salt;
    value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31U);
}

[[nodiscard]] inline DualScalar dotTangentVectors(const WarpedSpatialPoint& first,
                                                  const WarpedSpatialPoint& second) noexcept {
    return {glm::dot(first.value, second.value),
            {glm::dot(first.eastDerivative, second.value) + glm::dot(first.value, second.eastDerivative),
             glm::dot(first.northDerivative, second.value) + glm::dot(first.value, second.northDerivative)}};
}

[[nodiscard]] inline DualScalar dotWithConstantDirection(const WarpedSpatialPoint& vector,
                                                         const glm::dvec3& constantDirection) noexcept {
    return {glm::dot(vector.value, constantDirection),
            {glm::dot(vector.eastDerivative, constantDirection), glm::dot(vector.northDerivative, constantDirection)}};
}

[[nodiscard]] inline DualScalar evaluateRegularizedSquareRoot(DualScalar squaredValue,
                                                              double regularizationSquaredMeters) noexcept {
    const double root = std::sqrt(std::max(0.0, squaredValue.value) + regularizationSquaredMeters);
    return {root, (0.5 / root) * squaredValue.gradientEastNorth};
}

[[nodiscard]] inline DualScalar evaluateReciprocalScalar(DualScalar operand) noexcept {
    const double inverse = 1.0 / operand.value;
    return {inverse, (-inverse * inverse) * operand.gradientEastNorth};
}

[[nodiscard]] inline WarpedSpatialPoint scaleShiftedRadialPoint(const WarpedSpatialPoint& radialUnit,
                                                                double angularFrequency, double noiseOffset) noexcept {
    return {radialUnit.value * angularFrequency + glm::dvec3{noiseOffset}, radialUnit.eastDerivative * angularFrequency,
            radialUnit.northDerivative * angularFrequency};
}

[[nodiscard]] inline glm::dvec3 buildConstantVentBreachDirection(const glm::dvec3& centerMeters,
                                                                 std::uint64_t attributeHash) noexcept {
    const glm::dvec3 centerNormal = centerMeters / std::max(glm::length(centerMeters), 1.0);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    computeSphericalEastNorthAxes(centerNormal, eastAxis, northAxis);
    const double azimuthRadians = extractHashUnitFloat(attributeHash, 32U) * (2.0 * std::numbers::pi);
    return std::cos(azimuthRadians) * eastAxis + std::sin(azimuthRadians) * northAxis;
}

struct VolcanicTectonicContext {
    WarpedSpatialPoint strikeAxis{};
    WarpedSpatialPoint crossStrikeAxis{};
    WarpedSpatialPoint downhillDirection{};
    DualScalar effectiveCoherence{};
    DualScalar downhillWeight{};
    double tectonicActivity = 0.0;
};

[[nodiscard]] inline VolcanicTectonicContext buildVolcanicTectonicContext(
    const GlacialAndVolcanicReliefQuery& query, const analyticalRelief::SphericalTangentFrame& frame) noexcept {
    using namespace analyticalRelief;
    namespace constants = surfaceExplorer::glacialVolcanic;
    const auto safeDouble = [](float value, double fallback) noexcept {
        return std::isfinite(value) ? static_cast<double>(value) : fallback;
    };
    const glm::dvec2 rawStrike{safeDouble(query.processSample.principalStrikeEast, 1.0),
                               safeDouble(query.processSample.principalStrikeNorth, 0.0)};
    const double strikeSquared = glm::dot(rawStrike, rawStrike);
    const glm::dvec2 strikeUnit =
        strikeSquared > 1.0e-18 ? rawStrike * (1.0 / std::sqrt(strikeSquared)) : glm::dvec2{1.0, 0.0};
    const double coherenceGate =
        smoothStep(constants::volcanicStrikeCoherenceLowerThreshold, constants::volcanicStrikeCoherenceUpperThreshold,
                   std::clamp(safeDouble(query.processSample.principalStrikeCoherence, 0.0), 0.0, 1.0));
    const glm::dvec2 macroGradient{safeDouble(query.processSample.topographicGradientEast, 0.0),
                                   safeDouble(query.processSample.topographicGradientNorth, 0.0)};
    const double gradientMagnitude = glm::length(macroGradient);
    const double downhillRamp = smoothStep(constants::volcanicDownhillSlopeLowerGradient,
                                           constants::volcanicDownhillSlopeUpperGradient, gradientMagnitude);
    const glm::dvec2 downhillUnit =
        gradientMagnitude > 1.0e-12 ? (-macroGradient / gradientMagnitude) : glm::dvec2{1.0, 0.0};
    const double damage =
        std::max(std::clamp(safeDouble(query.processSample.brittleDamage, 0.0), 0.0, 1.0),
                 std::clamp(safeDouble(query.processSample.maximumIncidentEdgeDamage, 0.0), 0.0, 1.0));
    const double strainRate = std::abs(safeDouble(query.processSample.signedConvergencePerSecond, 0.0)) +
                              std::abs(safeDouble(query.processSample.deviatoricShearRatePerSecond, 0.0));
    return {
        .strikeAxis = frame.tangentVector(strikeUnit.x, strikeUnit.y),
        .crossStrikeAxis = frame.tangentVector(strikeUnit.y, -strikeUnit.x),
        .downhillDirection = frame.tangentVector(downhillUnit.x, downhillUnit.y),
        .effectiveCoherence = {coherenceGate * frame.polarDirectionGate,
                               {0.0, coherenceGate * frame.polarDirectionGateNorthSlope}},
        .downhillWeight = {downhillRamp * frame.polarDirectionGate,
                           {0.0, downhillRamp * frame.polarDirectionGateNorthSlope}},
        .tectonicActivity = std::clamp(0.60 * damage + 0.40 * smoothStep(1.0e-16, 2.0e-15, strainRate), 0.0, 1.0),
    };
}

// Visits only sparsely occupied macro-spaced sphere-shell volcanic vent candidates, rejecting unoccupied cells with
// integer hashing before any geometry work while maintaining smooth C^1/C^2 compact support on the sphere.
template <typename Visitor>
inline void forEachSparseVolcanicVentCenter(const glm::dvec3& worldPositionMeters, double spacingMeters,
                                            double planetRadiusMeters, std::uint64_t latticeSeed,
                                            std::uint64_t attributeSalt, double occupancyProbability,
                                            Visitor&& visitor) noexcept {
    namespace constants = surfaceExplorer::glacialVolcanic;
    const glm::dvec3 scaled = worldPositionMeters * (1.0 / spacingMeters);
    const auto baseX = static_cast<std::int64_t>(std::floor(scaled.x));
    const auto baseY = static_cast<std::int64_t>(std::floor(scaled.y));
    const auto baseZ = static_cast<std::int64_t>(std::floor(scaled.z));
    const double maximumShellOffset = spacingMeters * constants::latticeShellHalfThicknessRatio;
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashLatticeCellThreeDimensional(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, latticeSeed);
                const std::uint64_t attributeHash = mixVolcanicAttributeHash(cellHash, attributeSalt);
                const double occupancyRoll = extractHashUnitFloat(attributeHash, 0U);
                if (occupancyRoll >= occupancyProbability) {
                    continue;
                }
                const glm::dvec3 rawPosition{(static_cast<double>(baseX + offsetX) + constants::latticeJitterMinimum +
                                              constants::latticeJitterSpan * extractHashUnitFloat(cellHash, 0U)) *
                                                 spacingMeters,
                                             (static_cast<double>(baseY + offsetY) + constants::latticeJitterMinimum +
                                              constants::latticeJitterSpan * extractHashUnitFloat(cellHash, 16U)) *
                                                 spacingMeters,
                                             (static_cast<double>(baseZ + offsetZ) + constants::latticeJitterMinimum +
                                              constants::latticeJitterSpan * extractHashUnitFloat(cellHash, 32U)) *
                                                 spacingMeters};
                const double radialDistance = glm::length(rawPosition);
                if (!(radialDistance > 1.0) || std::abs(radialDistance - planetRadiusMeters) > maximumShellOffset) {
                    continue;
                }
                const double occupancyWeight = analyticalRelief::smoothStep(0.0, constants::volcanicOccupancyFadeWidth,
                                                                            occupancyProbability - occupancyRoll);
                if (occupancyWeight > 0.0) {
                    visitor(rawPosition * (planetRadiusMeters / radialDistance), attributeHash, occupancyWeight);
                }
            }
        }
    }
}

struct AnisotropicVentFootprint {
    bool valid = false;
    bool insideEdifice = false;
    DualScalar radialEnvelope{};
    DualScalar flexuralMoatRing{};
    DualScalar normalizedAnisotropicSquared{};
    DualScalar regularizedAnisotropicDistance{};
    DualScalar normalizedRadius{};
    WarpedSpatialPoint radialUnit{};
    DualScalar sectorBreachMask{};
};

[[nodiscard]] inline AnisotropicVentFootprint evaluateAnisotropicVentFootprint(
    const VolcanicTectonicContext& context, const WarpedSpatialPoint& worldPoint, const glm::dvec3& centerMeters,
    std::uint64_t attributeHash, double baseRadiusMeters, double minimumAspectRatio, double aspectRatioSpan,
    double regularizationMeters, double flexuralMoatRadiusScale = 1.0) noexcept {
    using namespace analyticalRelief;
    namespace constants = surfaceExplorer::glacialVolcanic;
    const double targetAspectRatio = minimumAspectRatio + aspectRatioSpan * extractHashUnitFloat(attributeHash, 16U);
    const DualScalar aspectRatio = (targetAspectRatio - 1.0) * context.effectiveCoherence + 1.0;
    const double safeMoatRadiusScale = std::max(flexuralMoatRadiusScale, 1.0);
    const double moatSupportSquaredScale = safeMoatRadiusScale * safeMoatRadiusScale;
    const glm::dvec3 offset = worldPoint.value - centerMeters;
    const double squaredDistance = glm::dot(offset, offset);
    if (squaredDistance >= baseRadiusMeters * baseRadiusMeters * aspectRatio.value * moatSupportSquaredScale) {
        return {};
    }
    const DualScalar chordSquared{
        squaredDistance,
        {2.0 * glm::dot(offset, worldPoint.eastDerivative), 2.0 * glm::dot(offset, worldPoint.northDerivative)}};
    const WarpedSpatialPoint offsetPoint{offset, worldPoint.eastDerivative, worldPoint.northDerivative};
    const DualScalar alongStrike = dotTangentVectors(offsetPoint, context.strikeAxis);
    const DualScalar crossStrike = dotTangentVectors(offsetPoint, context.crossStrikeAxis);
    const DualScalar inverseAspect = evaluateReciprocalScalar(aspectRatio);
    const DualScalar anisotropicSquared = chordSquared + (inverseAspect + (-1.0)) * (alongStrike * alongStrike) +
                                          (aspectRatio + (-1.0)) * (crossStrike * crossStrike);
    const double inverseBaseRadius = 1.0 / baseRadiusMeters;
    const DualScalar normalizedAnisotropicSquared = (inverseBaseRadius * inverseBaseRadius) * anisotropicSquared;
    if (normalizedAnisotropicSquared.value >= moatSupportSquaredScale) {
        return {};
    }
    const DualScalar moatNormalizedSquared = (1.0 / moatSupportSquaredScale) * normalizedAnisotropicSquared;
    const DualScalar flexuralMoatRing =
        safeMoatRadiusScale > 1.0 ? (moatNormalizedSquared * evaluateCompactQuinticDecay(moatNormalizedSquared))
                                  : DualScalar{};
    const bool insideEdifice = normalizedAnisotropicSquared.value < 1.0;
    if (!insideEdifice) {
        return {.valid = true,
                .insideEdifice = false,
                .flexuralMoatRing = flexuralMoatRing,
                .normalizedAnisotropicSquared = normalizedAnisotropicSquared};
    }
    const DualScalar regularizedAnisotropicDistance =
        evaluateRegularizedSquareRoot(anisotropicSquared, regularizationMeters * regularizationMeters);
    const DualScalar normalizedRadius = inverseBaseRadius * regularizedAnisotropicDistance;
    DualScalar rawRegularizedDistance{};
    const WarpedSpatialPoint radialUnit =
        buildRadialUnitDirection(worldPoint, centerMeters, regularizationMeters, rawRegularizedDistance);
    const glm::dvec3 constantBreachDirection = buildConstantVentBreachDirection(centerMeters, attributeHash);
    DualScalar angularBreach =
        smoothStep(constants::volcanicBreachAlignmentLowerCosine, constants::volcanicBreachAlignmentUpperCosine,
                   dotWithConstantDirection(radialUnit, constantBreachDirection));
    if (context.downhillWeight.value > 0.0) {
        const DualScalar downhillBreach =
            smoothStep(constants::volcanicBreachAlignmentLowerCosine, constants::volcanicBreachAlignmentUpperCosine,
                       dotTangentVectors(radialUnit, context.downhillDirection));
        angularBreach = (1.0 - context.downhillWeight) * angularBreach + context.downhillWeight * downhillBreach;
    }
    const DualScalar radialBreachMask =
        smoothStep(0.06, 0.22, normalizedRadius) * (1.0 - smoothStep(0.68, 0.94, normalizedRadius));
    return {.valid = true,
            .insideEdifice = true,
            .radialEnvelope = evaluateCompactQuinticDecay(normalizedAnisotropicSquared),
            .flexuralMoatRing = flexuralMoatRing,
            .normalizedAnisotropicSquared = normalizedAnisotropicSquared,
            .regularizedAnisotropicDistance = regularizedAnisotropicDistance,
            .normalizedRadius = normalizedRadius,
            .radialUnit = radialUnit,
            .sectorBreachMask = radialBreachMask * angularBreach};
}

} // namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic
