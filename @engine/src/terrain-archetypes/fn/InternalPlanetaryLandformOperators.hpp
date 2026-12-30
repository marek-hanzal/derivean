#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/MacroLandformSlopeSample.hpp"
#include "terrain-archetypes/schema/PlanetaryTriplanarFrame.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 2 (Shared Landform Operator): resolves a finite positive planetary radius fallback from world context.
[[nodiscard]] inline double resolveSafePlanetRadiusMeters(const WorldArchetypeContext& worldContext) noexcept {
    return (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
               ? worldContext.planetRadiusMeters
               : defaultPlanetRadiusMeters;
}

// Layer 2 (Shared Landform Operator): extracts a sanitized planetary surface unit direction from a world query point.
[[nodiscard]] inline core::Vector3Double resolveQuerySurfaceUnitDirection(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext) noexcept {
    return sanitizeUnitDirectionVector(core::finitePosition(queryPositionMeters) &&
                                               core::computeVectorLength(queryPositionMeters) > 1.0
                                           ? queryPositionMeters
                                           : worldContext.unitDirection);
}

// Layer 2 (Shared Landform Operator): constructs a pole-free triplanar cube-face projection on an orthonormal basis.
[[nodiscard]] inline PlanetaryTriplanarFrame buildPlanetaryTriplanarFrame(
    const core::Vector3Double& unitDirection, const core::Vector3Double& sphereSurfaceMeters, double planetRadiusMeters,
    const std::array<core::Vector3Double, 3U>& basis, double transitionInnerMargin = 0.14,
    double transitionOuterMargin = 0.02) noexcept {
    const double coordinateZero = core::computeDotProduct(sphereSurfaceMeters, basis[0U]);
    const double coordinateOne = core::computeDotProduct(sphereSurfaceMeters, basis[1U]);
    const double coordinateTwo = core::computeDotProduct(sphereSurfaceMeters, basis[2U]);
    const double absoluteZero = std::abs(core::computeDotProduct(unitDirection, basis[0U]));
    const double absoluteOne = std::abs(core::computeDotProduct(unitDirection, basis[1U]));
    const double absoluteTwo = std::abs(core::computeDotProduct(unitDirection, basis[2U]));
    const double dominantProjection = std::max({absoluteZero, absoluteOne, absoluteTwo});

    return PlanetaryTriplanarFrame{
        .planetRadiusMeters = planetRadiusMeters,
        .sphereSurfaceMeters = sphereSurfaceMeters,
        .faceGates = {{
            evaluateHermiteSmoothStep(dominantProjection - transitionInnerMargin,
                                      dominantProjection - transitionOuterMargin, absoluteZero),
            evaluateHermiteSmoothStep(dominantProjection - transitionInnerMargin,
                                      dominantProjection - transitionOuterMargin, absoluteOne),
            evaluateHermiteSmoothStep(dominantProjection - transitionInnerMargin,
                                      dominantProjection - transitionOuterMargin, absoluteTwo),
        }},
        .faceCoordinates = {{
            {coordinateOne, coordinateTwo},
            {coordinateTwo, coordinateZero},
            {coordinateZero, coordinateOne},
        }},
        .faceAxisIndices = {{{1U, 2U}, {2U, 0U}, {0U, 1U}}},
    };
}

// Convenience overload computing planetRadiusMeters and sphereSurfaceMeters from worldContext.
[[nodiscard]] inline PlanetaryTriplanarFrame buildPlanetaryTriplanarFrame(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    const std::array<core::Vector3Double, 3U>& basis, double transitionInnerMargin = 0.14,
    double transitionOuterMargin = 0.02) noexcept {
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    return buildPlanetaryTriplanarFrame(unitDirection, sphereSurfaceMeters, planetRadiusMeters, basis,
                                        transitionInnerMargin, transitionOuterMargin);
}

// Layer 2 (Shared Landform Operator): wraps a 1D spatial coordinate into [-spacingMeters / 2, +spacingMeters / 2].
[[nodiscard]] inline double computePeriodicWrappedOffsetMeters(double coordinateMeters, double spacingMeters) noexcept {
    const double cycle = coordinateMeters / spacingMeters;
    return (cycle - std::floor(cycle + 0.5)) * spacingMeters;
}

// Layer 2 (Shared Landform Operator): evaluates a smooth C1 periodic watershed triangle ramp in [0, 1].
[[nodiscard]] inline double evaluateSmoothedWatershedRamp(double alongMeters, double phaseOffsetMeters,
                                                          double watershedPeriodMeters,
                                                          double& outWatershedPhase) noexcept {
    outWatershedPhase = wrapUnitIntervalPhase((alongMeters + phaseOffsetMeters) / watershedPeriodMeters);
    const double rawTriangle = 1.0 - 2.0 * std::abs(outWatershedPhase - 0.5);
    const double smoothedTriangle =
        evaluatePolynomialSmoothMinimum(evaluatePolynomialSmoothMaximum(rawTriangle, 0.08, 0.08), 0.92, 0.08);
    return std::clamp((smoothedTriangle - 0.08) / 0.84, 0.0, 1.0);
}

// Layer 2 (Shared Landform Operator): projects a world-space vector onto the local surface tangent plane and unitizes.
[[nodiscard]] inline glm::vec3 projectWorldVectorToSurfaceTangentUnit(const core::Vector3Double& unitDirection,
                                                                      const core::Vector3Double& worldVector) noexcept {
    const core::Vector3Double radialComponent =
        core::scaleVector(unitDirection, core::computeDotProduct(worldVector, unitDirection));
    const core::Vector3Double tangentVector = core::subtractVectors(worldVector, radialComponent);
    const double tangentLength = core::computeVectorLength(tangentVector);
    if (!(tangentLength > 1.0e-9)) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const double inverseLength = 1.0 / tangentLength;
    return glm::vec3{static_cast<float>(tangentVector.coordinateX * inverseLength),
                     static_cast<float>(tangentVector.coordinateY * inverseLength),
                     static_cast<float>(tangentVector.coordinateZ * inverseLength)};
}

// Layer 2 (Shared Landform Operator): projects 2D face flow components onto world space via the active triplanar axes.
[[nodiscard]] inline core::Vector3Double liftFaceVectorToWorldSpace(const std::array<core::Vector3Double, 3U>& basis,
                                                                    const PlanetaryTriplanarFrame& triplanarFrame,
                                                                    std::size_t faceIndex, double faceAxisZeroComponent,
                                                                    double faceAxisOneComponent) noexcept {
    const auto& axisIndices = triplanarFrame.faceAxisIndices[faceIndex];
    return core::addVectors(core::scaleVector(basis[axisIndices[0U]], faceAxisZeroComponent),
                            core::scaleVector(basis[axisIndices[1U]], faceAxisOneComponent));
}

// Layer 2 (Shared Landform Operator): evaluates finite-difference macro slope gradient and upward normal cosine.
template <typename SampleReliefFunction>
[[nodiscard]] inline MacroLandformSlopeSample evaluatePlanetaryMacroSlopeFromRelief(
    const core::Vector3Double& unitDirection, double planetRadiusMeters, double centerReliefMeters,
    double probeStepMeters, SampleReliefFunction&& sampleReliefMeters) noexcept {
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters = sampleReliefMeters(eastDirection);
    const double northReliefMeters = sampleReliefMeters(northDirection);
    const double slopeGradient = std::hypot((eastReliefMeters - centerReliefMeters) / probeStepMeters,
                                            (northReliefMeters - centerReliefMeters) / probeStepMeters);
    return MacroLandformSlopeSample{
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
    };
}

// Layer 2 (Shared Landform Operator): gravity-aligned radial-stretched 2-octave wave in [-1, +1] projected along the
// local spherical radial axis so vertical curtains, flutes, and rain-rills stay strictly vertical at any latitude.
[[nodiscard]] inline double evaluateRadialStretchedTwoOctaveWave(
    const core::Vector3Double& queryWorldPositionMeters, const core::Vector3Double& radialUnitDirection,
    double broadRadialCompression, double fineRadialCompression, double broadWavelengthMeters,
    double fineWavelengthMeters, std::uint64_t broadSeed, std::uint64_t fineSeed) noexcept {
    const double radialMeters = core::computeDotProduct(queryWorldPositionMeters, radialUnitDirection);
    const core::Vector3Double tangentialMeters =
        core::subtractVectors(queryWorldPositionMeters, core::scaleVector(radialUnitDirection, radialMeters));
    const core::Vector3Double stretchedBroad = core::addVectors(
        tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * broadRadialCompression));
    const core::Vector3Double stretchedFine = core::addVectors(
        tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * fineRadialCompression));
    const double broadWave = evaluateSmoothLatticeNoiseSigned(stretchedBroad, broadWavelengthMeters, broadSeed);
    const double fineWave = evaluateSmoothLatticeNoiseSigned(stretchedFine, fineWavelengthMeters, fineSeed);
    return std::clamp(0.65 * broadWave + 0.35 * fineWave, -1.0, 1.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
