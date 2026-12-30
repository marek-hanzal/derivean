#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

struct ConstantPlanetaryAxisBinding {
    core::Vector3Double axisUnit{1.0, 0.0, 0.0};
    double weight = 0.0;
};

struct ConstantPlanetaryAxisSelection {
    std::array<ConstantPlanetaryAxisBinding, 4U> bindings{};
    std::size_t count = 0U;
};

// Projects any 3D planet-fixed world position strictly onto the reference sphere of radius planetRadiusMeters so
// horizontal planetary phase coordinates are completely invariant to vertical radial elevation changes.
[[nodiscard]] inline core::Vector3Double projectPositionOntoReferenceSphereMeters(
    const core::Vector3Double& worldPositionMeters, double planetRadiusMeters) noexcept {
    if (!core::finitePosition(worldPositionMeters) || !(planetRadiusMeters > 1.0)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    const double radialLengthMeters = core::computeVectorLength(worldPositionMeters);
    if (!(radialLengthMeters > 1.0e-6)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    return core::scaleVector(worldPositionMeters, planetRadiusMeters / radialLengthMeters);
}

// Selects smoothly weighted constant planet-fixed unit axes from the 13 cubic-symmetry directions aligned with
// targetAxisUnit (minimax alignment >= 0.886 everywhere on S^2, exact weight 1.0 on canonical coordinate axes).
// Evaluating bounded periodic or bounded-limb structural terms against these constant axes guarantees exact tangent
// gradients across Band A, Band B, and unit tests with zero R * grad(tangent) spherical lever-arm cancellation.
[[nodiscard]] inline ConstantPlanetaryAxisSelection selectConstantPlanetaryAxes(
    const core::Vector3Double& targetAxisUnit) noexcept {
    constexpr double inverseSquareRootOfTwo = 0.7071067811865475;
    constexpr double inverseSquareRootOfThree = 0.5773502691896258;
    constexpr double alignmentCutoff = 0.82;
    static constexpr std::array<core::Vector3Double, 13U> canonicalAxes{{
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
        {inverseSquareRootOfTwo, inverseSquareRootOfTwo, 0.0},
        {inverseSquareRootOfTwo, -inverseSquareRootOfTwo, 0.0},
        {inverseSquareRootOfTwo, 0.0, inverseSquareRootOfTwo},
        {inverseSquareRootOfTwo, 0.0, -inverseSquareRootOfTwo},
        {0.0, inverseSquareRootOfTwo, inverseSquareRootOfTwo},
        {0.0, inverseSquareRootOfTwo, -inverseSquareRootOfTwo},
        {inverseSquareRootOfThree, inverseSquareRootOfThree, inverseSquareRootOfThree},
        {inverseSquareRootOfThree, inverseSquareRootOfThree, -inverseSquareRootOfThree},
        {inverseSquareRootOfThree, -inverseSquareRootOfThree, inverseSquareRootOfThree},
        {inverseSquareRootOfThree, -inverseSquareRootOfThree, -inverseSquareRootOfThree},
    }};

    const core::Vector3Double safeTargetUnit = sanitizeUnitDirectionVector(targetAxisUnit);
    ConstantPlanetaryAxisSelection selection{};
    double weightSum = 0.0;
    double bestAbsoluteAlignment = -1.0;
    core::Vector3Double bestAlignedAxis{1.0, 0.0, 0.0};

    for (const core::Vector3Double& canonicalAxis : canonicalAxes) {
        const double signedAlignment = core::computeDotProduct(safeTargetUnit, canonicalAxis);
        const double absoluteAlignment = std::abs(signedAlignment);
        const core::Vector3Double orientedAxis =
            signedAlignment < 0.0 ? core::scaleVector(canonicalAxis, -1.0) : canonicalAxis;
        if (absoluteAlignment > bestAbsoluteAlignment) {
            bestAbsoluteAlignment = absoluteAlignment;
            bestAlignedAxis = orientedAxis;
        }
        if (absoluteAlignment <= alignmentCutoff) {
            continue;
        }
        const double excess = absoluteAlignment - alignmentCutoff;
        const double cubicWeight = excess * excess * excess;
        if (selection.count < selection.bindings.size()) {
            selection.bindings[selection.count] = ConstantPlanetaryAxisBinding{
                .axisUnit = orientedAxis,
                .weight = cubicWeight,
            };
            ++selection.count;
            weightSum += cubicWeight;
        } else {
            std::size_t minimumSlot = 0U;
            for (std::size_t slot = 1U; slot < selection.bindings.size(); ++slot) {
                if (selection.bindings[slot].weight < selection.bindings[minimumSlot].weight) {
                    minimumSlot = slot;
                }
            }
            if (cubicWeight > selection.bindings[minimumSlot].weight) {
                weightSum += cubicWeight - selection.bindings[minimumSlot].weight;
                selection.bindings[minimumSlot] = ConstantPlanetaryAxisBinding{
                    .axisUnit = orientedAxis,
                    .weight = cubicWeight,
                };
            }
        }
    }

    if (selection.count == 0U || !(weightSum > 1.0e-15)) {
        selection.count = 1U;
        selection.bindings[0U] = ConstantPlanetaryAxisBinding{.axisUnit = bestAlignedAxis, .weight = 1.0};
        return selection;
    }

    const double inverseWeightSum = 1.0 / weightSum;
    for (std::size_t slot = 0U; slot < selection.count; ++slot) {
        selection.bindings[slot].weight *= inverseWeightSum;
    }
    // Stable descending sort by weight so bindings[0] is guaranteed argmax(weight) and 4->3 truncation never drops a
    // higher-weight axis.
    for (std::size_t outerIndex = 0U; outerIndex < selection.count; ++outerIndex) {
        for (std::size_t innerIndex = 0U; innerIndex + 1U < selection.count - outerIndex; ++innerIndex) {
            if (selection.bindings[innerIndex].weight < selection.bindings[innerIndex + 1U].weight) {
                const ConstantPlanetaryAxisBinding temporary = selection.bindings[innerIndex];
                selection.bindings[innerIndex] = selection.bindings[innerIndex + 1U];
                selection.bindings[innerIndex + 1U] = temporary;
            }
        }
    }
    return selection;
}

// Builds a constant orthonormal partner axis orthogonal to primaryConstantAxis aligned smoothly with hintAxisUnit.
[[nodiscard]] inline core::Vector3Double selectOrthogonalConstantAxis(
    const core::Vector3Double& primaryConstantAxis, const core::Vector3Double& hintAxisUnit) noexcept {
    const core::Vector3Double projectedHint = core::subtractVectors(
        hintAxisUnit,
        core::scaleVector(primaryConstantAxis, core::computeDotProduct(hintAxisUnit, primaryConstantAxis)));
    const double projectedLength = core::computeVectorLength(projectedHint);
    if (std::isfinite(projectedLength) && projectedLength > 0.25) {
        const ConstantPlanetaryAxisSelection partnerSelection =
            selectConstantPlanetaryAxes(core::scaleVector(projectedHint, 1.0 / projectedLength));
        const core::Vector3Double partnerAxis = partnerSelection.bindings[0U].axisUnit;
        const core::Vector3Double orthogonalPartner = core::subtractVectors(
            partnerAxis,
            core::scaleVector(primaryConstantAxis, core::computeDotProduct(partnerAxis, primaryConstantAxis)));
        if (core::computeVectorLength(orthogonalPartner) > 0.25) {
            return sanitizeUnitDirectionVector(orthogonalPartner);
        }
    }
    const core::Vector3Double fallbackReference = std::abs(primaryConstantAxis.coordinateY) < 0.85
                                                      ? core::Vector3Double{0.0, 1.0, 0.0}
                                                      : core::Vector3Double{1.0, 0.0, 0.0};
    return sanitizeUnitDirectionVector(core::computeCrossProduct(primaryConstantAxis, fallbackReference));
}

} // namespace derivean::engine::terrainArchetypes::detail
