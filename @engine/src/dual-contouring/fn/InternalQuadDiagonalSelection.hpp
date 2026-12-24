#pragma once

#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring::detail {

// Select the quad diagonal (0-2 versus 1-3) that avoids folded triangles, prevents degenerate slivers, and preserves
// sharp quadric creases (Ju et al. 2002; Schaefer and Warren 2004).
[[nodiscard]] inline bool chooseFirstQuadDiagonal(
    const std::array<glm::dvec3, 4>& positionsMeters,
    const std::array<const QuadricErrorFunction*, 4>& cellQuadrics) noexcept {
    const glm::dvec3 firstSplitCrossZero =
        glm::cross(positionsMeters[1] - positionsMeters[0], positionsMeters[2] - positionsMeters[0]);
    const glm::dvec3 firstSplitCrossOne =
        glm::cross(positionsMeters[2] - positionsMeters[0], positionsMeters[3] - positionsMeters[0]);
    const glm::dvec3 secondSplitCrossZero =
        glm::cross(positionsMeters[1] - positionsMeters[0], positionsMeters[3] - positionsMeters[0]);
    const glm::dvec3 secondSplitCrossOne =
        glm::cross(positionsMeters[2] - positionsMeters[1], positionsMeters[3] - positionsMeters[1]);

    const glm::dvec3 quadNewellNormal = firstSplitCrossZero + firstSplitCrossOne;
    const bool firstSplitNonFolded =
        glm::dot(firstSplitCrossZero, quadNewellNormal) > 0.0 && glm::dot(firstSplitCrossOne, quadNewellNormal) > 0.0;
    const bool secondSplitNonFolded =
        glm::dot(secondSplitCrossZero, quadNewellNormal) > 0.0 && glm::dot(secondSplitCrossOne, quadNewellNormal) > 0.0;
    if (firstSplitNonFolded != secondSplitNonFolded) {
        return firstSplitNonFolded;
    }

    const double firstSplitAreaZero = 0.5 * glm::length(firstSplitCrossZero);
    const double firstSplitAreaOne = 0.5 * glm::length(firstSplitCrossOne);
    const double secondSplitAreaZero = 0.5 * glm::length(secondSplitCrossZero);
    const double secondSplitAreaOne = 0.5 * glm::length(secondSplitCrossOne);
    const double firstSplitMinimumArea = std::min(firstSplitAreaZero, firstSplitAreaOne);
    const double secondSplitMinimumArea = std::min(secondSplitAreaZero, secondSplitAreaOne);
    const double totalAreaScale =
        std::max(firstSplitAreaZero + firstSplitAreaOne, secondSplitAreaZero + secondSplitAreaOne);
    const double sliverAreaThreshold = 0.05 * totalAreaScale;
    const bool firstAvoidsSliver = firstSplitMinimumArea >= sliverAreaThreshold;
    const bool secondAvoidsSliver = secondSplitMinimumArea >= sliverAreaThreshold;
    if (firstAvoidsSliver != secondAvoidsSliver) {
        return firstAvoidsSliver;
    }

    const glm::dvec3 firstDiagonalMidpoint = 0.5 * (positionsMeters[0] + positionsMeters[2]);
    const glm::dvec3 secondDiagonalMidpoint = 0.5 * (positionsMeters[1] + positionsMeters[3]);
    double firstDiagonalResidual = 0.0;
    double secondDiagonalResidual = 0.0;
    for (const QuadricErrorFunction* cellQuadric : cellQuadrics) {
        firstDiagonalResidual += evaluateQuadricResidualSquareMeters(*cellQuadric, firstDiagonalMidpoint);
        secondDiagonalResidual += evaluateQuadricResidualSquareMeters(*cellQuadric, secondDiagonalMidpoint);
    }

    const double residualScale = std::max({1.0, firstDiagonalResidual, secondDiagonalResidual});
    if (std::abs(firstDiagonalResidual - secondDiagonalResidual) > 1.0e-12 * residualScale) {
        return firstDiagonalResidual < secondDiagonalResidual;
    }

    return firstSplitMinimumArea >= secondSplitMinimumArea;
}

} // namespace derivean::engine::dualContouring::detail
