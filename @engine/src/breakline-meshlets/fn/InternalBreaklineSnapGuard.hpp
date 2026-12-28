#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/BreaklineMeshletCompileOptions.hpp"
#include "breakline-meshlets/schema/ExtractedTileBreaklines.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <utility>

namespace derivean::engine::breaklineMeshlets::detail {

[[nodiscard]] inline std::uint32_t sanitizeSnapBorderStep(std::uint32_t requestedStepCells,
                                                          std::uint32_t sideCellCount) noexcept {
    if (requestedStepCells == 0U || sideCellCount == 0U || requestedStepCells > sideCellCount) {
        return 1U;
    }
    return (sideCellCount % requestedStepCells == 0U) ? requestedStepCells : 1U;
}

[[nodiscard]] inline double computePlanformDoubleArea(glm::dvec3 vertexZero, glm::dvec3 vertexOne,
                                                      glm::dvec3 vertexTwo) noexcept {
    const double deltaOneX = vertexOne.x - vertexZero.x;
    const double deltaOneZ = vertexOne.z - vertexZero.z;
    const double deltaTwoX = vertexTwo.x - vertexZero.x;
    const double deltaTwoZ = vertexTwo.z - vertexZero.z;
    return deltaOneZ * deltaTwoX - deltaOneX * deltaTwoZ;
}

[[nodiscard]] inline bool validateSingleRibbonSideForCandidate(
    const ExtractedTileBreaklines& extracted, std::uint32_t countEast, std::uint32_t sideCellCount,
    std::uint32_t borderStepCells, bool reverseWinding, std::uint32_t targetInnerCoordinate,
    std::uint32_t candidateEast, std::uint32_t candidateSouth, glm::dvec3 candidateMeters, double minimumDoubleArea,
    auto resolveOuterCoordinates, auto resolveInnerCoordinates) noexcept {
    const auto readPosition = [&](std::uint32_t gridEast, std::uint32_t gridSouth) noexcept {
        if (gridEast == candidateEast && gridSouth == candidateSouth) {
            return candidateMeters;
        }
        return extracted
            .vertexPositionsMeters[static_cast<std::size_t>(gridSouth) * static_cast<std::size_t>(countEast) +
                                   static_cast<std::size_t>(gridEast)];
    };
    const auto checkTriangle = [&](glm::dvec3 firstPoint, glm::dvec3 secondPoint, glm::dvec3 thirdPoint) noexcept {
        const double doubleArea = reverseWinding ? computePlanformDoubleArea(firstPoint, thirdPoint, secondPoint)
                                                 : computePlanformDoubleArea(firstPoint, secondPoint, thirdPoint);
        return doubleArea > minimumDoubleArea;
    };

    for (std::uint32_t segmentStart = 0U; segmentStart < sideCellCount; segmentStart += borderStepCells) {
        const std::uint32_t segmentEnd = segmentStart + borderStepCells;
        const std::uint32_t innerStart = std::max(1U, segmentStart);
        const std::uint32_t innerEnd = std::min(sideCellCount - 1U, segmentEnd);
        if (targetInnerCoordinate < innerStart || targetInnerCoordinate > innerEnd) {
            continue;
        }
        const std::uint32_t innerMidpoint = (innerStart + innerEnd) / 2U;
        const auto [outerStartEast, outerStartSouth] = resolveOuterCoordinates(segmentStart);
        const auto [outerEndEast, outerEndSouth] = resolveOuterCoordinates(segmentEnd);
        const glm::dvec3 outerStartPoint = readPosition(outerStartEast, outerStartSouth);
        const glm::dvec3 outerEndPoint = readPosition(outerEndEast, outerEndSouth);

        for (std::uint32_t innerIndex = innerStart; innerIndex < innerMidpoint; ++innerIndex) {
            const auto [firstEast, firstSouth] = resolveInnerCoordinates(innerIndex);
            const auto [secondEast, secondSouth] = resolveInnerCoordinates(innerIndex + 1U);
            if (!checkTriangle(outerStartPoint, readPosition(firstEast, firstSouth),
                               readPosition(secondEast, secondSouth))) {
                return false;
            }
        }
        const auto [midpointEast, midpointSouth] = resolveInnerCoordinates(innerMidpoint);
        if (!checkTriangle(outerStartPoint, readPosition(midpointEast, midpointSouth), outerEndPoint)) {
            return false;
        }
        for (std::uint32_t innerIndex = innerMidpoint; innerIndex < innerEnd; ++innerIndex) {
            const auto [firstEast, firstSouth] = resolveInnerCoordinates(innerIndex);
            const auto [secondEast, secondSouth] = resolveInnerCoordinates(innerIndex + 1U);
            if (!checkTriangle(outerEndPoint, readPosition(firstEast, firstSouth),
                               readPosition(secondEast, secondSouth))) {
                return false;
            }
        }
    }
    return true;
}

// Validate that snapping interior vertex (eastIndex, southIndex) to candidateMeters preserves strict positive 2D
// planform area across all four incident interior quads AND every incident conformal border-ribbon fan triangle.
[[nodiscard]] inline bool validateBreaklineVertexSnapPlanform(
    const ExtractedTileBreaklines& extracted, std::uint32_t eastIndex, std::uint32_t southIndex,
    std::uint32_t countEast, std::uint32_t countSouth, glm::dvec3 candidateMeters, double spacingMeters,
    const MeshletBoundaryStitchSpecification& boundaryStitch) noexcept {
    const auto readPosition = [&](std::uint32_t gridEast, std::uint32_t gridSouth) noexcept {
        if (gridEast == eastIndex && gridSouth == southIndex) {
            return candidateMeters;
        }
        return extracted
            .vertexPositionsMeters[static_cast<std::size_t>(gridSouth) * static_cast<std::size_t>(countEast) +
                                   static_cast<std::size_t>(gridEast)];
    };

    const double marginMeters = 0.08 * spacingMeters;
    if (!(candidateMeters.x > readPosition(eastIndex - 1U, southIndex).x + marginMeters &&
          candidateMeters.x < readPosition(eastIndex + 1U, southIndex).x - marginMeters &&
          candidateMeters.z > readPosition(eastIndex, southIndex - 1U).z + marginMeters &&
          candidateMeters.z < readPosition(eastIndex, southIndex + 1U).z - marginMeters)) {
        return false;
    }

    const double minimumDoubleArea =
        std::max(2.0 * minimumValidPlanformTriangleAreaSquareMeters, 0.02 * spacingMeters * spacingMeters);
    const std::uint32_t cellCountEast = countEast - 1U;
    const std::uint32_t cellCountSouth = countSouth - 1U;

    // Validate all interior quads [1..cellCountEast-1] x [1..cellCountSouth-1] incident to (eastIndex, southIndex)
    // under both diagonal splits so BuildInitialStitchedMesh can never emit a folded interior triangle.
    const std::uint32_t quadStartEast = eastIndex > 1U ? (eastIndex - 1U) : 1U;
    const std::uint32_t quadEndEast = std::min(eastIndex, cellCountEast - 2U);
    const std::uint32_t quadStartSouth = southIndex > 1U ? (southIndex - 1U) : 1U;
    const std::uint32_t quadEndSouth = std::min(southIndex, cellCountSouth - 2U);
    for (std::uint32_t quadSouth = quadStartSouth; quadSouth <= quadEndSouth; ++quadSouth) {
        for (std::uint32_t quadEast = quadStartEast; quadEast <= quadEndEast; ++quadEast) {
            const glm::dvec3 northWest = readPosition(quadEast, quadSouth);
            const glm::dvec3 northEast = readPosition(quadEast + 1U, quadSouth);
            const glm::dvec3 southWest = readPosition(quadEast, quadSouth + 1U);
            const glm::dvec3 southEast = readPosition(quadEast + 1U, quadSouth + 1U);
            if (!(computePlanformDoubleArea(northWest, southWest, southEast) > minimumDoubleArea &&
                  computePlanformDoubleArea(northWest, southEast, northEast) > minimumDoubleArea &&
                  computePlanformDoubleArea(northWest, southWest, northEast) > minimumDoubleArea &&
                  computePlanformDoubleArea(northEast, southWest, southEast) > minimumDoubleArea)) {
                return false;
            }
        }
    }

    // Validate conformal border ribbon fan triangles when snapping any vertex on the inner border ring.
    if (southIndex == 1U) {
        const std::uint32_t northStep = sanitizeSnapBorderStep(boundaryStitch.northBorderStepCells, cellCountEast);
        if (!validateSingleRibbonSideForCandidate(
                extracted, countEast, cellCountEast, northStep, false, eastIndex, eastIndex, southIndex,
                candidateMeters, minimumDoubleArea,
                [](std::uint32_t east) noexcept {
                    return std::pair{east, 0U};
                },
                [](std::uint32_t east) noexcept {
                    return std::pair{east, 1U};
                })) {
            return false;
        }
    }
    if (southIndex + 2U == countSouth) {
        const std::uint32_t southStep = sanitizeSnapBorderStep(boundaryStitch.southBorderStepCells, cellCountEast);
        if (!validateSingleRibbonSideForCandidate(
                extracted, countEast, cellCountEast, southStep, true, eastIndex, eastIndex, southIndex, candidateMeters,
                minimumDoubleArea,
                [cellCountSouth](std::uint32_t east) noexcept {
                    return std::pair{east, cellCountSouth};
                },
                [cellCountSouth](std::uint32_t east) noexcept {
                    return std::pair{east, cellCountSouth - 1U};
                })) {
            return false;
        }
    }
    if (eastIndex == 1U) {
        const std::uint32_t westStep = sanitizeSnapBorderStep(boundaryStitch.westBorderStepCells, cellCountSouth);
        if (!validateSingleRibbonSideForCandidate(
                extracted, countEast, cellCountSouth, westStep, true, southIndex, eastIndex, southIndex,
                candidateMeters, minimumDoubleArea,
                [](std::uint32_t south) noexcept {
                    return std::pair{0U, south};
                },
                [](std::uint32_t south) noexcept {
                    return std::pair{1U, south};
                })) {
            return false;
        }
    }
    if (eastIndex + 2U == countEast) {
        const std::uint32_t eastStep = sanitizeSnapBorderStep(boundaryStitch.eastBorderStepCells, cellCountSouth);
        if (!validateSingleRibbonSideForCandidate(
                extracted, countEast, cellCountSouth, eastStep, false, southIndex, eastIndex, southIndex,
                candidateMeters, minimumDoubleArea,
                [cellCountEast](std::uint32_t south) noexcept {
                    return std::pair{cellCountEast, south};
                },
                [cellCountEast](std::uint32_t south) noexcept {
                    return std::pair{cellCountEast - 1U, south};
                })) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::breaklineMeshlets::detail
