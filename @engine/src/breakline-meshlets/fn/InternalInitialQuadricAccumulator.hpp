#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/SymmetricQuadricOperations.hpp"
#include "breakline-meshlets/schema/ExtractedTileBreaklines.hpp"
#include "breakline-meshlets/schema/MeshletBoundaryStitchSpecification.hpp"
#include "breakline-meshlets/schema/SimplificationMeshState.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::breaklineMeshlets::detail {

inline void applyBorderElevationOverrides(const MeshletBoundaryStitchSpecification& boundaryStitch,
                                          std::uint32_t cellCountEast, std::uint32_t cellCountSouth,
                                          std::uint32_t westStep, std::uint32_t eastStep, std::uint32_t northStep,
                                          std::uint32_t southStep, std::uint32_t countEast,
                                          std::vector<glm::dvec3>& vertexPositionsMeters) noexcept {
    const auto gridIndex = [countEast](std::uint32_t eastIndex, std::uint32_t southIndex) noexcept {
        return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(countEast) +
               static_cast<std::size_t>(eastIndex);
    };
    const auto applyAlongSide = [&](const std::vector<double>& overridesMeters, std::uint32_t sideCellCount,
                                    std::uint32_t borderStep, auto resolveGridIndex) noexcept {
        const std::uint32_t sampleCount = sideCellCount / borderStep + 1U;
        if (overridesMeters.size() != sampleCount) {
            return;
        }
        for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
            vertexPositionsMeters[resolveGridIndex(sampleIndex * borderStep)].y = overridesMeters[sampleIndex];
        }
    };

    applyAlongSide(boundaryStitch.westBorderElevationOverridesMeters, cellCountSouth, westStep,
                   [&](std::uint32_t southIndex) noexcept {
                       return gridIndex(0U, southIndex);
                   });
    applyAlongSide(boundaryStitch.eastBorderElevationOverridesMeters, cellCountSouth, eastStep,
                   [&](std::uint32_t southIndex) noexcept {
                       return gridIndex(cellCountEast, southIndex);
                   });
    applyAlongSide(boundaryStitch.northBorderElevationOverridesMeters, cellCountEast, northStep,
                   [&](std::uint32_t eastIndex) noexcept {
                       return gridIndex(eastIndex, 0U);
                   });
    applyAlongSide(boundaryStitch.southBorderElevationOverridesMeters, cellCountEast, southStep,
                   [&](std::uint32_t eastIndex) noexcept {
                       return gridIndex(eastIndex, cellCountSouth);
                   });
}

inline void accumulatePerpendicularEdgePenalty(SimplificationMeshState& meshState, std::uint32_t firstVertex,
                                               std::uint32_t secondVertex, glm::dvec3 referenceFaceNormal,
                                               double penaltyWeight) noexcept {
    const glm::dvec3 firstLocal = meshState.vertexPositionsMeters[firstVertex] - meshState.tileReferenceCenterMeters;
    const glm::dvec3 secondLocal = meshState.vertexPositionsMeters[secondVertex] - meshState.tileReferenceCenterMeters;
    const glm::dvec3 perpendicularNormal = glm::cross(secondLocal - firstLocal, referenceFaceNormal);
    if (glm::dot(perpendicularNormal, perpendicularNormal) <= 1.0e-18) {
        return;
    }
    const SymmetricQuadricMatrix penaltyQuadric =
        buildPlaneFundamentalQuadric(perpendicularNormal, firstLocal, penaltyWeight);
    meshState.vertexQuadrics[firstVertex] = addQuadricMatrices(meshState.vertexQuadrics[firstVertex], penaltyQuadric);
    meshState.vertexQuadrics[secondVertex] = addQuadricMatrices(meshState.vertexQuadrics[secondVertex], penaltyQuadric);
}

// Accumulate Garland and Heckbert (1997, sections 4-5) face plane quadrics and perpendicular border/crease penalty
// planes into every vertex of the stitched initial mesh.
inline void accumulateInitialMeshQuadrics(SimplificationMeshState& meshState,
                                          const ExtractedTileBreaklines& extractedBreaklines) noexcept {
    for (const std::array<std::uint32_t, 3>& corners : meshState.triangleVertices) {
        const glm::dvec3 pointZero = meshState.vertexPositionsMeters[corners[0]] - meshState.tileReferenceCenterMeters;
        const glm::dvec3 pointOne = meshState.vertexPositionsMeters[corners[1]] - meshState.tileReferenceCenterMeters;
        const glm::dvec3 pointTwo = meshState.vertexPositionsMeters[corners[2]] - meshState.tileReferenceCenterMeters;
        const glm::dvec3 crossProduct = glm::cross(pointOne - pointZero, pointTwo - pointZero);
        const double crossLength = glm::length(crossProduct);
        if (crossLength <= 1.0e-12) {
            continue;
        }
        const glm::dvec3 unitNormal = crossProduct / crossLength;
        const SymmetricQuadricMatrix faceQuadric = buildPlaneFundamentalQuadric(unitNormal, pointZero, 1.0);
        for (const std::uint32_t vertexIndex : corners) {
            meshState.vertexQuadrics[vertexIndex] =
                addQuadricMatrices(meshState.vertexQuadrics[vertexIndex], faceQuadric);
        }

        for (std::size_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t edgeStart = corners[edgeSlot];
            const std::uint32_t edgeEnd = corners[(edgeSlot + 1U) % 3U];
            if ((meshState.vertexBoundaryMask[edgeStart] & meshState.vertexBoundaryMask[edgeEnd]) != 0U) {
                accumulatePerpendicularEdgePenalty(meshState, edgeStart, edgeEnd, unitNormal,
                                                   defaultBoundaryQuadricPenaltyWeight);
            } else if (meshState.vertexFeatureMask[edgeStart] != 0U && meshState.vertexFeatureMask[edgeEnd] != 0U) {
                const bool sameExplicitChain = meshState.vertexBreaklineChainIdentifier[edgeStart] != 0U &&
                                               meshState.vertexBreaklineChainIdentifier[edgeStart] ==
                                                   meshState.vertexBreaklineChainIdentifier[edgeEnd];
                const bool sharedFeature =
                    (meshState.vertexFeatureMask[edgeStart] & meshState.vertexFeatureMask[edgeEnd]) != 0U;
                if (sameExplicitChain || sharedFeature) {
                    const double creasePenalty = std::max(extractedBreaklines.vertexPenaltyWeight[edgeStart],
                                                          extractedBreaklines.vertexPenaltyWeight[edgeEnd]);
                    accumulatePerpendicularEdgePenalty(meshState, edgeStart, edgeEnd, unitNormal, creasePenalty);
                }
            }
        }
    }
}

} // namespace derivean::engine::breaklineMeshlets::detail
