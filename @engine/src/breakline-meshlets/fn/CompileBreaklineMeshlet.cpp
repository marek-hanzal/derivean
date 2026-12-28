#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/BuildInitialStitchedMesh.hpp"
#include "breakline-meshlets/fn/ExtractReliefBreaklines.hpp"
#include "breakline-meshlets/fn/QuadricSurfaceSimplifier.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::engine::breaklineMeshlets {
namespace {

[[nodiscard]] glm::vec4 normalizeAxisAndClampSpacing(glm::vec4 rawAxisAndSpacing, glm::vec3 fallbackAxis) noexcept {
    const glm::vec3 rawAxis{rawAxisAndSpacing.x, rawAxisAndSpacing.y, rawAxisAndSpacing.z};
    const float axisLength = glm::length(rawAxis);
    const glm::vec3 unitAxis =
        (std::isfinite(axisLength) && axisLength > 1.0e-5f) ? (rawAxis / axisLength) : fallbackAxis;
    const float clampedSpacing =
        (std::isfinite(rawAxisAndSpacing.w) && rawAxisAndSpacing.w > 1.0e-3f) ? rawAxisAndSpacing.w : 1.0f;
    return glm::vec4{unitAxis.x, unitAxis.y, unitAxis.z, clampedSpacing};
}

} // namespace

CompiledStratigraphicShellBlock sanitizeCompiledStratigraphicShellBlock(
    const CompiledStratigraphicShellBlock& rawBlock) noexcept {
    CompiledStratigraphicShellBlock sanitized = rawBlock;
    sanitized.horizonCount = std::min(rawBlock.horizonCount, maximumStratigraphicShellHorizons);
    sanitized.cleavageFrame.primaryJointNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.primaryJointNormalAndSpacingMeters, glm::vec3{1.0f, 0.0f, 0.0f});
    sanitized.cleavageFrame.secondaryJointNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters, glm::vec3{0.0f, 0.0f, 1.0f});
    sanitized.cleavageFrame.beddingPlaneNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters, glm::vec3{0.0f, 1.0f, 0.0f});

    if (sanitized.horizonCount > 1U) {
        std::sort(sanitized.horizons.begin(), sanitized.horizons.begin() + sanitized.horizonCount,
                  [](const StratigraphicHorizonRecord& first, const StratigraphicHorizonRecord& second) noexcept {
                      return first.elevationRecessionAndCementation.x < second.elevationRecessionAndCementation.x;
                  });
    }

    float maximumRecessionMeters = std::max(0.0f, sanitized.shellDepthAndTransitionMeters.x);
    float minimumElevationMeters = std::numeric_limits<float>::infinity();
    float maximumElevationMeters = -std::numeric_limits<float>::infinity();
    for (std::uint32_t horizonIndex = 0U; horizonIndex < sanitized.horizonCount; ++horizonIndex) {
        StratigraphicHorizonRecord& horizon = sanitized.horizons[horizonIndex];
        horizon.elevationRecessionAndCementation.z = std::max(0.0f, horizon.elevationRecessionAndCementation.z);
        horizon.elevationRecessionAndCementation.w = std::clamp(horizon.elevationRecessionAndCementation.w, 0.0f, 1.0f);
        horizon.dryReflectanceAndRoughness.w = std::clamp(horizon.dryReflectanceAndRoughness.w, 0.05f, 0.99f);
        horizon.wetnessDamageAndSharpness.x = std::clamp(horizon.wetnessDamageAndSharpness.x, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.y = std::clamp(horizon.wetnessDamageAndSharpness.y, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.z = std::clamp(horizon.wetnessDamageAndSharpness.z, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.w = std::clamp(horizon.wetnessDamageAndSharpness.w, 0.0f, 1.0f);
        maximumRecessionMeters = std::max(maximumRecessionMeters, horizon.elevationRecessionAndCementation.z);
        minimumElevationMeters = std::min(minimumElevationMeters, horizon.elevationRecessionAndCementation.x);
        maximumElevationMeters = std::max(maximumElevationMeters, horizon.elevationRecessionAndCementation.y);
    }

    const float cleavageAmplitudeMeters = std::max(0.0f, sanitized.cleavageFrame.cleavageModulationParameters.x);
    const float beddingPartingNotchDepthMeters = std::max(0.0f, sanitized.cleavageFrame.cleavageModulationParameters.y);
    const float primaryJointStrength = std::clamp(sanitized.cleavageFrame.cleavageModulationParameters.z, 0.0f, 1.0f);
    const float secondaryJointStrength = std::clamp(sanitized.cleavageFrame.cleavageModulationParameters.w, 0.0f, 1.0f);
    sanitized.shellDepthAndTransitionMeters.x =
        maximumRecessionMeters + cleavageAmplitudeMeters * (primaryJointStrength + secondaryJointStrength) +
        beddingPartingNotchDepthMeters;
    if (sanitized.horizonCount > 0U && std::isfinite(minimumElevationMeters) && std::isfinite(maximumElevationMeters)) {
        sanitized.farTransitionAndElevationBoundsMeters.y = minimumElevationMeters;
        sanitized.farTransitionAndElevationBoundsMeters.z = maximumElevationMeters;
    }
    return sanitized;
}

BreaklineAlignedMeshlet compileBreaklineAlignedMeshlet(const StratifiedReliefTileInput& tileInput,
                                                       const BreaklineMeshletCompileOptions& compileOptions) {
    BreaklineAlignedMeshlet meshlet{};
    meshlet.stratigraphicShellBlock = sanitizeCompiledStratigraphicShellBlock(tileInput.stratigraphicShellBlock);

    const ExtractedTileBreaklines extractedBreaklines = extractReliefBreaklines(tileInput, compileOptions);
    if (extractedBreaklines.vertexPositionsMeters.empty()) {
        return meshlet;
    }

    thread_local SimplificationMeshState meshState{};
    buildInitialStitchedMeshInto(tileInput, extractedBreaklines, compileOptions, meshState);
    if (meshState.initialTriangleCount == 0U) {
        return meshlet;
    }

    simplifyBreaklineMeshState(meshState, compileOptions);

    constexpr std::uint32_t invalidCompactIndex = std::numeric_limits<std::uint32_t>::max();
    thread_local std::vector<std::uint32_t> remapToCompact;
    thread_local std::vector<glm::dvec3> normalAccumulators;
    thread_local std::vector<std::uint8_t> vertexSteepWallFlags;
    remapToCompact.assign(meshState.vertexAliveFlags.size(), invalidCompactIndex);
    normalAccumulators.clear();
    vertexSteepWallFlags.clear();

    meshlet.vertices.reserve(meshState.vertexAliveFlags.size());
    normalAccumulators.reserve(meshState.vertexAliveFlags.size());
    vertexSteepWallFlags.reserve(meshState.vertexAliveFlags.size());

    double maximumVertexErrorMeters = 0.0;
    for (std::size_t originalIndex = 0U; originalIndex < meshState.vertexAliveFlags.size(); ++originalIndex) {
        if (meshState.vertexAliveFlags[originalIndex] == 0U) {
            continue;
        }
        const auto compactIndex = static_cast<std::uint32_t>(meshlet.vertices.size());
        remapToCompact[originalIndex] = compactIndex;
        const glm::dvec3 positionMeters = meshState.vertexPositionsMeters[originalIndex];
        const double vertexDisplacementMeters =
            glm::length(positionMeters - meshState.initialVertexPositionsMeters[originalIndex]);
        if (meshState.vertexFeatureMask[originalIndex] != 0U) {
            maximumVertexErrorMeters = std::max(maximumVertexErrorMeters, vertexDisplacementMeters);
        }
        meshlet.vertices.push_back(BreaklineMeshletVertex{
            .positionMeters = glm::vec3(positionMeters),
            .unitNormal = glm::vec3{0.0f, 1.0f, 0.0f},
            .breaklineFeatureMask = meshState.vertexFeatureMask[originalIndex],
            .boundaryEdgeMask = meshState.vertexBoundaryMask[originalIndex],
            .steepShellWallFlag = 0U,
        });
        normalAccumulators.emplace_back(0.0, 0.0, 0.0);
        vertexSteepWallFlags.push_back(0U);
    }

    const double steepWallCosineCeiling = 1.0 / std::sqrt(1.0 + compileOptions.steepWallSlopeGradientThreshold *
                                                                    compileOptions.steepWallSlopeGradientThreshold);

    meshlet.triangleIndices.reserve(static_cast<std::size_t>(meshState.aliveTriangleCount) * 3U);
    thread_local std::vector<std::pair<std::uint32_t, std::uint32_t>> breaklineEdgePairs;
    breaklineEdgePairs.clear();

    for (std::size_t triangleIndex = 0U; triangleIndex < meshState.triangleVertices.size(); ++triangleIndex) {
        if (meshState.triangleAliveFlags[triangleIndex] == 0U) {
            continue;
        }
        const auto& rawCorners = meshState.triangleVertices[triangleIndex];
        const std::array<std::uint32_t, 3> compactCorners{
            remapToCompact[rawCorners[0]],
            remapToCompact[rawCorners[1]],
            remapToCompact[rawCorners[2]],
        };
        if (compactCorners[0] == invalidCompactIndex || compactCorners[1] == invalidCompactIndex ||
            compactCorners[2] == invalidCompactIndex) {
            continue;
        }
        meshlet.triangleIndices.push_back(compactCorners[0]);
        meshlet.triangleIndices.push_back(compactCorners[1]);
        meshlet.triangleIndices.push_back(compactCorners[2]);

        const glm::dvec3 pointZero = meshState.vertexPositionsMeters[rawCorners[0]];
        const glm::dvec3 pointOne = meshState.vertexPositionsMeters[rawCorners[1]];
        const glm::dvec3 pointTwo = meshState.vertexPositionsMeters[rawCorners[2]];
        const glm::dvec3 faceAreaNormal = glm::cross(pointOne - pointZero, pointTwo - pointZero);
        const double areaNormalLength = glm::length(faceAreaNormal);
        if (areaNormalLength > 1.0e-12) {
            const glm::dvec3 unitFaceNormal = faceAreaNormal / areaNormalLength;
            const bool isSteepWall = unitFaceNormal.y <= steepWallCosineCeiling;
            if (isSteepWall) {
                ++meshlet.steepWallTriangleCount;
            }
            for (const std::uint32_t compactVertex : compactCorners) {
                normalAccumulators[compactVertex] += faceAreaNormal;
                if (isSteepWall) {
                    vertexSteepWallFlags[compactVertex] = 1U;
                }
            }
        }

        for (std::size_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t rawStart = rawCorners[edgeSlot];
            const std::uint32_t rawEnd = rawCorners[(edgeSlot + 1U) % 3U];
            if (meshState.vertexFeatureMask[rawStart] != 0U && meshState.vertexFeatureMask[rawEnd] != 0U) {
                const bool sameExplicitChain = meshState.vertexBreaklineChainIdentifier[rawStart] != 0U &&
                                               meshState.vertexBreaklineChainIdentifier[rawStart] ==
                                                   meshState.vertexBreaklineChainIdentifier[rawEnd];
                const bool sharedFeature =
                    (meshState.vertexFeatureMask[rawStart] & meshState.vertexFeatureMask[rawEnd]) != 0U;
                if (sameExplicitChain || sharedFeature) {
                    const std::uint32_t firstCompact = compactCorners[edgeSlot];
                    const std::uint32_t secondCompact = compactCorners[(edgeSlot + 1U) % 3U];
                    breaklineEdgePairs.emplace_back(std::min(firstCompact, secondCompact),
                                                    std::max(firstCompact, secondCompact));
                }
            }
        }
    }

    for (std::size_t vertexIndex = 0U; vertexIndex < meshlet.vertices.size(); ++vertexIndex) {
        const glm::dvec3 accumulated = normalAccumulators[vertexIndex];
        const double accumulatedLength = glm::length(accumulated);
        meshlet.vertices[vertexIndex].unitNormal =
            accumulatedLength > 1.0e-12 ? glm::vec3(accumulated / accumulatedLength) : glm::vec3{0.0f, 1.0f, 0.0f};
        meshlet.vertices[vertexIndex].steepShellWallFlag = vertexSteepWallFlags[vertexIndex];
    }

    std::sort(breaklineEdgePairs.begin(), breaklineEdgePairs.end());
    breaklineEdgePairs.erase(std::unique(breaklineEdgePairs.begin(), breaklineEdgePairs.end()),
                             breaklineEdgePairs.end());
    meshlet.lockedBreaklineEdges.reserve(breaklineEdgePairs.size());
    for (const auto& [firstEndpoint, secondEndpoint] : breaklineEdgePairs) {
        meshlet.lockedBreaklineEdges.push_back({firstEndpoint, secondEndpoint});
    }

    meshlet.initialTriangleCount = meshState.initialTriangleCount;
    meshlet.finalTriangleCount = static_cast<std::uint32_t>(meshlet.triangleIndices.size() / 3U);
    meshlet.maximumVertexErrorMeters = maximumVertexErrorMeters;
    return meshlet;
}

std::vector<BreaklineAlignedMeshlet> compileBreaklineAlignedMeshletBatch(
    const std::vector<StratifiedReliefTileInput>& tileInputs,
    const std::vector<BreaklineMeshletCompileOptions>& compileOptionsList, core::WorkQueue* workQueue) {
    std::vector<BreaklineAlignedMeshlet> results(tileInputs.size());
    const auto compileOneTile = [&](std::size_t tileIndex) {
        const BreaklineMeshletCompileOptions& options =
            tileIndex < compileOptionsList.size() ? compileOptionsList[tileIndex] : BreaklineMeshletCompileOptions{};
        results[tileIndex] = compileBreaklineAlignedMeshlet(tileInputs[tileIndex], options);
    };
    if (workQueue != nullptr && workQueue->threadCount() > 1U && tileInputs.size() > 1U) {
        workQueue->runBatch(tileInputs.size(), compileOneTile);
    } else {
        for (std::size_t tileIndex = 0U; tileIndex < tileInputs.size(); ++tileIndex) {
            compileOneTile(tileIndex);
        }
    }
    return results;
}

} // namespace derivean::engine::breaklineMeshlets
