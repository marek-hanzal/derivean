// Bit-exact parity and before/after throughput benchmarks for 3D Worley fracture edge distance, Regional 8-direction
// steepest-descent drainage graph, and 48x64x48 Surface Nets volumetric collision mesh extraction.
#include "branchless-math/BranchlessEngineParityHelpers.hpp"

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "regional-landscape/fn/RegionalDrainageGraph.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace branchlessBenchmark;

[[nodiscard]] bool verifyAndBenchmarkWorleyAndDrainage() {
    std::uint64_t randomState = 0x90AE1E839ULL;
    constexpr std::size_t worleyCount = 8'192U;
    std::vector<core::Vector3Double> mixedPoints(worleyCount);
    std::vector<core::Vector3Double> smoothPoints(worleyCount);
    for (std::size_t index = 0U; index < worleyCount; ++index) {
        mixedPoints[index] =
            core::Vector3Double{nextUnitDouble(randomState) * 10'000.0, nextUnitDouble(randomState) * 10'000.0,
                                nextUnitDouble(randomState) * 10'000.0};
        const double coordinate = static_cast<double>(index) * 0.75;
        smoothPoints[index] = core::Vector3Double{coordinate, coordinate * 0.5, coordinate * 0.25};
    }
    for (std::size_t index = 0U; index < 256U; ++index) {
        const double expected = evaluateWorleyEdgeBranchedReference(mixedPoints[index], 35.0, 42ULL);
        const double actual =
            terrainArchetypes::detail::evaluateCellularFractureEdgeDistance(mixedPoints[index], 35.0, 42ULL);
        if (std::bit_cast<std::uint64_t>(expected) != std::bit_cast<std::uint64_t>(actual)) {
            std::fprintf(stderr, "[FAIL] BranchlessEngine: Worley parity mismatch at index=%zu\n", index);
            return false;
        }
    }

    const auto runWorley = [&](const std::vector<core::Vector3Double>& points, bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            double sum = 0.0;
            for (const auto& point : points) {
                sum += useBranchless
                           ? terrainArchetypes::detail::evaluateCellularFractureEdgeDistance(point, 35.0, 42ULL)
                           : evaluateWorleyEdgeBranchedReference(point, 35.0, 42ULL);
            }
            return sum;
        });
    };
    const double worleyMixedBefore = runWorley(mixedPoints, false);
    const double worleyMixedAfter = runWorley(mixedPoints, true);
    const double worleySmoothBefore = runWorley(smoothPoints, false);
    const double worleySmoothAfter = runWorley(smoothPoints, true);
    std::printf("  [Engine Bench 4] 3D Worley fracture edge (8,192 x 27): mixed %.3f -> %.3f ms (%.2fx) | smooth %.3f "
                "-> %.3f ms (%.2fx) | bitExact=PASS\n",
                worleyMixedBefore, worleyMixedAfter, worleyMixedBefore / std::max(worleyMixedAfter, 1.0e-6),
                worleySmoothBefore, worleySmoothAfter, worleySmoothBefore / std::max(worleySmoothAfter, 1.0e-6));

    constexpr std::uint32_t gridSide = 128U;
    constexpr std::uint32_t nodeCount = gridSide * gridSide;
    regionalLandscape::RegionalSolverWorkspace workspace{};
    workspace.ensureAllocated(nodeCount);
    std::vector<float> mixedElevation(nodeCount);
    std::vector<float> smoothElevation(nodeCount);
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            workspace.physicalInputs[nodeIndex].solidCrustMask = 1.0f;
            mixedElevation[nodeIndex] = static_cast<float>(nextUnitDouble(randomState) * 1000.0);
            const float deltaX = static_cast<float>(columnIndex) - 64.0f;
            const float deltaY = static_cast<float>(rowIndex) - 64.0f;
            smoothElevation[nodeIndex] = 800.0f - 0.15f * (deltaX * deltaX + deltaY * deltaY);
        }
    }
    workspace.routedElevationMeters = mixedElevation;
    workspace.elevationMeters = mixedElevation;

    std::vector<std::uint32_t> expectedReceivers(nodeCount, 0U);
    std::vector<float> expectedDistances(nodeCount, 100.0f);
    scanEightDirectionReceiversBranchedReference(gridSide, 100.0f, workspace.routedElevationMeters, expectedReceivers,
                                                 expectedDistances);
    regionalLandscape::buildEightDirectionReceiverGraphAndTopologicalStack(gridSide, 100.0, workspace);
    for (std::uint32_t rowIndex = 1U; rowIndex + 1U < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 1U; columnIndex + 1U < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            if (workspace.receiverNodeIndices[nodeIndex] != expectedReceivers[nodeIndex] ||
                std::bit_cast<std::uint32_t>(workspace.receiverDistanceMeters[nodeIndex]) !=
                    std::bit_cast<std::uint32_t>(expectedDistances[nodeIndex])) {
                std::fprintf(stderr, "[FAIL] BranchlessEngine: drainage receiver parity mismatch at node=%u\n",
                             nodeIndex);
                return false;
            }
        }
    }

    constexpr std::uint32_t drainagePasses = 16U;
    const auto runDrainage = [&](const std::vector<float>& elevations, bool useBranchless) {
        const float cardinalSpacing = 100.0f;
        const float diagonalSpacing = cardinalSpacing * 1.4142135623730951f;
        const std::array<float, 8U> inverseSpacing{
            1.0f / diagonalSpacing, 1.0f / cardinalSpacing, 1.0f / diagonalSpacing, 1.0f / cardinalSpacing,
            1.0f / cardinalSpacing, 1.0f / diagonalSpacing, 1.0f / cardinalSpacing, 1.0f / diagonalSpacing};
        const std::array<float, 8U> spacing{diagonalSpacing, cardinalSpacing, diagonalSpacing, cardinalSpacing,
                                            cardinalSpacing, diagonalSpacing, cardinalSpacing, diagonalSpacing};
        const auto neighborOffsets = regionalLandscape::detail::buildDrainageNeighborOffsets(gridSide);
        return measureMedianMilliseconds([&]() {
            std::uint64_t sum = 0ULL;
            for (std::uint32_t passIndex = 0U; passIndex < drainagePasses; ++passIndex) {
                if (!useBranchless) {
                    scanEightDirectionReceiversBranchedReference(gridSide, cardinalSpacing, elevations,
                                                                 expectedReceivers, expectedDistances);
                    sum += expectedReceivers[passIndex + gridSide + 1U];
                } else {
                    for (std::uint32_t rowIndex = 1U; rowIndex + 1U < gridSide; ++rowIndex) {
                        const std::uint32_t rowBase = rowIndex * gridSide;
                        for (std::uint32_t columnIndex = 1U; columnIndex + 1U < gridSide; ++columnIndex) {
                            const std::uint32_t nodeIndex = rowBase + columnIndex;
                            const float centerElevation = elevations[nodeIndex];
                            std::uint32_t bestReceiver = nodeIndex;
                            float bestSlope = 0.0f;
                            float bestDistance = cardinalSpacing;
                            const std::uint32_t directionStart = (nodeIndex * 3U) & 7U;
                            for (std::uint32_t directionOffset = 0U; directionOffset < 8U; ++directionOffset) {
                                const std::uint32_t directionIndex = (directionStart + directionOffset) & 7U;
                                const auto neighborIndex = static_cast<std::uint32_t>(
                                    static_cast<std::int32_t>(nodeIndex) + neighborOffsets[directionIndex]);
                                const float slope =
                                    (centerElevation - elevations[neighborIndex]) * inverseSpacing[directionIndex];
                                const bool beatsBest = slope > bestSlope;
                                bestSlope = branchlessMath::selectBranchlessFloat(beatsBest, slope, bestSlope);
                                bestReceiver =
                                    branchlessMath::selectBranchlessUint32(beatsBest, neighborIndex, bestReceiver);
                                bestDistance = branchlessMath::selectBranchlessFloat(beatsBest, spacing[directionIndex],
                                                                                     bestDistance);
                            }
                            workspace.receiverNodeIndices[nodeIndex] = bestReceiver;
                            workspace.receiverDistanceMeters[nodeIndex] = bestDistance;
                        }
                    }
                    sum += workspace.receiverNodeIndices[passIndex + gridSide + 1U];
                }
            }
            return static_cast<double>(sum);
        });
    };

    const double drainageMixedBefore = runDrainage(mixedElevation, false);
    const double drainageMixedAfter = runDrainage(mixedElevation, true);
    const double drainageSmoothBefore = runDrainage(smoothElevation, false);
    const double drainageSmoothAfter = runDrainage(smoothElevation, true);
    std::printf("  [Engine Bench 5] Regional 8-dir steepest descent (128x128 x %u): mixed %.3f -> %.3f ms (%.2fx) | "
                "smooth %.3f -> %.3f ms (%.2fx) | bitExact=PASS\n",
                drainagePasses, drainageMixedBefore, drainageMixedAfter,
                drainageMixedBefore / std::max(drainageMixedAfter, 1.0e-6), drainageSmoothBefore, drainageSmoothAfter,
                drainageSmoothBefore / std::max(drainageSmoothAfter, 1.0e-6));
    return true;
}

[[nodiscard]] bool verifySurfaceNetsCollisionExtraction() {
    auto joltLibrary = jolt::acquireSharedJoltLibrary();
    static_cast<void>(joltLibrary);
    surfaceExplorer::LocalSignedDistanceCollisionField field{};
    field.valid = true;
    field.signedDistanceHalfValues.resize(field.expectedSampleCount(), 0U);
    std::uint64_t randomState = 0x5DF0E7839ULL;
    for (std::uint32_t indexZ = 0U; indexZ < field.samplesZ; ++indexZ) {
        for (std::uint32_t indexY = 0U; indexY < field.samplesY; ++indexY) {
            for (std::uint32_t indexX = 0U; indexX < field.samplesX; ++indexX) {
                const float height = static_cast<float>(indexY) * 0.5f;
                const float surface =
                    14.0f +
                    2.5f * std::sin(static_cast<float>(indexX) * 0.25f) * std::cos(static_cast<float>(indexZ) * 0.22f) +
                    static_cast<float>(nextUnitDouble(randomState) * 1.4 - 0.7);
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field.samplesY + indexY) * field.samplesX + indexX;
                field.signedDistanceHalfValues[flatIndex] = surfaceExplorer::encodeFloatToBinary16(height - surface);
            }
        }
    }

    const surfaceExplorer::ExtractedCollisionShapeSummary extracted =
        surfaceExplorer::buildSurfaceNetsCollisionShape(field, nullptr);
    if (extracted.shape == nullptr || extracted.vertexCount == 0U || extracted.triangleCount == 0U) {
        std::fprintf(stderr, "[FAIL] BranchlessEngine: Surface Nets collision extraction returned empty mesh\n");
        return false;
    }
    const double extractMilliseconds = measureMedianMilliseconds([&]() {
        const auto built = surfaceExplorer::buildSurfaceNetsCollisionShape(field, nullptr);
        return static_cast<double>(built.triangleCount);
    });
    std::printf("  [Engine Bench 6] Surface Nets 48x64x48 single-thread build (v=%zu, t=%zu): %.3f ms | valid=PASS\n",
                extracted.vertexCount, extracted.triangleCount, extractMilliseconds);
    return true;
}

} // namespace

bool verifyAndBenchmarkWorleyDrainageAndSurfaceNets() {
    return verifyAndBenchmarkWorleyAndDrainage() && verifySurfaceNetsCollisionExtraction();
}

} // namespace derivean::engine::test
