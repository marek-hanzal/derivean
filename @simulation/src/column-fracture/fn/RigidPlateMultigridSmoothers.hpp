// Cohesive 3-DOF rigid-plate AMG and 2-DOF fine-membrane block-Gauss-Seidel smoother kernels (375 lines; see
// docs/credits.md: Baker et al. 2011): chunk-local symmetric Block-2x2/Block-3x3 Gauss-Seidel smoothers and Highway
// SpMV.
#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-fracture/schema/RigidPlateMultigridHierarchy.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture::detail {

inline void applyDampedInverseBlock3x3(const SymmetricBlock3x3Double& inverseBlock, double dampingFactor,
                                       double residualX, double residualY, double residualZ, double& outputX,
                                       double& outputY, double& outputZ) noexcept {
    outputX = dampingFactor * (inverseBlock[0] * residualX + inverseBlock[1] * residualY + inverseBlock[2] * residualZ);
    outputY = dampingFactor * (inverseBlock[3] * residualX + inverseBlock[4] * residualY + inverseBlock[5] * residualZ);
    outputZ = dampingFactor * (inverseBlock[6] * residualX + inverseBlock[7] * residualY + inverseBlock[8] * residualZ);
}

inline void accumulateSingleBlock3x3Product(
    const double* neighborPointer, const SymmetricBlock3x3Double& blockData,
    hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::FixedTag<double, 2>>& pairXInOut,
    hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::FixedTag<double, 2>>& pairYInOut,
    hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::FixedTag<double, 2>>& pairZInOut, double& tailXInOut,
    double& tailYInOut, double& tailZInOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto neighborPair = highway::LoadU(doublePairTag, neighborPointer);
    const double neighborZ = neighborPointer[2];
    const double* block = blockData.data();
    pairXInOut = highway::MulAdd(highway::LoadU(doublePairTag, block + 0U), neighborPair, pairXInOut);
    tailXInOut += block[2] * neighborZ;
    pairYInOut = highway::MulAdd(highway::LoadU(doublePairTag, block + 3U), neighborPair, pairYInOut);
    tailYInOut += block[5] * neighborZ;
    pairZInOut = highway::MulAdd(highway::LoadU(doublePairTag, block + 6U), neighborPair, pairZInOut);
    tailZInOut += block[8] * neighborZ;
}

inline void accumulateOffDiagonalBlocks3x3(const RigidPlateMultigridLevel& level, std::uint32_t rowBegin,
                                           std::uint32_t rowEnd, const double* solutionData, double& sumXInOut,
                                           double& sumYInOut, double& sumZInOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    auto pairX = highway::Zero(doublePairTag);
    auto pairY = highway::Zero(doublePairTag);
    auto pairZ = highway::Zero(doublePairTag);
    double tailX = 0.0;
    double tailY = 0.0;
    double tailZ = 0.0;
    const std::uint32_t* neighborAggregates = level.neighborAggregates.data();
    const SymmetricBlock3x3Double* offDiagonalBlocks = level.offDiagonalBlocks.data();
    for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
        const double* neighborPointer = solutionData + static_cast<std::size_t>(neighborAggregates[slot]) * 3U;
        accumulateSingleBlock3x3Product(neighborPointer, offDiagonalBlocks[slot], pairX, pairY, pairZ, tailX, tailY,
                                        tailZ);
    }
    sumXInOut += highway::ReduceSum(doublePairTag, pairX) + tailX;
    sumYInOut += highway::ReduceSum(doublePairTag, pairY) + tailY;
    sumZInOut += highway::ReduceSum(doublePairTag, pairZ) + tailZ;
}

inline void relaxBlock3x3GaussSeidelNode(const RigidPlateMultigridLevel& level, std::uint32_t nodeIndex,
                                         const double* rightHandSideData, bool skipUpperTriangle,
                                         double* solutionData) noexcept {
    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
    const std::uint32_t rowBegin = level.rowOffsets[nodeIndex];
    const std::uint32_t rowEnd = skipUpperTriangle ? level.upperTriangleOffsets[nodeIndex]
                                                   : level.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
    double offDiagonalX = 0.0;
    double offDiagonalY = 0.0;
    double offDiagonalZ = 0.0;
    accumulateOffDiagonalBlocks3x3(level, rowBegin, rowEnd, solutionData, offDiagonalX, offDiagonalY, offDiagonalZ);
    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], 1.0, rightHandSideData[base + 0U] - offDiagonalX,
                               rightHandSideData[base + 1U] - offDiagonalY, rightHandSideData[base + 2U] - offDiagonalZ,
                               solutionData[base + 0U], solutionData[base + 1U], solutionData[base + 2U]);
}

// Chunk-local forward Block-3x3 Gauss-Seidel pre-smooth (M_L = blockdiag_c(D_c + L_c) from x = 0): reads strictly
// lower neighbors inside [beginAggregate, nodeIndex), enabling parallel barrier-free fusion with fine restriction.
inline void relaxBlock3x3ChunkForwardGaussSeidelNode(const RigidPlateMultigridLevel& level,
                                                     std::uint32_t beginAggregate, std::uint32_t nodeIndex,
                                                     double rightHandSideX, double rightHandSideY,
                                                     double rightHandSideZ, double* solutionData) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const std::uint32_t rowBegin = level.rowOffsets[nodeIndex];
    const std::uint32_t lowerEnd = level.upperTriangleOffsets[nodeIndex];
    const std::uint32_t* neighborAggregates = level.neighborAggregates.data();
    const SymmetricBlock3x3Double* offDiagonalBlocks = level.offDiagonalBlocks.data();
    auto pairX = highway::Zero(doublePairTag);
    auto pairY = highway::Zero(doublePairTag);
    auto pairZ = highway::Zero(doublePairTag);
    double tailX = 0.0;
    double tailY = 0.0;
    double tailZ = 0.0;
    for (std::uint32_t slot = rowBegin; slot < lowerEnd; ++slot) {
        const std::uint32_t neighbor = neighborAggregates[slot];
        if (neighbor < beginAggregate) {
            continue;
        }
        const double* neighborPointer = solutionData + static_cast<std::size_t>(neighbor) * 3U;
        accumulateSingleBlock3x3Product(neighborPointer, offDiagonalBlocks[slot], pairX, pairY, pairZ, tailX, tailY,
                                        tailZ);
    }
    const double offDiagonalX = highway::ReduceSum(doublePairTag, pairX) + tailX;
    const double offDiagonalY = highway::ReduceSum(doublePairTag, pairY) + tailY;
    const double offDiagonalZ = highway::ReduceSum(doublePairTag, pairZ) + tailZ;
    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], 1.0, rightHandSideX - offDiagonalX,
                               rightHandSideY - offDiagonalY, rightHandSideZ - offDiagonalZ, solutionData[base + 0U],
                               solutionData[base + 1U], solutionData[base + 2U]);
}

// Exact adjoint chunk-local backward Block-3x3 Gauss-Seidel post-smooth (z = y + M_L^{-T}(b - A y)): reads updated
// neighbors inside (nodeIndex, endAggregate) from thread-local chunkUpdatedSolution and all other neighbors from
// read-only currentSolutionData, guaranteeing zero data races, strict SPD symmetry, and exact 1T == NT parity.
inline void computeBlock3x3ChunkBackwardGaussSeidelNode(const RigidPlateMultigridLevel& level,
                                                        std::uint32_t beginAggregate, std::uint32_t endAggregate,
                                                        std::uint32_t nodeIndex, const double* rightHandSideData,
                                                        const double* currentSolutionData,
                                                        const double* chunkUpdatedSolution, double& updatedXOut,
                                                        double& updatedYOut, double& updatedZOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const std::uint32_t rowBegin = level.rowOffsets[nodeIndex];
    const std::uint32_t upperBegin = level.upperTriangleOffsets[nodeIndex];
    const std::uint32_t rowEnd = level.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
    const std::uint32_t* neighborAggregates = level.neighborAggregates.data();
    const SymmetricBlock3x3Double* offDiagonalBlocks = level.offDiagonalBlocks.data();
    auto pairX = highway::Zero(doublePairTag);
    auto pairY = highway::Zero(doublePairTag);
    auto pairZ = highway::Zero(doublePairTag);
    double tailX = 0.0;
    double tailY = 0.0;
    double tailZ = 0.0;
    for (std::uint32_t slot = rowBegin; slot < upperBegin; ++slot) {
        const double* neighborPointer = currentSolutionData + static_cast<std::size_t>(neighborAggregates[slot]) * 3U;
        accumulateSingleBlock3x3Product(neighborPointer, offDiagonalBlocks[slot], pairX, pairY, pairZ, tailX, tailY,
                                        tailZ);
    }
    for (std::uint32_t slot = upperBegin; slot < rowEnd; ++slot) {
        const std::uint32_t neighbor = neighborAggregates[slot];
        const double* neighborPointer =
            (neighbor < endAggregate)
                ? (chunkUpdatedSolution + static_cast<std::size_t>(neighbor - beginAggregate) * 3U)
                : (currentSolutionData + static_cast<std::size_t>(neighbor) * 3U);
        accumulateSingleBlock3x3Product(neighborPointer, offDiagonalBlocks[slot], pairX, pairY, pairZ, tailX, tailY,
                                        tailZ);
    }
    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
    const double offDiagonalX = highway::ReduceSum(doublePairTag, pairX) + tailX;
    const double offDiagonalY = highway::ReduceSum(doublePairTag, pairY) + tailY;
    const double offDiagonalZ = highway::ReduceSum(doublePairTag, pairZ) + tailZ;
    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], 1.0, rightHandSideData[base + 0U] - offDiagonalX,
                               rightHandSideData[base + 1U] - offDiagonalY, rightHandSideData[base + 2U] - offDiagonalZ,
                               updatedXOut, updatedYOut, updatedZOut);
}

inline void prolongateAggregateEulerToFineCells(const RigidPlateMultigridHierarchy& hierarchy,
                                                const CompactCoarseTangentFrame* coarseFrames,
                                                std::uint32_t aggregateIndex, double eulerX, double eulerY,
                                                double eulerZ, TangentVector2D* fineSmoothedInOut) noexcept {
    const std::uint32_t childBegin = hierarchy.firstLevelChildOffsets[aggregateIndex];
    const std::uint32_t childEnd = hierarchy.firstLevelChildOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
    const std::uint32_t* childCells = hierarchy.firstLevelChildCells.data();
    for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
        const std::uint32_t cellIndex = childCells[childSlot];
        const auto& frame = coarseFrames[cellIndex];
        fineSmoothedInOut[cellIndex].east += eulerX * static_cast<double>(frame.northX) +
                                             eulerY * static_cast<double>(frame.northY) +
                                             eulerZ * static_cast<double>(frame.northZ);
        fineSmoothedInOut[cellIndex].north -= eulerX * static_cast<double>(frame.eastX) +
                                              eulerY * static_cast<double>(frame.eastY) +
                                              eulerZ * static_cast<double>(frame.eastZ);
    }
}

inline void computeBlock3x3RowProduct(const RigidPlateMultigridLevel& level, std::uint32_t nodeIndex,
                                      const double* solutionData, double& productXOut, double& productYOut,
                                      double& productZOut) noexcept {
    const auto& diagonal = level.diagonalBlocks[nodeIndex];
    const double selfX = solutionData[static_cast<std::size_t>(nodeIndex) * 3U + 0U];
    const double selfY = solutionData[static_cast<std::size_t>(nodeIndex) * 3U + 1U];
    const double selfZ = solutionData[static_cast<std::size_t>(nodeIndex) * 3U + 2U];
    double productX = diagonal[0] * selfX + diagonal[1] * selfY + diagonal[2] * selfZ;
    double productY = diagonal[3] * selfX + diagonal[4] * selfY + diagonal[5] * selfZ;
    double productZ = diagonal[6] * selfX + diagonal[7] * selfY + diagonal[8] * selfZ;
    const std::uint32_t rowBegin = level.rowOffsets[nodeIndex];
    const std::uint32_t rowEnd = level.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
    accumulateOffDiagonalBlocks3x3(level, rowBegin, rowEnd, solutionData, productX, productY, productZ);
    productXOut = productX;
    productYOut = productY;
    productZOut = productZ;
}

[[nodiscard]] inline hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::FixedTag<double, 2>> computeFineTangentActionPair(
    const MembraneSolverWorkspace& membraneWorkspace, const TangentVector2D* inputData,
    std::uint32_t cellIndex) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto selfVector = inputData[cellIndex];
    const auto diagonal = membraneWorkspace.diagonalBlocks[cellIndex];
    const double initialEast = diagonal.eastEast * selfVector.east + diagonal.eastNorth * selfVector.north;
    const double initialNorth = diagonal.eastNorth * selfVector.east + diagonal.northNorth * selfVector.north;
    auto forceEven = highway::InterleaveLower(doublePairTag, highway::Set(doublePairTag, initialEast),
                                              highway::Set(doublePairTag, initialNorth));
    auto forceOdd = highway::Zero(doublePairTag);

    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
    const std::uint32_t* neighborIndices = membraneWorkspace.geometry->neighborIndices.data() + baseSlot;
    const ActiveTangentMembraneLink* activeLinks = membraneWorkspace.activeLinks.data() + baseSlot;
    // Dual 2-wide Highway FMA accumulators halve the 6-slot dependency chain while keeping deterministic slot sums.
    for (std::uint8_t slot = 0U; slot < 6U; slot += 2U) {
        const auto neighborEven = inputData[neighborIndices[slot]];
        const auto& linkEven = activeLinks[slot];
        const double projectionEven =
            neighborEven.east * linkEven.tangentNeighborEast + neighborEven.north * linkEven.tangentNeighborNorth;
        const auto scaledEven = highway::LoadU(doublePairTag, &linkEven.scaledTangentSelfEast);
        forceEven = highway::MulAdd(scaledEven, highway::Set(doublePairTag, projectionEven), forceEven);

        const auto neighborOdd = inputData[neighborIndices[slot + 1U]];
        const auto& linkOdd = activeLinks[slot + 1U];
        const double projectionOdd =
            neighborOdd.east * linkOdd.tangentNeighborEast + neighborOdd.north * linkOdd.tangentNeighborNorth;
        const auto scaledOdd = highway::LoadU(doublePairTag, &linkOdd.scaledTangentSelfEast);
        forceOdd = highway::MulAdd(scaledOdd, highway::Set(doublePairTag, projectionOdd), forceOdd);
    }
    return highway::Add(forceEven, forceOdd);
}

inline void computeFineTangentAction(const MembraneSolverWorkspace& membraneWorkspace, const TangentVector2D* inputData,
                                     std::uint32_t cellIndex, double& actionEastOut, double& actionNorthOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const auto combined = computeFineTangentActionPair(membraneWorkspace, inputData, cellIndex);
    actionEastOut = highway::ExtractLane(combined, 0);
    actionNorthOut = highway::ExtractLane(combined, 1);
}

// Chunk-local forward Block-2x2 Gauss-Seidel pre-smooth (M_L = blockdiag_c(D_c + L_c) from x = 0): strictly SPD
// across chunk boundaries for rank-1 central-force spring membranes (M_L + M_L^T - A = D - A_cross >= C > 0) and 100%
// 1T == NT bitwise identical because chunk boundaries depend solely on cellCount.
inline void relaxFineChunkForwardGaussSeidelNode(const MembraneSolverWorkspace& membraneWorkspace,
                                                 std::uint32_t beginCell, std::uint32_t cellIndex, double residualEast,
                                                 double residualNorth, TangentVector2D* fineSmoothedData) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    auto offDiagonalForce = highway::Zero(doublePairTag);
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
    const std::uint32_t* neighborIndices = membraneWorkspace.geometry->neighborIndices.data() + baseSlot;
    const ActiveTangentMembraneLink* activeLinks = membraneWorkspace.activeLinks.data() + baseSlot;
    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
        const std::uint32_t neighbor = neighborIndices[slot];
        if (neighbor >= beginCell && neighbor < cellIndex) {
            const auto neighborVector = fineSmoothedData[neighbor];
            const auto& link = activeLinks[slot];
            const double projection =
                neighborVector.east * link.tangentNeighborEast + neighborVector.north * link.tangentNeighborNorth;
            const auto scaledSelf = highway::LoadU(doublePairTag, &link.scaledTangentSelfEast);
            offDiagonalForce = highway::MulAdd(scaledSelf, highway::Set(doublePairTag, projection), offDiagonalForce);
        }
    }
    const double adjustedEast = residualEast - highway::ExtractLane(offDiagonalForce, 0);
    const double adjustedNorth = residualNorth - highway::ExtractLane(offDiagonalForce, 1);
    const auto& inverse = membraneWorkspace.inverseBlocks[cellIndex];
    fineSmoothedData[cellIndex] = TangentVector2D{
        .east = inverse.eastEast * adjustedEast + inverse.eastNorth * adjustedNorth,
        .north = inverse.eastNorth * adjustedEast + inverse.northNorth * adjustedNorth,
    };
}

// Exact adjoint chunk-local backward Block-2x2 Gauss-Seidel post-smooth (z = y + M_L^{-T} (r - A y)): evaluates
// z_i = D_i^{-1} (r_i - sum_{j in (i, endCell)} A_ij z_j - sum_{other j} A_ij y_j) in one zero-scratch 6-slot sweep.
[[nodiscard]] inline hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::FixedTag<double, 2>>
relaxFineChunkBackwardGaussSeidelNodePair(const MembraneSolverWorkspace& membraneWorkspace, std::uint32_t endCell,
                                          std::uint32_t cellIndex, const TangentVector2D* residualData,
                                          const TangentVector2D* smoothedData, TangentVector2D* outputData) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    auto offDiagonalEven = highway::Zero(doublePairTag);
    auto offDiagonalOdd = highway::Zero(doublePairTag);
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
    const std::uint32_t* neighborIndices = membraneWorkspace.geometry->neighborIndices.data() + baseSlot;
    const ActiveTangentMembraneLink* activeLinks = membraneWorkspace.activeLinks.data() + baseSlot;
    for (std::uint8_t slot = 0U; slot < 6U; slot += 2U) {
        const std::uint32_t neighborEvenIndex = neighborIndices[slot];
        const auto neighborEven = (neighborEvenIndex > cellIndex && neighborEvenIndex < endCell)
                                      ? outputData[neighborEvenIndex]
                                      : smoothedData[neighborEvenIndex];
        const auto& linkEven = activeLinks[slot];
        const double projectionEven =
            neighborEven.east * linkEven.tangentNeighborEast + neighborEven.north * linkEven.tangentNeighborNorth;
        const auto scaledEven = highway::LoadU(doublePairTag, &linkEven.scaledTangentSelfEast);
        offDiagonalEven = highway::MulAdd(scaledEven, highway::Set(doublePairTag, projectionEven), offDiagonalEven);

        const std::uint32_t neighborOddIndex = neighborIndices[slot + 1U];
        const auto neighborOdd = (neighborOddIndex > cellIndex && neighborOddIndex < endCell)
                                     ? outputData[neighborOddIndex]
                                     : smoothedData[neighborOddIndex];
        const auto& linkOdd = activeLinks[slot + 1U];
        const double projectionOdd =
            neighborOdd.east * linkOdd.tangentNeighborEast + neighborOdd.north * linkOdd.tangentNeighborNorth;
        const auto scaledOdd = highway::LoadU(doublePairTag, &linkOdd.scaledTangentSelfEast);
        offDiagonalOdd = highway::MulAdd(scaledOdd, highway::Set(doublePairTag, projectionOdd), offDiagonalOdd);
    }
    const auto residualPair = highway::Sub(highway::LoadU(doublePairTag, &residualData[cellIndex].east),
                                           highway::Add(offDiagonalEven, offDiagonalOdd));
    const double adjustedEast = highway::ExtractLane(residualPair, 0);
    const double adjustedNorth = highway::ExtractLane(residualPair, 1);
    const auto& inverse = membraneWorkspace.inverseBlocks[cellIndex];
    const double preconditionedEast = inverse.eastEast * adjustedEast + inverse.eastNorth * adjustedNorth;
    const double preconditionedNorth = inverse.eastNorth * adjustedEast + inverse.northNorth * adjustedNorth;
    const auto preconditionedPair =
        highway::InterleaveLower(doublePairTag, highway::Set(doublePairTag, preconditionedEast),
                                 highway::Set(doublePairTag, preconditionedNorth));
    highway::StoreU(preconditionedPair, doublePairTag, &outputData[cellIndex].east);
    return preconditionedPair;
}

void applyBlock3x3MatrixVector(const RigidPlateMultigridLevel& level, const double* inputData, double* outputData,
                               core::WorkQueue* workQueue);

void smoothBlock3x3ChunkGaussSeidelPre(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                       double* solutionData, core::WorkQueue* workQueue);

void smoothBlock3x3ChunkGaussSeidelPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                        std::vector<double>& solutionInOut, std::vector<double>& scratchInOut,
                                        core::WorkQueue* workQueue);

void smoothFirstLevelPostAndProlongateToFine(const MembraneSolverWorkspace& membraneWorkspace,
                                             const RigidPlateMultigridHierarchy& hierarchy,
                                             const double* rightHandSideData, bool useChunkParallelGaussSeidel,
                                             double* firstLevelSolutionInOut, TangentVector2D* fineSmoothedInOut,
                                             core::WorkQueue* workQueue);

void smoothBlock3x3SerialGaussSeidel(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                     double* solutionData, bool reverse, bool zeroInitialGuess) noexcept;

void restrictCoarseResidualToNextLevel(const RigidPlateMultigridLevel& fineLevel, std::uint32_t nextAggregateCount,
                                       const double* rightHandSideData, const double* currentSolution,
                                       double* nextRightHandSideOut, core::WorkQueue* workQueue,
                                       bool afterForwardZeroGaussSeidel = false,
                                       std::uint32_t forwardGaussSeidelChunkSize = 0U);

void prolongateCoarseCorrectionToFineLevel(const RigidPlateMultigridLevel& fineLevel, const double* coarseCorrection,
                                           double* fineSolutionInOut, core::WorkQueue* workQueue);

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, double* fusedFirstLevelGaussSeidelSolutionOut,
                                      core::WorkQueue* workQueue);

// Highway-vectorized 2-step Notay & Vassilevski (2008) coarse Krylov K-cycle vector inner products and combinations.
[[nodiscard]] bool evaluatePrimaryCoarseKrylovStep(std::size_t dimension, const double* primaryDirectionData,
                                                   const double* primaryActionData, const double* rightHandSideData,
                                                   double* krylovResidualOut, double* solutionOut,
                                                   double& primaryCurvatureOut, double& primaryStepOut) noexcept;

void combineSecondaryCoarseKrylovStep(std::size_t dimension, double primaryCurvature, double primaryStep,
                                      const double* primaryDirectionData, const double* primaryActionData,
                                      const double* krylovResidualData, const double* secondaryDirectionData,
                                      const double* secondaryActionData, double* solutionOut) noexcept;

} // namespace derivean::simulation::columnFracture::detail
