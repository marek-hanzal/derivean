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
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto residualVectorX = highway::Set(doublePairTag, residualX);
    const auto residualVectorY = highway::Set(doublePairTag, residualY);
    const auto residualVectorZ = highway::Set(doublePairTag, residualZ);
    const double column0[2] = {inverseBlock[0], inverseBlock[3]};
    const double column1[2] = {inverseBlock[1], inverseBlock[4]};
    const double column2[2] = {inverseBlock[2], inverseBlock[5]};
    auto pairXY = highway::Mul(highway::LoadU(doublePairTag, column0), residualVectorX);
    pairXY = highway::MulAdd(highway::LoadU(doublePairTag, column1), residualVectorY, pairXY);
    pairXY = highway::MulAdd(highway::LoadU(doublePairTag, column2), residualVectorZ, pairXY);
    pairXY = highway::Mul(highway::Set(doublePairTag, dampingFactor), pairXY);
    alignas(16) double outputXY[2] = {};
    highway::StoreU(pairXY, doublePairTag, outputXY);
    outputX = outputXY[0];
    outputY = outputXY[1];
    outputZ = dampingFactor * (inverseBlock[6] * residualX + inverseBlock[7] * residualY + inverseBlock[8] * residualZ);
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
        const auto neighborPair = highway::LoadU(doublePairTag, neighborPointer);
        const double neighborZ = neighborPointer[2];
        const double* block = offDiagonalBlocks[slot].data();
        pairX = highway::MulAdd(highway::LoadU(doublePairTag, block + 0U), neighborPair, pairX);
        tailX += block[2] * neighborZ;
        pairY = highway::MulAdd(highway::LoadU(doublePairTag, block + 3U), neighborPair, pairY);
        tailY += block[5] * neighborZ;
        pairZ = highway::MulAdd(highway::LoadU(doublePairTag, block + 6U), neighborPair, pairZ);
        tailZ += block[8] * neighborZ;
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
    std::uint32_t rowEnd = level.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
    if (skipUpperTriangle) {
        // CSR rows are sorted strictly ascending; on a forward zero-initial-guess sweep, j >= i is identically 0.
        const std::uint32_t* neighborAggregates = level.neighborAggregates.data();
        std::uint32_t lowerEnd = rowBegin;
        while (lowerEnd < rowEnd && neighborAggregates[lowerEnd] < nodeIndex) {
            ++lowerEnd;
        }
        rowEnd = lowerEnd;
    }
    double offDiagonalX = 0.0;
    double offDiagonalY = 0.0;
    double offDiagonalZ = 0.0;
    accumulateOffDiagonalBlocks3x3(level, rowBegin, rowEnd, solutionData, offDiagonalX, offDiagonalY, offDiagonalZ);
    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], 1.0, rightHandSideData[base + 0U] - offDiagonalX,
                               rightHandSideData[base + 1U] - offDiagonalY, rightHandSideData[base + 2U] - offDiagonalZ,
                               solutionData[base + 0U], solutionData[base + 1U], solutionData[base + 2U]);
}

inline void prolongateAggregateEulerToFineCells(const RigidPlateMultigridHierarchy& hierarchy,
                                                const CompactCoarseTangentFrame* coarseFrames,
                                                std::uint32_t aggregateIndex, double eulerX, double eulerY,
                                                double eulerZ, TangentVector2D* fineSmoothedInOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto eulerVectorX = highway::Set(doublePairTag, eulerX);
    const auto eulerVectorY = highway::Set(doublePairTag, eulerY);
    const auto eulerVectorZ = highway::Set(doublePairTag, eulerZ);
    const std::uint32_t childBegin = hierarchy.firstLevelChildOffsets[aggregateIndex];
    const std::uint32_t childEnd = hierarchy.firstLevelChildOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
    const std::uint32_t* childCells = hierarchy.firstLevelChildCells.data();
    for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
        const std::uint32_t cellIndex = childCells[childSlot];
        const auto& frame = coarseFrames[cellIndex];
        const double basisX[2] = {static_cast<double>(frame.northX), -static_cast<double>(frame.eastX)};
        const double basisY[2] = {static_cast<double>(frame.northY), -static_cast<double>(frame.eastY)};
        const double basisZ[2] = {static_cast<double>(frame.northZ), -static_cast<double>(frame.eastZ)};
        auto updated = highway::MulAdd(eulerVectorX, highway::LoadU(doublePairTag, basisX),
                                       highway::LoadU(doublePairTag, &fineSmoothedInOut[cellIndex].east));
        updated = highway::MulAdd(eulerVectorY, highway::LoadU(doublePairTag, basisY), updated);
        updated = highway::MulAdd(eulerVectorZ, highway::LoadU(doublePairTag, basisZ), updated);
        highway::StoreU(updated, doublePairTag, &fineSmoothedInOut[cellIndex].east);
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

inline void computeBlock3x3JacobiPostUpdate(const RigidPlateMultigridLevel& level, std::uint32_t nodeIndex,
                                            const double* rightHandSideData, double dampingFactor,
                                            const double* currentSolutionData, double& updatedXOut, double& updatedYOut,
                                            double& updatedZOut) noexcept {
    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
    double productX = 0.0;
    double productY = 0.0;
    double productZ = 0.0;
    computeBlock3x3RowProduct(level, nodeIndex, currentSolutionData, productX, productY, productZ);
    double correctionX = 0.0;
    double correctionY = 0.0;
    double correctionZ = 0.0;
    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], dampingFactor,
                               rightHandSideData[base + 0U] - productX, rightHandSideData[base + 1U] - productY,
                               rightHandSideData[base + 2U] - productZ, correctionX, correctionY, correctionZ);
    updatedXOut = currentSolutionData[base + 0U] + correctionX;
    updatedYOut = currentSolutionData[base + 1U] + correctionY;
    updatedZOut = currentSolutionData[base + 2U] + correctionZ;
}

inline void computeFineTangentAction(const MembraneSolverWorkspace& membraneWorkspace, const TangentVector2D* inputData,
                                     std::uint32_t cellIndex, double& actionEastOut, double& actionNorthOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto selfVector = inputData[cellIndex];
    const auto diagonal = membraneWorkspace.diagonalBlocks[cellIndex];
    const double initialForce[2] = {
        diagonal.eastEast * selfVector.east + diagonal.eastNorth * selfVector.north,
        diagonal.eastNorth * selfVector.east + diagonal.northNorth * selfVector.north,
    };
    auto forceEven = highway::LoadU(doublePairTag, initialForce);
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
    alignas(16) double combinedForce[2] = {};
    highway::StoreU(highway::Add(forceEven, forceOdd), doublePairTag, combinedForce);
    actionEastOut = combinedForce[0];
    actionNorthOut = combinedForce[1];
}

void applyBlock3x3MatrixVector(const RigidPlateMultigridLevel& level, const double* inputData, double* outputData,
                               core::WorkQueue* workQueue);

void smoothBlock3x3JacobiPre(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                             double* solutionData, double dampingFactor, core::WorkQueue* workQueue);

void smoothBlock3x3JacobiPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                              double dampingFactor, std::vector<double>& solutionInOut,
                              std::vector<double>& scratchInOut, core::WorkQueue* workQueue);

void smoothFirstLevelPostAndProlongateToFine(const MembraneSolverWorkspace& membraneWorkspace,
                                             const RigidPlateMultigridHierarchy& hierarchy,
                                             const double* rightHandSideData, double dampingFactor,
                                             bool useParallelBlockJacobi, double* firstLevelSolutionInOut,
                                             TangentVector2D* fineSmoothedInOut, core::WorkQueue* workQueue);

void smoothBlock3x3SerialGaussSeidel(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                     double* solutionData, bool reverse, bool zeroInitialGuess) noexcept;

void restrictCoarseResidualToNextLevel(const RigidPlateMultigridLevel& fineLevel, std::uint32_t nextAggregateCount,
                                       const double* rightHandSideData, const double* currentSolution,
                                       double* nextRightHandSideOut, core::WorkQueue* workQueue,
                                       bool afterForwardZeroGaussSeidel = false);

void prolongateCoarseCorrectionToFineLevel(const RigidPlateMultigridLevel& fineLevel, const double* coarseCorrection,
                                           double* fineSolutionInOut, core::WorkQueue* workQueue);

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, double* fusedFirstLevelJacobiSolutionOut,
                                      double firstLevelJacobiDampingFactor, core::WorkQueue* workQueue);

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
