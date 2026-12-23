#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture::detail {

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
    for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
        const std::size_t neighborBase = static_cast<std::size_t>(level.neighborAggregates[slot]) * 3U;
        const auto& offDiagonal = level.offDiagonalBlocks[slot];
        const double neighborX = solutionData[neighborBase + 0U];
        const double neighborY = solutionData[neighborBase + 1U];
        const double neighborZ = solutionData[neighborBase + 2U];
        productX += offDiagonal[0] * neighborX + offDiagonal[1] * neighborY + offDiagonal[2] * neighborZ;
        productY += offDiagonal[3] * neighborX + offDiagonal[4] * neighborY + offDiagonal[5] * neighborZ;
        productZ += offDiagonal[6] * neighborX + offDiagonal[7] * neighborY + offDiagonal[8] * neighborZ;
    }
    productXOut = productX;
    productYOut = productY;
    productZOut = productZ;
}

inline void computeFineTangentAction(const MembraneSolverWorkspace& membraneWorkspace, const TangentVector2D* inputData,
                                     std::uint32_t cellIndex, double& actionEastOut, double& actionNorthOut) noexcept {
    const auto selfVector = inputData[cellIndex];
    const auto diagonal = membraneWorkspace.diagonalBlocks[cellIndex];
    double forceEast = diagonal.eastEast * selfVector.east + diagonal.eastNorth * selfVector.north;
    double forceNorth = diagonal.eastNorth * selfVector.east + diagonal.northNorth * selfVector.north;
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
    const std::uint32_t* neighborIndices = membraneWorkspace.geometry->neighborIndices.data() + baseSlot;
    const ActiveTangentMembraneLink* activeLinks = membraneWorkspace.activeLinks.data() + baseSlot;
    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
        const auto neighborVector = inputData[neighborIndices[slot]];
        const auto& link = activeLinks[slot];
        const double projection =
            neighborVector.east * link.tangentNeighborEast + neighborVector.north * link.tangentNeighborNorth;
        forceEast += link.scaledTangentSelfEast * projection;
        forceNorth += link.scaledTangentSelfNorth * projection;
    }
    actionEastOut = forceEast;
    actionNorthOut = forceNorth;
}

void applyBlock3x3MatrixVector(const RigidPlateMultigridLevel& level, const double* inputData, double* outputData,
                               core::WorkQueue* workQueue);

void smoothBlock3x3JacobiPre(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                             double* solutionData, double dampingFactor, core::WorkQueue* workQueue);

void smoothBlock3x3JacobiPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                              double dampingFactor, std::vector<double>& solutionInOut,
                              std::vector<double>& scratchInOut, core::WorkQueue* workQueue);

void smoothBlock3x3SerialGaussSeidel(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                     double* solutionData, bool reverse, bool zeroInitialGuess) noexcept;

void restrictCoarseResidualToNextLevel(const RigidPlateMultigridLevel& fineLevel, std::uint32_t nextAggregateCount,
                                       const double* rightHandSideData, const double* currentSolution,
                                       double* nextRightHandSideOut, core::WorkQueue* workQueue);

void prolongateCoarseCorrectionToFineLevel(const RigidPlateMultigridLevel& fineLevel, const double* coarseCorrection,
                                           double* fineSolutionInOut, core::WorkQueue* workQueue);

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnFracture::detail
