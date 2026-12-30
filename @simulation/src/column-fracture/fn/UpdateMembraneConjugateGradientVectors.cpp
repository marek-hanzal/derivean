#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {
namespace {

void addCoarseRigidPlateVelocity(std::int32_t plateIndex, const CompactCoarseTangentFrame& frame,
                                 const double* coarseEulerPointer, double& velocityEastInOut,
                                 double& velocityNorthInOut) noexcept {
    if (plateIndex < 0) {
        return;
    }
    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
    const double omegaX = coarseEulerPointer[offset + 0U];
    const double omegaY = coarseEulerPointer[offset + 1U];
    const double omegaZ = coarseEulerPointer[offset + 2U];
    velocityEastInOut += omegaX * static_cast<double>(frame.northX) + omegaY * static_cast<double>(frame.northY) +
                         omegaZ * static_cast<double>(frame.northZ);
    velocityNorthInOut -= omegaX * static_cast<double>(frame.eastX) + omegaY * static_cast<double>(frame.eastY) +
                          omegaZ * static_cast<double>(frame.eastZ);
}

template <bool InitializeSearch>
void runSearchDirectionUpdate(std::uint32_t cellCount, bool useCoarseSpace, double searchBeta,
                              MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const auto* preconditionedPointer = workspace.preconditioned.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const std::int32_t* platePointer = useCoarseSpace ? workspace.coarseSpace.cellPlateIndices.data() : nullptr;
    const double* coarseEulerPointer = useCoarseSpace ? workspace.coarseSpace.coarseEulerVector.data() : nullptr;
    auto* searchPointer = workspace.search.data();

    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        if (!useCoarseSpace) {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const std::size_t scalarBegin = static_cast<std::size_t>(begin) * 2U;
            const std::size_t scalarEnd = static_cast<std::size_t>(end) * 2U;
            const double* sourceScalars = &preconditionedPointer[0].east;
            double* destinationScalars = &searchPointer[0].east;
            std::size_t index = scalarBegin;
            if constexpr (InitializeSearch) {
                (void)searchBeta;
                for (; index + laneCount <= scalarEnd; index += laneCount) {
                    highway::StoreU(highway::LoadU(doubleTag, sourceScalars + index), doubleTag,
                                    destinationScalars + index);
                }
                for (; index < scalarEnd; ++index) {
                    destinationScalars[index] = sourceScalars[index];
                }
            } else {
                const auto betaVector = highway::Set(doubleTag, searchBeta);
                for (; index + laneCount <= scalarEnd; index += laneCount) {
                    const auto updated =
                        highway::MulAdd(betaVector, highway::LoadU(doubleTag, destinationScalars + index),
                                        highway::LoadU(doubleTag, sourceScalars + index));
                    highway::StoreU(updated, doubleTag, destinationScalars + index);
                }
                for (; index < scalarEnd; ++index) {
                    destinationScalars[index] = sourceScalars[index] + destinationScalars[index] * searchBeta;
                }
            }
            return;
        }

        const highway::FixedTag<double, 2> doublePairTag;
        const auto betaVector = highway::Set(doublePairTag, searchBeta);
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            double preconditionedComponents[2] = {
                preconditionedPointer[cellIndex].east,
                preconditionedPointer[cellIndex].north,
            };
            addCoarseRigidPlateVelocity(platePointer[cellIndex], coarseFramePointer[cellIndex], coarseEulerPointer,
                                        preconditionedComponents[0], preconditionedComponents[1]);
            const auto preconditionedPair = highway::LoadU(doublePairTag, preconditionedComponents);
            if constexpr (InitializeSearch) {
                (void)betaVector;
                highway::StoreU(preconditionedPair, doublePairTag, &searchPointer[cellIndex].east);
            } else {
                const auto updated = highway::MulAdd(
                    betaVector, highway::LoadU(doublePairTag, &searchPointer[cellIndex].east), preconditionedPair);
                highway::StoreU(updated, doublePairTag, &searchPointer[cellIndex].east);
            }
        }
    });
}

template <bool AdvanceSolution>
void runResidualChunksAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                      double stepAlpha, MembraneSolverWorkspace& workspace,
                                      core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;

    const std::size_t coarseDimension =
        useCoarseSpace ? static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U : 0U;
    const auto* actionPointer = workspace.action.data();
    const auto* inversePointer = workspace.inverseBlocks.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const std::int32_t* platePointer = useCoarseSpace ? workspace.coarseSpace.cellPlateIndices.data() : nullptr;
    auto* solutionPointer = workspace.solution.data();
    const auto* searchPointer = workspace.search.data();
    auto* residualPointer = workspace.residual.data();
    auto* preconditionedPointer = workspace.preconditioned.data();
    double* chunkTorqueBufferPointer = useCoarseSpace ? workspace.coarseSpace.chunkPlateTorqueBuffer.data() : nullptr;
    double* chunkResidualSumsPointer = workspace.chunkResidualSums.data();
    double* chunkRhoSumsPointer = workspace.chunkRhoSums.data();
    double* chunkMaximumAbsoluteResidualPointer = workspace.chunkMaximumAbsoluteResidual.data();

    if constexpr (!AdvanceSolution) {
        (void)stepAlpha;
    }

    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            auto residualSum = highway::Zero(doublePairTag);
            auto residualError = highway::Zero(doublePairTag);
            auto rhoSum = highway::Zero(doublePairTag);
            auto rhoError = highway::Zero(doublePairTag);
            const auto alphaVector = highway::Set(doublePairTag, stepAlpha);
            double* localTorque = useCoarseSpace ? (chunkTorqueBufferPointer + chunkIndex * coarseDimension) : nullptr;
            if (localTorque != nullptr) {
                std::fill(localTorque, localTorque + coarseDimension, 0.0);
            }
            const auto updateCellResidual = [&](std::uint32_t cellIndex) noexcept {
                auto residualPair = highway::LoadU(doublePairTag, &residualPointer[cellIndex].east);
                if constexpr (AdvanceSolution) {
                    const auto updatedSolution =
                        highway::MulAdd(alphaVector, highway::LoadU(doublePairTag, &searchPointer[cellIndex].east),
                                        highway::LoadU(doublePairTag, &solutionPointer[cellIndex].east));
                    highway::StoreU(updatedSolution, doublePairTag, &solutionPointer[cellIndex].east);
                    residualPair = highway::NegMulAdd(
                        alphaVector, highway::LoadU(doublePairTag, &actionPointer[cellIndex].east), residualPair);
                } else {
                    (void)alphaVector;
                    residualPair =
                        highway::Sub(residualPair, highway::LoadU(doublePairTag, &actionPointer[cellIndex].east));
                }
                highway::StoreU(residualPair, doublePairTag, &residualPointer[cellIndex].east);
                accumulateSimdTwoSumPair(doublePairTag, highway::Mul(residualPair, residualPair), residualSum,
                                         residualError);
                if (localTorque != nullptr) {
                    alignas(16) double components[2] = {};
                    highway::StoreU(residualPair, doublePairTag, components);
                    accumulateCoarsePlateTorque(platePointer[cellIndex], coarseFramePointer[cellIndex], components[0],
                                                components[1], localTorque);
                }
                return residualPair;
            };
            if (hasValidMultigrid) {
                auto maximumPair = highway::Zero(doublePairTag);
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto residualPair = updateCellResidual(cellIndex);
                    maximumPair = highway::Max(maximumPair, highway::Abs(residualPair));
                }
                chunkMaximumAbsoluteResidualPointer[chunkIndex] = highway::ReduceMax(doublePairTag, maximumPair);
            } else {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto residualPair = updateCellResidual(cellIndex);
                    alignas(16) double residualComponents[2] = {};
                    highway::StoreU(residualPair, doublePairTag, residualComponents);
                    const auto inverseBlock = inversePointer[cellIndex];
                    const double preconditionedComponents[2] = {
                        inverseBlock.eastEast * residualComponents[0] + inverseBlock.eastNorth * residualComponents[1],
                        inverseBlock.eastNorth * residualComponents[0] +
                            inverseBlock.northNorth * residualComponents[1],
                    };
                    const auto preconditionedPair = highway::LoadU(doublePairTag, preconditionedComponents);
                    highway::StoreU(preconditionedPair, doublePairTag, &preconditionedPointer[cellIndex].east);
                    accumulateSimdTwoSumPair(doublePairTag, highway::Mul(residualPair, preconditionedPair), rhoSum,
                                             rhoError);
                }
                chunkRhoSumsPointer[chunkIndex] = reduceSimdTwoSumPair(doublePairTag, rhoSum, rhoError);
            }
            chunkResidualSumsPointer[chunkIndex] = reduceSimdTwoSumPair(doublePairTag, residualSum, residualError);
        });
}

} // namespace

void initializeSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace,
                                                 MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runSearchDirectionUpdate<true>(cellCount, useCoarseSpace, 0.0, workspace, workQueue);
}

void updateSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace, double searchBeta,
                                             MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runSearchDirectionUpdate<false>(cellCount, useCoarseSpace, searchBeta, workspace, workQueue);
}

void computeInitialResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                           MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runResidualChunksAndCoarseTorque<false>(cellCount, hasValidMultigrid, useCoarseSpace, 0.0, workspace, workQueue);
}

void advanceSolutionResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                            double stepAlpha, MembraneSolverWorkspace& workspace,
                                            core::WorkQueue* workQueue) {
    runResidualChunksAndCoarseTorque<true>(cellCount, hasValidMultigrid, useCoarseSpace, stepAlpha, workspace,
                                           workQueue);
}

} // namespace derivean::simulation::columnFracture::detail
