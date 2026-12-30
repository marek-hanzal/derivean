#include "spherical-multigrid/fn/TangentBlockMultigridCycleInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/SmoothTangentBlockLevelInternal.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid::detail {
namespace {

// Piecewise-constant aggregation Galerkin coarsening (P0^T A P0) overestimates smooth-mode energy by ~2x per level
// (Notay 2010, Theorem 2.1); scaling the coarse correction by 1.8 cancels per-level energy inflation while keeping
// the symmetric two-grid preconditioner (2S - SAS) + alpha (I - SA) P M_c P^T (I - AS) strictly SPD for all alpha > 0.
constexpr float coarseCorrectionOverrelaxation = 1.8F;

} // namespace

void prolongAndAddBlockCorrection(std::span<const float> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                  std::span<float> fineSolution, core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::Half<decltype(floatQuadTag)> floatPairTag;

    const auto* parentCells = transfer.parentCoarseCellByFineCell.data();
    const auto* rotations = transfer.coarseToFineTangentRotationsFloat.data();
    const float* coarseData = coarseCorrection.data();
    float* fineData = fineSolution.data();
    dispatchBlockCells(transfer.fineCellCount, workQueue, [&](std::size_t beginFine, std::size_t endFine) noexcept {
        const auto overrelaxVector = highway::Set(floatPairTag, coarseCorrectionOverrelaxation);
        for (std::size_t fineCell = beginFine; fineCell < endFine; ++fineCell) {
            const std::size_t coarseBase = static_cast<std::size_t>(parentCells[fineCell]) * 2U;
            const auto coarsePair = highway::LoadU(floatPairTag, coarseData + coarseBase);
            const auto productQuad = highway::Mul(highway::LoadU(floatQuadTag, rotations[fineCell].data()),
                                                  highway::Combine(floatQuadTag, coarsePair, coarsePair));
            alignas(16) float terms[4] = {};
            highway::StoreU(productQuad, floatQuadTag, terms);
            const float rotatedTerms[2] = {terms[0] + terms[1], terms[2] + terms[3]};
            const auto updatedFine = highway::MulAdd(overrelaxVector, highway::LoadU(floatPairTag, rotatedTerms),
                                                     highway::LoadU(floatPairTag, fineData + fineCell * 2U));
            highway::StoreU(updatedFine, floatPairTag, fineData + fineCell * 2U);
        }
    });
}

void runCoarseBlockCycle(std::size_t coarseLevelIndex, const TangentBlockMultigridHierarchy& hierarchy,
                         std::span<const float> rightHandSide, std::vector<float>& solutionInOut,
                         bool preSmoothedByParent, TangentBlockMultigridWorkspace& workspace,
                         core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    if (coarseLevelIndex == 0U) {
        if (hierarchy.hasCoarsestCholesky) {
            const std::size_t scalarSize = rightHandSide.size();
            workspace.coarsestRightHandSideDouble.resize(scalarSize);
            workspace.coarsestSolutionDouble.resize(scalarSize);
            for (std::size_t index = 0U; index < scalarSize; ++index) {
                workspace.coarsestRightHandSideDouble[index] = static_cast<double>(rightHandSide[index]);
            }
            solveDenseCholesky(hierarchy.coarsestCholesky, workspace.coarsestRightHandSideDouble,
                               workspace.coarsestSolutionDouble);
            const double matrixScale = hierarchy.matrixScale;
            for (std::size_t index = 0U; index < scalarSize; ++index) {
                solutionInOut[index] = static_cast<float>(matrixScale * workspace.coarsestSolutionDouble[index]);
            }
            return;
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(level, rightHandSide, solutionInOut, false);
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(level, rightHandSide, solutionInOut, true);
        }
        return;
    }

    const float dampingFactor = hierarchy.smootherDampingFactor;
    if (!preSmoothedByParent) {
        applyBlockPreSmooth(level, rightHandSide, solutionInOut, workQueue, dampingFactor);
    }
    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& nextLevel = hierarchy.coarseLevels[nextCoarseIndex];
    const auto& transfer = hierarchy.geometry->transfersToCoarser[nextCoarseIndex];
    auto& nextRightHandSide = workspace.coarseRightHandSides[nextCoarseIndex];
    auto& nextSolution = workspace.coarseSolutions[nextCoarseIndex];

    const std::uint32_t repetitions =
        (nextCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    const bool fuseChildPreSmooth =
        (nextCoarseIndex > 0U) && (repetitions == 1U) && (nextLevel.cellCount >= parallelBlockSmoothingCellThreshold);
    computeResidualRestrictAndPreSmooth(level, rightHandSide, solutionInOut, transfer, nextLevel, nextRightHandSide,
                                        nextSolution, fuseChildPreSmooth, dampingFactor, workQueue);
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(nextCoarseIndex, hierarchy, nextRightHandSide, nextSolution,
                            fuseChildPreSmooth && (cycle == 0U), workspace, workQueue);
    }
    prolongAndAddBlockCorrection(nextSolution, transfer, solutionInOut, workQueue);
    applyBlockPostSmooth(level, rightHandSide, solutionInOut, workspace.smootherScratch, workQueue, dampingFactor);
}

void accumulateSerialInnerProduct(std::span<const double> residualForInnerProduct, std::span<const double> solutionOut,
                                  std::vector<double>* chunkInnerProductSumsOut) noexcept {
    if (chunkInnerProductSumsOut == nullptr || residualForInnerProduct.size() != solutionOut.size()) {
        return;
    }
    world::CompensatedSum total{};
    for (std::size_t index = 0U; index < solutionOut.size(); ++index) {
        world::accumulate(total, residualForInnerProduct[index] * solutionOut[index]);
    }
    chunkInnerProductSumsOut->assign(1U, world::combined(total));
}

} // namespace derivean::simulation::sphericalMultigrid::detail
