#include "spherical-multigrid/fn/ScreenedHelmholtzInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {
namespace {

struct ScalarJacobiScratch {
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditioned;
    std::vector<double> search;
    std::vector<double> action;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;
};

} // namespace

std::uint32_t solveWeightedHelmholtzJacobiConjugateGradient(const CompactScalarLaplacianGeometry& geometry,
                                                            std::span<const double> cellWeightsSquareMeters,
                                                            double lengthSquared, double relativeTolerance,
                                                            std::span<const double> rightHandSide,
                                                            std::vector<double>& solution, bool useWarmStart,
                                                            core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.cells.size());
    const auto* cells = geometry.cells.data();
    const double* weights = cellWeightsSquareMeters.data();
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);

    scratchMemory::ScopedPooledVector<double> inverseDiagonalScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> residualScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> preconditionedScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> searchScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> actionScratch(cellCount);
    thread_local scratchMemory::ManagedThreadLocalScratch<ScalarJacobiScratch> jacobiScratchHolder{};
    auto& jacobiScratch = jacobiScratchHolder.get();
    auto& inverseDiagonal = inverseDiagonalScratch.get();
    auto& residual = residualScratch.get();
    auto& preconditioned = preconditionedScratch.get();
    auto& search = searchScratch.get();
    auto& action = actionScratch.get();
    auto& chunkPrimarySums = jacobiScratch.chunkPrimarySums;
    auto& chunkSecondarySums = jacobiScratch.chunkSecondarySums;
    inverseDiagonal.resize(cellCount);
    residual.resize(cellCount);
    preconditioned.resize(cellCount);
    search.resize(cellCount);
    action.resize(cellCount);
    chunkPrimarySums.resize(chunkCount);
    chunkSecondarySums.resize(chunkCount);

    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRightHandSideNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double cellWeight = weights[cellIndex];
                const double weighted = cellWeight * rightHandSide[cellIndex];
                world::accumulate(localRightHandSideNorm, weighted * weighted);
                const double diagonal = cellWeight + lengthSquared * cell.geometricDiagonalSum;
                inverseDiagonal[cellIndex] = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
                residual[cellIndex] = weighted;
            }
            chunkPrimarySums[chunkIndex] = world::combined(localRightHandSideNorm);
        });

    const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
    if (!(rightHandSideNormSquared > 1.0e-30)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        return 0U;
    }
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandSideNormSquared;

    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localResidualNorm{};
            world::CompensatedSum localRho{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double residualValue = residual[cellIndex];
                if (useWarmStart) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = solution[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - solution[cell.neighborCellIndices[slot]]);
                    }
                    residualValue -= weights[cellIndex] * selfValue + lengthSquared * laplacianTerm;
                    residual[cellIndex] = residualValue;
                }
                world::accumulate(localResidualNorm, residualValue * residualValue);
                const double preconditionedValue = inverseDiagonal[cellIndex] * residualValue;
                preconditioned[cellIndex] = preconditionedValue;
                search[cellIndex] = preconditionedValue;
                world::accumulate(localRho, residualValue * preconditionedValue);
            }
            chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
            chunkSecondarySums[chunkIndex] = world::combined(localRho);
        });

    if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
        return 0U;
    }
    double rhoCurrent = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);

    std::uint32_t completedIterations = 0U;
    for (std::uint32_t iteration = 0U; iteration < maximumHelmholtzSolverIterations; ++iteration) {
        if (!(rhoCurrent > 1.0e-60)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDenominator{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = search[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - search[cell.neighborCellIndices[slot]]);
                    }
                    const double result = weights[cellIndex] * selfValue + lengthSquared * laplacianTerm;
                    action[cellIndex] = result;
                    world::accumulate(localDenominator, selfValue * result);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localDenominator);
            });

        const double denominator = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = rhoCurrent / denominator;

        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidualNorm{};
                world::CompensatedSum localNextRho{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    solution[cellIndex] += stepAlpha * search[cellIndex];
                    const double updatedResidual = residual[cellIndex] - stepAlpha * action[cellIndex];
                    residual[cellIndex] = updatedResidual;
                    world::accumulate(localResidualNorm, updatedResidual * updatedResidual);
                    const double preconditionedValue = inverseDiagonal[cellIndex] * updatedResidual;
                    preconditioned[cellIndex] = preconditionedValue;
                    world::accumulate(localNextRho, updatedResidual * preconditionedValue);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
                chunkSecondarySums[chunkIndex] = world::combined(localNextRho);
            });

        completedIterations = iteration + 1U;
        if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
            break;
        }
        const double rhoNext = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);
        const double beta = rhoNext / rhoCurrent;
        rhoCurrent = rhoNext;

        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    search[cellIndex] = preconditioned[cellIndex] + beta * search[cellIndex];
                }
            });
    }
    return completedIterations;
}

} // namespace derivean::simulation::sphericalMultigrid::detail
