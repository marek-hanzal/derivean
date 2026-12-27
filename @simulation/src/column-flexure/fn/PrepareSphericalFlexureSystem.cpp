#include "column-flexure/fn/SphericalFlexureInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace derivean::simulation::columnFlexure::detail {

FlexureSystemPreparationStatus prepareSphericalFlexureSystem(
    const sphericalMultigrid::CompactScalarLaplacianGeometry& laplacianGeometry, std::uint32_t cellCount,
    std::size_t chunkSize, std::span<const double> flexuralRigidityNewtonMeters, double foundationStiffnessDensity,
    std::span<const double> rightHandSideNewtons, std::span<const double> membraneStiffnessNewtonsPerCubicMeter,
    std::span<const double> perColumnFoundationStiffnessNewtonsPerCubicMeter, bool useWarmStart,
    std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace, core::WorkQueue* workQueue,
    double& rightHandNormSquaredOutput) {
    const auto* cells = laplacianGeometry.cells.data();
    assert(membraneStiffnessNewtonsPerCubicMeter.empty() || membraneStiffnessNewtonsPerCubicMeter.size() == cellCount);
    assert(perColumnFoundationStiffnessNewtonsPerCubicMeter.empty() ||
           perColumnFoundationStiffnessNewtonsPerCubicMeter.size() == cellCount);
    const bool hasMembraneStiffness =
        !membraneStiffnessNewtonsPerCubicMeter.empty() && membraneStiffnessNewtonsPerCubicMeter.size() == cellCount;
    const double* membraneStiffnessPointer =
        hasMembraneStiffness ? membraneStiffnessNewtonsPerCubicMeter.data() : nullptr;
    const bool hasPerColumnFoundation = !perColumnFoundationStiffnessNewtonsPerCubicMeter.empty() &&
                                        perColumnFoundationStiffnessNewtonsPerCubicMeter.size() == cellCount;
    const double* perColumnFoundationPointer =
        hasPerColumnFoundation ? perColumnFoundationStiffnessNewtonsPerCubicMeter.data() : nullptr;

    // Pass 1: Precompute D_i / A_i, foundation + membrane diagonal A_i * (k_sub,i + k_mem,i), validate finiteness, and
    // check if bending rigidity is nonzero anywhere.
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkInvalidBuffer(chunkCount, 0U);
    std::uint8_t* chunkInvalid = chunkInvalidBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRigidity = 0.0;
            world::CompensatedSum localRightHandNorm{};
            std::uint8_t localInvalid = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(cells[cellIndex].cellAreaSquareMeters, 1.0);
                const double rawRigidity = flexuralRigidityNewtonMeters[cellIndex];
                const double rawMembrane = hasMembraneStiffness ? membraneStiffnessPointer[cellIndex] : 0.0;
                const double rawFoundation =
                    hasPerColumnFoundation ? perColumnFoundationPointer[cellIndex] : foundationStiffnessDensity;
                const double rightHandValue = rightHandSideNewtons[cellIndex];
                if (!std::isfinite(rawRigidity) || !std::isfinite(rawMembrane) || !std::isfinite(rawFoundation) ||
                    !(rawFoundation > 0.0) || !std::isfinite(rightHandValue)) {
                    localInvalid = 1U;
                    continue;
                }
                const double rigidity = std::max(rawRigidity, 0.0);
                const double membraneStiffnessDensity = std::max(rawMembrane, 0.0);
                const double localFoundationDensity = std::max(rawFoundation, 1.0e-12);
                workspace.bendingWeightNewtonsPerMeter[cellIndex] = rigidity / area;
                workspace.foundationStiffnessNewtonsPerMeter[cellIndex] =
                    area * (localFoundationDensity + membraneStiffnessDensity);
                localMaximumRigidity = std::max(localMaximumRigidity, rigidity);
                world::accumulate(localRightHandNorm, rightHandValue * rightHandValue);
            }
            workspace.chunkSecondarySums[chunkIndex] = localMaximumRigidity;
            workspace.chunkPrimarySums[chunkIndex] = world::combined(localRightHandNorm);
            chunkInvalid[chunkIndex] = localInvalid;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkInvalid[chunkIndex] != 0U) {
            return FlexureSystemPreparationStatus::InvalidInput;
        }
    }

    const double rightHandNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    rightHandNormSquaredOutput = rightHandNormSquared;
    if (!std::isfinite(rightHandNormSquared)) {
        return FlexureSystemPreparationStatus::InvalidInput;
    }
    if (!(rightHandNormSquared > 1.0e-30)) {
        std::fill(downwardDeflectionMeters.begin(), downwardDeflectionMeters.end(), 0.0);
        return FlexureSystemPreparationStatus::SolvedDirectly;
    }

    double globalMaximumRigidity = 0.0;
    for (const double value : workspace.chunkSecondarySums) {
        globalMaximumRigidity = std::max(globalMaximumRigidity, value);
    }
    if (!(globalMaximumRigidity > 0.0)) {
        // Exact local isostasy limit (zero elastic rigidity): direct diagonal division in 0 PCG iterations.
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    downwardDeflectionMeters[cellIndex] =
                        rightHandSideNewtons[cellIndex] / workspace.foundationStiffnessNewtonsPerMeter[cellIndex];
                }
            });
        return FlexureSystemPreparationStatus::SolvedDirectly;
    }

    // Pass 2: Compute exact diagonal of K = L * diag(c) * L + diag(f):
    //   K_ii = f_i + c_i * (sum_s g_is)^2 + sum_s c_{j_s} * g_is^2
    // and initialize local-Airy warm start w_0 = b_i / f_i.
    const double* bendingWeightPointer = workspace.bendingWeightNewtonsPerMeter.data();
    const double* foundationPointer = workspace.foundationStiffnessNewtonsPerMeter.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double selfDiagonalSum = cell.geometricDiagonalSum;
                double diagonal =
                    foundationPointer[cellIndex] + bendingWeightPointer[cellIndex] * selfDiagonalSum * selfDiagonalSum;
                for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                    const double factor = cell.geometricEdgeFactors[slot];
                    diagonal += bendingWeightPointer[cell.neighborCellIndices[slot]] * factor * factor;
                }
                workspace.inverseDiagonal[cellIndex] = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
                if (!useWarmStart) {
                    downwardDeflectionMeters[cellIndex] =
                        rightHandSideNewtons[cellIndex] / foundationPointer[cellIndex];
                }
            }
        });
    return FlexureSystemPreparationStatus::ReadyForIterativeSolve;
}

} // namespace derivean::simulation::columnFlexure::detail
