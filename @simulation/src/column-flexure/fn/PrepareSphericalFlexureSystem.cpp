#include "column-flexure/fn/SphericalFlexureInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cassert>

namespace derivean::simulation::columnFlexure::detail {

bool prepareSphericalFlexureSystem(const sphericalMultigrid::CompactScalarLaplacianGeometry& laplacianGeometry,
                                   std::uint32_t cellCount, std::size_t chunkSize,
                                   std::span<const double> flexuralRigidityNewtonMeters,
                                   double foundationStiffnessDensity, std::span<const double> rightHandSideNewtons,
                                   std::span<const double> membraneStiffnessNewtonsPerCubicMeter, bool useWarmStart,
                                   std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace,
                                   core::WorkQueue* workQueue, double& rightHandNormSquaredOutput) {
    const auto* cells = laplacianGeometry.cells.data();
    assert(membraneStiffnessNewtonsPerCubicMeter.empty() || membraneStiffnessNewtonsPerCubicMeter.size() == cellCount);
    const bool hasMembraneStiffness =
        !membraneStiffnessNewtonsPerCubicMeter.empty() && membraneStiffnessNewtonsPerCubicMeter.size() == cellCount;
    const double* membraneStiffnessPointer =
        hasMembraneStiffness ? membraneStiffnessNewtonsPerCubicMeter.data() : nullptr;

    // Pass 1: Precompute D_i / A_i, foundation + membrane diagonal A_i * (rho_m * g + k_mem,i), and check if bending
    // rigidity is nonzero anywhere.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRigidity = 0.0;
            world::CompensatedSum localRightHandNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(cells[cellIndex].cellAreaSquareMeters, 1.0);
                const double rigidity = std::max(flexuralRigidityNewtonMeters[cellIndex], 0.0);
                const double membraneStiffnessDensity =
                    hasMembraneStiffness ? std::max(membraneStiffnessPointer[cellIndex], 0.0) : 0.0;
                workspace.bendingWeightNewtonsPerMeter[cellIndex] = rigidity / area;
                workspace.foundationStiffnessNewtonsPerMeter[cellIndex] =
                    area * (foundationStiffnessDensity + membraneStiffnessDensity);
                localMaximumRigidity = std::max(localMaximumRigidity, rigidity);
                const double rightHandValue = rightHandSideNewtons[cellIndex];
                world::accumulate(localRightHandNorm, rightHandValue * rightHandValue);
            }
            workspace.chunkSecondarySums[chunkIndex] = localMaximumRigidity;
            workspace.chunkPrimarySums[chunkIndex] = world::combined(localRightHandNorm);
        });

    const double rightHandNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    rightHandNormSquaredOutput = rightHandNormSquared;
    if (!(rightHandNormSquared > 1.0e-30)) {
        std::fill(downwardDeflectionMeters.begin(), downwardDeflectionMeters.end(), 0.0);
        return false;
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
        return false;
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
    return true;
}

} // namespace derivean::simulation::columnFlexure::detail
