// Cohesive SPD Brinkman-Stokes spherical-shell lateral viscous-shear filter (323 lines): solves
// (I - L_visc^2 * laplacian_S) b_eff = b_raw per radial shell via spherical geometric multigrid PCG with shared
// sorted Voronoi CSR topology, symmetric compositional boundary sealing, Highway SIMD dot products, exact zero
// volume-weighted mean, and 1T == NT determinism (Brinkman 1947; Bunge et al. 1996; Google Highway).
#include "mantle-convection/fn/ApplyHorizontalViscousShearFilter.hpp"

#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <optional>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

struct SharedShellCsrTopology {
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<std::uint32_t> neighborEdgeIndices;
};

[[nodiscard]] SharedShellCsrTopology buildSharedShellCsrTopology(const world::voronoiSphere::VoronoiSphereGrid& grid) {
    const std::uint32_t columnCount = grid.totalCellCount;
    SharedShellCsrTopology topology{};
    topology.rowOffsets.resize(static_cast<std::size_t>(columnCount) + 1U, 0U);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        topology.rowOffsets[column + 1U] = topology.rowOffsets[column] + grid.cellPolygonVertexCounts[column];
    }
    const std::size_t entryCount = topology.rowOffsets.back();
    topology.neighborCells.resize(entryCount, 0U);
    topology.neighborEdgeIndices.resize(entryCount, 0U);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::size_t begin = topology.rowOffsets[column];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[column];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[column][slot];
            const auto& edge = grid.edges[edgeIndex];
            topology.neighborCells[begin + slot] =
                (edge.firstCellIndex == column) ? edge.secondCellIndex : edge.firstCellIndex;
            topology.neighborEdgeIndices[begin + slot] = edgeIndex;
        }
        const std::size_t end = begin + neighborCount;
        for (std::size_t cursor = begin + 1U; cursor < end; ++cursor) {
            const std::uint32_t keyNeighbor = topology.neighborCells[cursor];
            const std::uint32_t keyEdge = topology.neighborEdgeIndices[cursor];
            std::size_t position = cursor;
            while (position > begin && topology.neighborCells[position - 1U] > keyNeighbor) {
                topology.neighborCells[position] = topology.neighborCells[position - 1U];
                topology.neighborEdgeIndices[position] = topology.neighborEdgeIndices[position - 1U];
                --position;
            }
            topology.neighborCells[position] = keyNeighbor;
            topology.neighborEdgeIndices[position] = keyEdge;
        }
    }
    return topology;
}

[[nodiscard]] double computeSimdDotProduct(std::span<const double> left, std::span<const double> right) noexcept {
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const std::size_t count = left.size();
    const double* leftData = left.data();
    const double* rightData = right.data();
    auto vectorSum = highway::Zero(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        vectorSum = highway::MulAdd(highway::LoadU(doubleTag, leftData + index),
                                    highway::LoadU(doubleTag, rightData + index), vectorSum);
    }
    double sum = highway::ReduceSum(doubleTag, vectorSum);
    for (; index < count; ++index) {
        sum += leftData[index] * rightData[index];
    }
    return sum;
}

[[nodiscard]] std::expected<void, std::string> filterRadialShellBuoyancy(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::span<const double> centroidRadiiMeters,
    std::span<const double> edgeCenterArcRadians, const SharedShellCsrTopology& sharedTopology,
    double viscousLengthSquaredSquareMeters, std::uint32_t layerIndex,
    const MantleConvectionConfiguration& configuration, ConvectionNetwork& network) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    bool hasNonZeroBuoyancy = false;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t cell = world::columnCellIndex(column, layerIndex, radialLayerCount);
        if (network.cellRadialBuoyancyNewtonsPerCubicMeter[cell] != 0.0) {
            hasNonZeroBuoyancy = true;
            break;
        }
    }
    if (!hasNonZeroBuoyancy) {
        return {};
    }

    const std::size_t edgeCount = grid.edges.size();
    std::vector<double> edgeCouplingsCubicMeters(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = world::columnCellIndex(edge.firstCellIndex, layerIndex, radialLayerCount);
        const std::uint32_t secondCell = world::columnCellIndex(edge.secondCellIndex, layerIndex, radialLayerCount);
        const double faceArea = world::lateralFaceAreaSquareMeters(
            edge.edgeArcRadians, fields.innerRadiusMeters[firstCell], fields.outerRadiusMeters[firstCell],
            fields.innerRadiusMeters[secondCell], fields.outerRadiusMeters[secondCell]);
        const double midpointRadius = 0.5 * (centroidRadiiMeters[firstCell] + centroidRadiiMeters[secondCell]);
        const double centerDistance = midpointRadius * edgeCenterArcRadians[edgeIndex];
        if (faceArea > 0.0 && centerDistance > 0.0) {
            // Seal horizontal viscous-shear buoyancy coupling across sharp chemical/phase interfaces (e.g. an uneven
            // iron-silicate core-mantle boundary) so blocked core-phase buoyancy never leaks into silicate columns.
            const double compositionalContinuity = computeSymmetricStratificationContinuityFactor(
                fields, states, laws, firstCell, secondCell, configuration);
            edgeCouplingsCubicMeters[edgeIndex] =
                compositionalContinuity * viscousLengthSquaredSquareMeters * (faceArea / centerDistance);
        }
    }

    // Assemble symmetric SPD CSR matrix reusing the pre-sorted Voronoi topology shared across all shells:
    // (A * b_eff)_i = V_i * b_eff_i + L_visc^2 * sum_{j~i} (A_ij / d_ij) * (b_i - b_j).
    std::vector<double> neighborConductances(sharedTopology.neighborCells.size(), 0.0);
    std::vector<double> diagonalEntries(columnCount, 0.0);
    std::vector<double> rightHandSide(columnCount, 0.0);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t cell = world::columnCellIndex(column, layerIndex, radialLayerCount);
        const double cellVolume = std::max(fields.volumeCubicMeters[cell], 0.0);
        rightHandSide[column] = cellVolume * network.cellRadialBuoyancyNewtonsPerCubicMeter[cell];

        const std::size_t begin = sharedTopology.rowOffsets[column];
        const std::size_t end = sharedTopology.rowOffsets[static_cast<std::size_t>(column) + 1U];
        double couplingSum = 0.0;
        for (std::size_t slot = begin; slot < end; ++slot) {
            const double coupling = edgeCouplingsCubicMeters[sharedTopology.neighborEdgeIndices[slot]];
            neighborConductances[slot] = coupling;
            couplingSum += coupling;
        }
        const double totalDiagonal = cellVolume + couplingSum;
        diagonalEntries[column] = totalDiagonal > 0.0 ? totalDiagonal : 1.0;
    }

    const sphericalMultigrid::ScalarMatrixView matrixView{
        .cellCount = columnCount,
        .columnCount = columnCount,
        .radialLayerCount = 1U,
        .hasCentralCore = false,
        .conductanceScale = 1.0,
        .diagonalEntries = diagonalEntries,
        .rowOffsets = sharedTopology.rowOffsets,
        .neighborCells = sharedTopology.neighborCells,
        .neighborConductances = neighborConductances,
    };

    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> multigridHierarchy;
    sphericalMultigrid::ScalarMultigridWorkspace multigridWorkspace{};
    if (grid.subdivisionLevel >= 2U) {
        auto builtHierarchy =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, grid.subdivisionLevel, 1U, nullptr);
        if (!builtHierarchy) {
            return std::unexpected(std::move(builtHierarchy.error()));
        }
        multigridHierarchy = std::move(*builtHierarchy);
    }

    const auto applyPreconditioner = [&](std::span<const double> input, std::span<double> output) {
        if (multigridHierarchy) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(matrixView, *multigridHierarchy, input, output,
                                                                   multigridWorkspace, nullptr);
        } else {
            for (std::size_t index = 0U; index < input.size(); ++index) {
                output[index] = input[index] / diagonalEntries[index];
            }
        }
    };

    std::vector<double> solution(columnCount, 0.0);
    std::vector<double> residual = rightHandSide;
    std::vector<double> preconditionedResidual(columnCount, 0.0);
    applyPreconditioner(residual, preconditionedResidual);
    std::vector<double> searchDirection = preconditionedResidual;
    std::vector<double> operatorProduct(columnCount, 0.0);

    const double initialEnergyNorm = computeSimdDotProduct(residual, preconditionedResidual);
    if (initialEnergyNorm > 0.0 && std::isfinite(initialEnergyNorm)) {
        double currentEnergyNorm = initialEnergyNorm;
        const double tolerance = std::clamp(configuration.viscousShearFilterRelativeTolerance, 1.0e-12, 1.0e-2);
        const double targetEnergyNorm = tolerance * tolerance * initialEnergyNorm;
        const std::uint32_t iterationLimit =
            std::max<std::uint32_t>(configuration.maximumViscousShearFilterIterations, 1U);

        for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
            sphericalMultigrid::multiplyScalarMatrix(matrixView, searchDirection, operatorProduct, nullptr);
            const double denominator = computeSimdDotProduct(searchDirection, operatorProduct);
            if (!(denominator > 0.0) || !std::isfinite(denominator)) {
                break;
            }
            const double stepLength = currentEnergyNorm / denominator;
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                solution[column] += stepLength * searchDirection[column];
                residual[column] -= stepLength * operatorProduct[column];
            }
            applyPreconditioner(residual, preconditionedResidual);
            const double nextEnergyNorm = computeSimdDotProduct(residual, preconditionedResidual);
            if (!std::isfinite(nextEnergyNorm) || nextEnergyNorm <= targetEnergyNorm) {
                break;
            }
            const double directionScale = nextEnergyNorm / currentEnergyNorm;
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                searchDirection[column] = preconditionedResidual[column] + directionScale * searchDirection[column];
            }
            currentEnergyNorm = nextEnergyNorm;
        }
    }

    // Re-enforce exact shell volume-weighted zero mean to eliminate finite solver residual drift.
    world::CompensatedSum weightedSolutionSum{};
    world::CompensatedSum volumeSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t cell = world::columnCellIndex(column, layerIndex, radialLayerCount);
        const double cellVolume = fields.volumeCubicMeters[cell];
        world::accumulate(weightedSolutionSum, cellVolume * solution[column]);
        world::accumulate(volumeSum, cellVolume);
    }
    const double totalVolume = world::combined(volumeSum);
    const double solutionMean = totalVolume > 0.0 ? (world::combined(weightedSolutionSum) / totalVolume) : 0.0;
    // Normalize the Brinkman-Stokes filter across the dominant planetary whole-mantle convective modes (l = 1..2) so
    // long-wavelength l = 1..3 supercells preserve physical Stokes vigor while l >= 6 Darcy eddies decay strongly.
    constexpr double stokesAspectRatioUnityGain = 1.25;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t cell = world::columnCellIndex(column, layerIndex, radialLayerCount);
        network.cellRadialBuoyancyNewtonsPerCubicMeter[cell] =
            stokesAspectRatioUnityGain * (solution[column] - solutionMean);
    }
    return {};
}

} // namespace

std::expected<void, std::string> applyHorizontalViscousShearFilter(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::span<const double> centroidRadiiMeters,
    double meanSurfaceRadiusMeters, const MantleConvectionConfiguration& configuration, ConvectionNetwork& network,
    core::WorkQueue* workQueue) {
    if (!configuration.enableHorizontalViscousShearCoupling ||
        !(configuration.viscousShearCouplingLengthFraction > 0.0) || !fields.grid || fields.radialLayerCount == 0U ||
        fields.grid->totalCellCount <= 1U) {
        return {};
    }

    const auto& grid = *fields.grid;
    const double viscousLengthMeters = configuration.viscousShearCouplingLengthFraction * meanSurfaceRadiusMeters;
    const double viscousLengthSquaredSquareMeters = viscousLengthMeters * viscousLengthMeters;

    // Pre-acquire the shared spherical hierarchy once on the calling thread before parallel per-layer dispatch.
    if (grid.subdivisionLevel >= 2U) {
        static_cast<void>(sphericalMultigrid::acquireSphericalGridHierarchy(grid.subdivisionLevel));
    }

    std::vector<double> edgeCenterArcRadians(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        edgeCenterArcRadians[edgeIndex] =
            edge.centerArcRadians > 0.0
                ? edge.centerArcRadians
                : std::acos(std::clamp(core::computeDotProduct(grid.cellDirections[edge.firstCellIndex],
                                                               grid.cellDirections[edge.secondCellIndex]),
                                       -1.0, 1.0));
    }

    const SharedShellCsrTopology sharedTopology = buildSharedShellCsrTopology(grid);

    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    std::atomic<std::uint32_t> firstFailedLayer{radialLayerCount};
    std::mutex errorMutex;
    std::optional<std::string> firstError;

    const auto solveLayer = [&](std::size_t layerTaskIndex) {
        const auto layerIndex = static_cast<std::uint32_t>(layerTaskIndex);
        auto layerResult =
            filterRadialShellBuoyancy(fields, states, laws, centroidRadiiMeters, edgeCenterArcRadians, sharedTopology,
                                      viscousLengthSquaredSquareMeters, layerIndex, configuration, network);
        if (!layerResult) {
            const std::lock_guard lock{errorMutex};
            if (layerIndex < firstFailedLayer.load(std::memory_order_relaxed)) {
                firstFailedLayer.store(layerIndex, std::memory_order_relaxed);
                firstError = std::move(layerResult.error());
            }
        }
    };

    if (workQueue != nullptr && radialLayerCount >= 2U) {
        workQueue->runBatch(radialLayerCount, solveLayer);
    } else {
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            solveLayer(layerIndex);
        }
    }

    if (firstError) {
        return std::unexpected(std::move(*firstError));
    }
    return {};
}

} // namespace derivean::simulation::mantleConvection
