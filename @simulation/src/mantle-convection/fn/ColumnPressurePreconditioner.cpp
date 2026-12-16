#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::mantleConvection {

void assemblePressureProjectionOperator(ConvectionNetwork& network, double gaugeRegularization,
                                        core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    std::vector<std::size_t> rowCounts(totalCells, 0U);
    network.rightHandSideKilogramsPerSecond.assign(totalCells, 0.0);

    for (const auto& face : network.faces) {
        if (face.pressureConductanceKilogramsPerPascalSecond > 0.0) {
            ++rowCounts[face.firstCellIndex];
            ++rowCounts[face.secondCellIndex];
        }
        const double preliminaryMassFlux = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters *
                                           face.preliminaryVelocityMetersPerSecond;
        if (preliminaryMassFlux != 0.0) {
            network.rightHandSideKilogramsPerSecond[face.firstCellIndex] -= preliminaryMassFlux;
            network.rightHandSideKilogramsPerSecond[face.secondCellIndex] += preliminaryMassFlux;
        }
    }

    network.rowOffsets.assign(totalCells + 1U, 0U);
    for (std::size_t row = 0U; row < totalCells; ++row) {
        network.rowOffsets[row + 1U] = network.rowOffsets[row] + rowCounts[row];
    }

    const std::size_t totalEntries = network.rowOffsets.back();
    network.neighborCells.assign(totalEntries, 0U);
    network.neighborConductances.assign(totalEntries, 0.0);
    std::vector<std::size_t> writeCursor = network.rowOffsets;

    for (const auto& face : network.faces) {
        const double conductance = face.pressureConductanceKilogramsPerPascalSecond;
        if (!(conductance > 0.0)) {
            continue;
        }
        const std::size_t firstSlot = writeCursor[face.firstCellIndex]++;
        network.neighborCells[firstSlot] = face.secondCellIndex;
        network.neighborConductances[firstSlot] = conductance;
        const std::size_t secondSlot = writeCursor[face.secondCellIndex]++;
        network.neighborCells[secondSlot] = face.firstCellIndex;
        network.neighborConductances[secondSlot] = conductance;
    }

    network.diagonalEntries.assign(totalCells, 1.0);
    const auto sortAndSumRows = [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            const std::size_t begin = network.rowOffsets[row];
            const std::size_t end = network.rowOffsets[row + 1U];
            for (std::size_t cursor = begin + 1U; cursor < end; ++cursor) {
                const std::uint32_t keyCell = network.neighborCells[cursor];
                const double keyWeight = network.neighborConductances[cursor];
                std::size_t position = cursor;
                while (position > begin && network.neighborCells[position - 1U] > keyCell) {
                    network.neighborCells[position] = network.neighborCells[position - 1U];
                    network.neighborConductances[position] = network.neighborConductances[position - 1U];
                    --position;
                }
                network.neighborCells[position] = keyCell;
                network.neighborConductances[position] = keyWeight;
            }
            world::CompensatedSum conductanceSum{};
            for (std::size_t slot = begin; slot < end; ++slot) {
                world::accumulate(conductanceSum, network.neighborConductances[slot]);
            }
            const double rowConductance = world::combined(conductanceSum);
            network.diagonalEntries[row] = rowConductance > 0.0 ? (rowConductance * (1.0 + gaugeRegularization)) : 1.0;
        }
    };
    constexpr std::size_t rowChunkSize = 4096U;
    if (workQueue != nullptr && totalCells >= 2U * rowChunkSize) {
        const std::size_t chunkCount = (totalCells + rowChunkSize - 1U) / rowChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginRow = chunkIndex * rowChunkSize;
            const std::size_t endRow = std::min(beginRow + rowChunkSize, totalCells);
            sortAndSumRows(beginRow, endRow);
        });
    } else {
        sortAndSumRows(0U, totalCells);
    }
}

std::expected<ColumnPressurePreconditioner, std::string> factorColumnPressurePreconditioner(
    const ConvectionNetwork& network) {
    const std::size_t cellCount = network.cellCount;
    ColumnPressurePreconditioner preconditioner{};
    preconditioner.inverseDiagonals.resize(cellCount);
    preconditioner.lowerTriangleEnds.resize(cellCount);

    for (std::size_t row = 0U; row < cellCount; ++row) {
        const double diagonal = network.diagonalEntries[row];
        if (!(diagonal > 0.0) || !std::isfinite(diagonal)) {
            return std::unexpected(std::format("Convection pressure solver found invalid diagonal at cell {}", row));
        }
        preconditioner.inverseDiagonals[row] = 1.0 / diagonal;
        const std::size_t begin = network.rowOffsets[row];
        const std::size_t end = network.rowOffsets[row + 1U];
        std::size_t split = begin;
        while (split < end && network.neighborCells[split] < static_cast<std::uint32_t>(row)) {
            ++split;
        }
        preconditioner.lowerTriangleEnds[row] = split;
    }
    return preconditioner;
}

void applyColumnPressurePreconditioner(const ConvectionNetwork& network,
                                       const ColumnPressurePreconditioner& preconditioner,
                                       std::span<const double> inputVector, std::span<double> outputVector) noexcept {
    const std::size_t cellCount = network.cellCount;
    const double omega = preconditioner.relaxationFactor;
    const auto* rowOffsets = network.rowOffsets.data();
    const auto* lowerEnds = preconditioner.lowerTriangleEnds.data();
    const auto* neighbors = network.neighborCells.data();
    const auto* conductances = network.neighborConductances.data();
    const auto* diagonals = network.diagonalEntries.data();
    const auto* inverseDiagonals = preconditioner.inverseDiagonals.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    // Forward sweep: (D + omega * L) y = omega * r (off-diagonals of A are -conductances).
    for (std::size_t row = 0U; row < cellCount; ++row) {
        double sum = input[row];
        const std::size_t begin = rowOffsets[row];
        const std::size_t split = lowerEnds[row];
        for (std::size_t entry = begin; entry < split; ++entry) {
            sum += conductances[entry] * output[neighbors[entry]];
        }
        output[row] = omega * inverseDiagonals[row] * sum;
    }

    // Backward sweep: (D + omega * U) z = (2 - omega) * D * y -> symmetric SPD SSOR inverse.
    const double middleScale = 2.0 - omega;
    for (std::size_t row = cellCount; row-- > 0U;) {
        double sum = middleScale * diagonals[row] * output[row];
        const std::size_t split = lowerEnds[row];
        const std::size_t end = rowOffsets[row + 1U];
        for (std::size_t entry = split; entry < end; ++entry) {
            sum += omega * conductances[entry] * output[neighbors[entry]];
        }
        output[row] = inverseDiagonals[row] * sum;
    }
}

} // namespace derivean::simulation::mantleConvection
