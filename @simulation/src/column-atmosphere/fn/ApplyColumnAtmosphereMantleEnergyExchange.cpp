#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere {

double transferGlobalMantleThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoMantleJoules,
                                         double totalSolidAngle, double totalMantleEnergyJoules,
                                         core::WorkQueue* workQueue) {
    if (std::abs(signedEnergyIntoMantleJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkTransferredBuffer(chunkCount, 0.0);
    double* chunkTransferred = chunkTransferredBuffer.data();

    if (signedEnergyIntoMantleJoules > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum transferred{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double share = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
                    const double increment = signedEnergyIntoMantleJoules * share;
                    columns.mantleInternalEnergyJoules[columnIndex] += increment;
                    refreshColumnMantleTemperatureAfterEnergyTransfer(columns, columnIndex);
                    world::accumulate(transferred, increment);
                }
                chunkTransferred[chunkIndex] = world::combined(transferred);
            });
        return planetColumns::sumDeterministicChunkTotals(chunkTransferredBuffer.span());
    }

    const double requestedWithdrawal = -signedEnergyIntoMantleJoules;
    if (!(totalMantleEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double withdrawalFraction = std::clamp(requestedWithdrawal / totalMantleEnergyJoules, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double take = std::max(0.0, columns.mantleInternalEnergyJoules[columnIndex] * withdrawalFraction);
                columns.mantleInternalEnergyJoules[columnIndex] -= take;
                refreshColumnMantleTemperatureAfterEnergyTransfer(columns, columnIndex);
                world::accumulate(transferred, take);
            }
            chunkTransferred[chunkIndex] = world::combined(transferred);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkTransferredBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere
