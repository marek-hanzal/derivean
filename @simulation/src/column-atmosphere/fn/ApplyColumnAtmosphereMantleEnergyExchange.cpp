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
                    const double previousMantleEnergy = columns.mantleInternalEnergyJoules[columnIndex];
                    double nextMantleEnergy = previousMantleEnergy + increment;
                    if ((nextMantleEnergy - previousMantleEnergy) > increment) {
                        nextMantleEnergy = std::nextafter(nextMantleEnergy, previousMantleEnergy);
                    }
                    columns.mantleInternalEnergyJoules[columnIndex] = nextMantleEnergy;
                    refreshColumnMantleTemperatureAfterEnergyTransfer(columns, columnIndex);
                    world::accumulate(transferred, nextMantleEnergy - previousMantleEnergy);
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
                const double previousMantleEnergy = columns.mantleInternalEnergyJoules[columnIndex];
                const double take = std::max(0.0, previousMantleEnergy * withdrawalFraction);
                double nextMantleEnergy = previousMantleEnergy - take;
                if ((previousMantleEnergy - nextMantleEnergy) > take) {
                    nextMantleEnergy = std::nextafter(nextMantleEnergy, previousMantleEnergy);
                }
                columns.mantleInternalEnergyJoules[columnIndex] = nextMantleEnergy;
                refreshColumnMantleTemperatureAfterEnergyTransfer(columns, columnIndex);
                world::accumulate(transferred, previousMantleEnergy - nextMantleEnergy);
            }
            chunkTransferred[chunkIndex] = world::combined(transferred);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkTransferredBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere
