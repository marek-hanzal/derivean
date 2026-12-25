#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere {

double transferGlobalCrustBasaltMass(planetColumns::PlanetColumns& columns, double signedBasaltMassDeltaKilograms,
                                     double totalSolidAngle, double totalBasaltMassKilograms,
                                     core::WorkQueue* workQueue) {
    if (std::abs(signedBasaltMassDeltaKilograms) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkAppliedMassBuffer(chunkCount, 0.0);
    double* chunkAppliedMass = chunkAppliedMassBuffer.data();

    if (signedBasaltMassDeltaKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum applied{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double share = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
                    const double deposit = signedBasaltMassDeltaKilograms * share;
                    columns.basaltMassKilograms[columnIndex] += deposit;
                    world::accumulate(applied, deposit);
                }
                chunkAppliedMass[chunkIndex] = world::combined(applied);
            });
        return planetColumns::sumDeterministicChunkTotals(chunkAppliedMassBuffer.span());
    }

    const double requestedRemoval = -signedBasaltMassDeltaKilograms;
    if (!(totalBasaltMassKilograms > 0.0)) {
        return 0.0;
    }
    const double removalFraction = std::clamp(requestedRemoval / totalBasaltMassKilograms, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum removed{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double take = columns.basaltMassKilograms[columnIndex] * removalFraction;
                columns.basaltMassKilograms[columnIndex] -= take;
                planetColumns::clampColumnSiliciclasticSubPartition(columns, columnIndex);
                world::accumulate(removed, take);
            }
            chunkAppliedMass[chunkIndex] = world::combined(removed);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkAppliedMassBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere
