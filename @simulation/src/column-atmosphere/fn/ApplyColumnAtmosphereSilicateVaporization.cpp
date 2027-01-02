#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

double removeCondensedBasaltAndTrackSurfaceExchange(
    planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellArea, double takeKilograms,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localExchange) noexcept {
    const auto removal = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
        columns.stratigraphy, columnIndex, takeKilograms / cellArea, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, false);
    if (removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
        const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
            columns, columnIndex, removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea);
        localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
            .surfaceRunoffWaterMassKilograms = runoff,
            .dissolvedCarbonateSoluteMassKilograms =
                removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
            .dissolvedSilicaSoluteMassKilograms =
                removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
            .dissolvedHaliteSaltMassKilograms =
                removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
        });
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
    return removal.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter * cellArea;
}

double removeWeightedHotColumnBasaltForVaporization(planetColumns::PlanetColumns& columns, double requestedRemoval,
                                                    std::span<const double> columnWeights, core::WorkQueue* workQueue,
                                                    std::vector<double>* appliedMassDeltaPerColumnOut,
                                                    std::span<const double> perColumnMaximumRemovalKilograms) {
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();

    const bool hasPerColumnRemovalCap = perColumnMaximumRemovalKilograms.size() == cellCount;
    const auto resolveColumnMaximumRemovable = [&](std::size_t columnIndex) noexcept -> double {
        double maximumRemovable = maximumSilicateVaporCrustMassFraction * columns.basaltMassKilograms[columnIndex];
        if (hasPerColumnRemovalCap) {
            const double perColumnCap = perColumnMaximumRemovalKilograms[columnIndex];
            maximumRemovable =
                std::min(maximumRemovable, std::isfinite(perColumnCap) ? std::max(0.0, perColumnCap) : 0.0);
        }
        return maximumRemovable;
    };

    scratchMemory::ScopedPooledVector<double> columnRemovedScratch(cellCount);
    auto& columnRemovedVector = columnRemovedScratch.get();
    columnRemovedVector.assign(cellCount, 0.0);
    double* const columnRemoved = columnRemovedVector.data();
    double remainingRemoval = requestedRemoval;
    for (int pass = 0; pass < 16 && remainingRemoval > 1.0e-15 * requestedRemoval; ++pass) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum activeWeightSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double weight = columnWeights[columnIndex];
                    const double maximumRemovable = resolveColumnMaximumRemovable(columnIndex);
                    if (std::isfinite(weight) && weight > 0.0 &&
                        maximumRemovable - columnRemoved[columnIndex] > 1.0e-15 * std::max(maximumRemovable, 1.0)) {
                        world::accumulate(activeWeightSum, weight);
                    }
                }
                chunkScratch[chunkIndex] = world::combined(activeWeightSum);
            });
        const double totalActiveWeight = planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
        if (!(totalActiveWeight > 0.0)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum passTaken{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double weight = columnWeights[columnIndex];
                    if (!std::isfinite(weight) || !(weight > 0.0)) {
                        continue;
                    }
                    const double maximumRemovable = resolveColumnMaximumRemovable(columnIndex);
                    const double remainingAvailable = std::max(0.0, maximumRemovable - columnRemoved[columnIndex]);
                    if (!(remainingAvailable > 1.0e-15 * std::max(maximumRemovable, 1.0))) {
                        continue;
                    }
                    const double take = std::min(remainingRemoval * (weight / totalActiveWeight), remainingAvailable);
                    columnRemoved[columnIndex] += take;
                    world::accumulate(passTaken, take);
                }
                chunkScratch[chunkIndex] = world::combined(passTaken);
            });
        const double totalPassTaken = planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
        if (!(totalPassTaken > 0.0)) {
            break;
        }
        remainingRemoval = std::max(0.0, remainingRemoval - totalPassTaken);
    }

    const auto& grid = *columns.grid;
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
        chunkCount);
    auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum committed{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double take = columnRemoved[columnIndex];
                if (take > 0.0) {
                    const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                    const double actualTaken = removeCondensedBasaltAndTrackSurfaceExchange(
                        columns, columnIndex, cellArea, take, localExchange);
                    if (appliedMassDeltaPerColumnOut != nullptr) {
                        (*appliedMassDeltaPerColumnOut)[columnIndex] = -actualTaken;
                    }
                    world::accumulate(committed, actualTaken);
                }
            }
            chunkScratch[chunkIndex] = world::combined(committed);
            chunkSurfacePointer[chunkIndex] = localExchange.combined();
        });
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges.span()));
    return -planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere::detail
