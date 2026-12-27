#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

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

double transferWeightedCrustBasaltMass(planetColumns::PlanetColumns& columns, double signedBasaltMassDeltaKilograms,
                                       std::span<const double> columnWeights, core::WorkQueue* workQueue,
                                       std::vector<double>* appliedMassDeltaPerColumnOut,
                                       std::span<const double> perColumnMaximumRemovalKilograms) {
    const std::uint32_t cellCount = columns.columnCount();
    if (appliedMassDeltaPerColumnOut != nullptr) {
        appliedMassDeltaPerColumnOut->assign(cellCount, 0.0);
    }
    if (cellCount == 0U || columnWeights.size() != cellCount || !std::isfinite(signedBasaltMassDeltaKilograms) ||
        std::abs(signedBasaltMassDeltaKilograms) <= 0.0) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();

    if (signedBasaltMassDeltaKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum weightSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double weight = columnWeights[columnIndex];
                    if (std::isfinite(weight) && weight > 0.0) {
                        world::accumulate(weightSum, weight);
                    }
                }
                chunkScratch[chunkIndex] = world::combined(weightSum);
            });
        const double totalWeight = planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
        if (!(totalWeight > 0.0)) {
            return 0.0;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum applied{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double weight = columnWeights[columnIndex];
                    if (!std::isfinite(weight) || !(weight > 0.0)) {
                        continue;
                    }
                    const double deposit = signedBasaltMassDeltaKilograms * (weight / totalWeight);
                    columns.basaltMassKilograms[columnIndex] += deposit;
                    if (appliedMassDeltaPerColumnOut != nullptr) {
                        (*appliedMassDeltaPerColumnOut)[columnIndex] = deposit;
                    }
                    world::accumulate(applied, deposit);
                }
                chunkScratch[chunkIndex] = world::combined(applied);
            });
        return planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
    }

    // Weighted vaporization from hot basalt columns with water-filling capping at both
    // maximumSilicateVaporCrustMassFraction and optional per-column thermal removal bounds.
    const double requestedRemoval = -signedBasaltMassDeltaKilograms;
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
    std::vector<double> columnRemoved(cellCount, 0.0);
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

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum committed{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double take = columnRemoved[columnIndex];
                if (take > 0.0) {
                    columns.basaltMassKilograms[columnIndex] =
                        std::max(0.0, columns.basaltMassKilograms[columnIndex] - take);
                    planetColumns::clampColumnSiliciclasticSubPartition(columns, columnIndex);
                    if (appliedMassDeltaPerColumnOut != nullptr) {
                        (*appliedMassDeltaPerColumnOut)[columnIndex] = -take;
                    }
                    world::accumulate(committed, take);
                }
            }
            chunkScratch[chunkIndex] = world::combined(committed);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere
