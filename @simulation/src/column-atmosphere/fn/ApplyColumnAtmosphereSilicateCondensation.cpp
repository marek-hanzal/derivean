#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace detail {

double removeCondensedBasaltAndTrackSurfaceExchange(
    planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellArea, double takeKilograms,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localExchange) noexcept;

double removeWeightedHotColumnBasaltForVaporization(planetColumns::PlanetColumns& columns, double requestedRemoval,
                                                    std::span<const double> columnWeights, core::WorkQueue* workQueue,
                                                    std::vector<double>* appliedMassDeltaPerColumnOut,
                                                    std::span<const double> perColumnMaximumRemovalKilograms);

} // namespace detail

namespace {

void depositCondensedBasaltOnColumn(planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellArea,
                                    double depositKilograms) noexcept {
    columnStratigraphy::StratigraphicDepositionRequest request{};
    request.maficSilicateMassPerAreaKilogramsPerSquareMeter = depositKilograms / cellArea;
    request.initialPorosityFraction = 0.0F;
    request.initialCementationFraction = 1.0F;
    request.isExtrusiveCrystallineEmplacement = true;
    static_cast<void>(columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, columnIndex, request));
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
}

} // namespace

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
        columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum applied{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double share = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
                    const double deposit = signedBasaltMassDeltaKilograms * share;
                    const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                    depositCondensedBasaltOnColumn(columns, columnIndex, cellArea, deposit);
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
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
        chunkCount);
    auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum removed{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double take = columns.basaltMassKilograms[columnIndex] * removalFraction;
                if (take > 0.0) {
                    const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                    const double actualTaken = detail::removeCondensedBasaltAndTrackSurfaceExchange(
                        columns, columnIndex, cellArea, take, localExchange);
                    world::accumulate(removed, actualTaken);
                }
            }
            chunkAppliedMass[chunkIndex] = world::combined(removed);
            chunkSurfacePointer[chunkIndex] = localExchange.combined();
        });
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges.span()));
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
    if (signedBasaltMassDeltaKilograms < 0.0) {
        return detail::removeWeightedHotColumnBasaltForVaporization(
            columns, -signedBasaltMassDeltaKilograms, columnWeights, workQueue, appliedMassDeltaPerColumnOut,
            perColumnMaximumRemovalKilograms);
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();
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
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    const auto& grid = *columns.grid;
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
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                depositCondensedBasaltOnColumn(columns, columnIndex, cellArea, deposit);
                if (appliedMassDeltaPerColumnOut != nullptr) {
                    (*appliedMassDeltaPerColumnOut)[columnIndex] = deposit;
                }
                world::accumulate(applied, deposit);
            }
            chunkScratch[chunkIndex] = world::combined(applied);
        });
    return planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
}

} // namespace derivean::simulation::columnAtmosphere
