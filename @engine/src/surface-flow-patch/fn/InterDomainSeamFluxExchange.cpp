#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

[[nodiscard]] const SurfaceFlowSeamFluxRecord* findSubstepSeamRecord(const PersistentSurfaceFlowStore& store,
                                                                     const WorldSurfaceFlowSeamKey& seamKey,
                                                                     std::uint64_t canonicalSubstepIndex) noexcept {
    const auto iterator = store.seamFluxHistories.find(seamKey);
    if (iterator == store.seamFluxHistories.end()) {
        return nullptr;
    }
    for (const auto& record : iterator->second) {
        if (record.canonicalSubstepIndex == canonicalSubstepIndex) {
            return &record;
        }
    }
    return nullptr;
}

[[nodiscard]] bool borderHasActiveOpenWetCells(const LocalSurfaceFlowPatch& tile, TileBorderSide borderSide) noexcept {
    const std::uint32_t side = tile.gridSideCells;
    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        std::uint32_t row = 0U;
        std::uint32_t column = 0U;
        borderCellRowColumn(borderSide, slot, side, row, column);
        const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
        if (tile.cellOpenBoundaryMask[localIndex] != 0U ||
            tile.state.cells[localIndex].mobileDepthMeters > tile.solverConfiguration.wettingThresholdMeters) {
            return true;
        }
    }
    return false;
}

} // namespace

void applyCommittedDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const SurfaceFlowGraph& coupledGraph, SurfaceFlowState& coupledState,
    std::span<double> coupledSkinTemperaturesKelvin, std::uint64_t runningCanonicalSubstep,
    std::vector<std::uint8_t>& tileConsumedBorderMasksOut, std::vector<double>& tileDeferredBoundaryVolumesOut) {
    const std::size_t tileCount = coupledTiles.size();
    tileConsumedBorderMasksOut.assign(tileCount, 0U);
    tileDeferredBoundaryVolumesOut.assign(tileCount, 0.0);
    if (store.deferredOuterSeamKeys.empty() || tileCount == 0U || runningCanonicalSubstep == 0U) {
        return;
    }

    const std::uint32_t side = layout.gridSideCells;
    const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        auto& tile = *coupledTiles[tileIndex];
        if (!tile.usesCubeFaceLattice) {
            continue;
        }
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        world::CompensatedSum deferredVolumeSum{};
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const std::uint8_t borderBit = tileBorderMaskBit(borderSide);
            if ((layout.tileCoupledBorderMasks[tileIndex] & borderBit) != 0U ||
                (tile.impermeableBorderMask & borderBit) != 0U || !borderHasActiveOpenWetCells(tile, borderSide)) {
                continue;
            }
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            const WorldSurfaceFlowTileKey firstKey = (tile.tileKey < neighborKey) ? tile.tileKey : neighborKey;
            const WorldSurfaceFlowTileKey secondKey = (tile.tileKey < neighborKey) ? neighborKey : tile.tileKey;
            const WorldSurfaceFlowSeamKey seamKey{firstKey, secondKey};
            if (!store.deferredOuterSeamKeys.contains(seamKey)) {
                continue;
            }
            const SurfaceFlowSeamFluxRecord* record = findSubstepSeamRecord(store, seamKey, runningCanonicalSubstep);
            if (record == nullptr || record->edgeVolumeFluxesCubicMeters.size() != side) {
                continue;
            }
            const auto descriptor =
                resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters, tileStrideMeters);
            if (!descriptor) {
                continue;
            }

            tileConsumedBorderMasksOut[tileIndex] |= borderBit;
            tile.hasExternalPhysicalInput = true;
            const bool isSecondSide = (tile.tileKey == secondKey);
            const double directionSign = isSecondSide ? 1.0 : -1.0;
            const bool reverseSlots = isSecondSide && descriptor->reverseSecondTileSlotOrder;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t globalIndex = cellOffset + static_cast<std::size_t>(row) * side + column;
                auto& cell = coupledState.cells[globalIndex];
                const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
                const double deltaVolume = directionSign * record->edgeVolumeFluxesCubicMeters[slot];
                const double deltaMass = directionSign * record->edgeMassFluxesKilograms[slot];
                const double deltaBulkEnthalpy = directionSign * record->edgeBulkEnthalpyFluxesJoules[slot];
                const double deltaSkinEnthalpy = directionSign * record->edgeSkinEnthalpyFluxesJoules[slot];
                world::accumulate(deferredVolumeSum, deltaVolume);

                const double initialVolume = cell.mobileDepthMeters * area;
                const double initialMass = cell.densityKilogramsPerCubicMeter * initialVolume;
                const double initialBulkSpecific =
                    computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                const double initialSkinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
                const double initialSkinMass = cell.densityKilogramsPerCubicMeter * initialSkinThickness * area;
                const double initialSkinTemperature = coupledSkinTemperaturesKelvin[globalIndex];
                const double initialSkinAnomaly =
                    initialSkinMass *
                    (computeCellSpecificInternalEnergyJoulesPerKilogram(cell, initialSkinTemperature) -
                     initialBulkSpecific);

                const double nextVolume = std::max(0.0, initialVolume + deltaVolume);
                const double nextMass = std::max(0.0, initialMass + deltaMass);
                cell.mobileDepthMeters = nextVolume / area;
                if (nextVolume > 0.0 && nextMass > 0.0) {
                    cell.densityKilogramsPerCubicMeter = nextMass / nextVolume;
                    const double nextBulkSpecific = (initialMass * initialBulkSpecific + deltaBulkEnthalpy) / nextMass;
                    recoverCellTemperatureAndLiquidFraction(cell, nextBulkSpecific, cell.temperatureKelvin,
                                                            cell.liquidMassFraction);
                    const double nextSkinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
                    const double nextSkinMass = cell.densityKilogramsPerCubicMeter * nextSkinThickness * area;
                    const double nextSkinSpecific =
                        nextSkinMass > 0.0
                            ? (nextBulkSpecific + (initialSkinAnomaly + deltaSkinEnthalpy) / nextSkinMass)
                            : nextBulkSpecific;
                    double unusedLiquid = 0.0;
                    recoverCellTemperatureAndLiquidFraction(cell, nextSkinSpecific,
                                                            coupledSkinTemperaturesKelvin[globalIndex], unusedLiquid);
                }
            }
        }
        tileDeferredBoundaryVolumesOut[tileIndex] = world::combined(deferredVolumeSum);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
