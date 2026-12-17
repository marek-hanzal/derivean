#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

} // namespace

std::expected<void, std::string> appendSeamFluxRecordChecked(SurfaceFlowSeamFluxHistoryChannel& channel,
                                                             const SurfaceFlowSeamFluxRecord& record) {
    if (channel.empty() || record.canonicalSubstepIndex > channel.back().canonicalSubstepIndex) {
        if (auto appended = channel.append(record); !appended) {
            return std::unexpected(std::move(appended.error()));
        }
        return {};
    }
    if (record.canonicalSubstepIndex == channel.back().canonicalSubstepIndex) {
        if (channel.back() == record) {
            return {};
        }
        return std::unexpected(std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                           record.canonicalSubstepIndex));
    }
    const std::size_t existingIndex =
        channel.lowerBoundByKey(record.canonicalSubstepIndex, [](const SurfaceFlowSeamFluxRecord& candidate) noexcept {
            return candidate.canonicalSubstepIndex;
        });
    if (existingIndex < channel.size() &&
        channel[existingIndex].canonicalSubstepIndex == record.canonicalSubstepIndex) {
        if (channel[existingIndex] == record) {
            return {};
        }
        return std::unexpected(std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                           record.canonicalSubstepIndex));
    }
    return std::unexpected(
        std::format("Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                    record.canonicalSubstepIndex, channel.back().canonicalSubstepIndex));
}

std::expected<void, std::string> mergeSeamFluxHistoryChannel(SurfaceFlowSeamFluxHistoryChannel& destination,
                                                             const SurfaceFlowSeamFluxHistoryChannel& source) {
    for (std::size_t index = 0U; index < source.size(); ++index) {
        if (auto merged = appendSeamFluxRecordChecked(destination, source[index]); !merged) {
            return merged;
        }
    }
    return {};
}

void collectOutgoingDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
    std::span<const std::uint8_t> tileConsumedBorderMasks, std::uint64_t runningCanonicalSubstep,
    bool useCoupledRadiativeSkin,
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>>& pendingRecordsOut) {
    if (coupledTiles.empty() || runningCanonicalSubstep == 0U) {
        return;
    }
    const std::uint32_t side = layout.gridSideCells;
    const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;

    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        if (!tile.hasExternalPhysicalInput || !tile.usesCubeFaceLattice) {
            continue;
        }
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::uint8_t consumedMask =
            tileIndex < tileConsumedBorderMasks.size() ? tileConsumedBorderMasks[tileIndex] : 0U;
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const std::uint8_t borderBit = tileBorderMaskBit(borderSide);
            if ((layout.tileCoupledBorderMasks[tileIndex] & borderBit) != 0U ||
                (tile.impermeableBorderMask & borderBit) != 0U || (consumedMask & borderBit) != 0U) {
                continue;
            }
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            if (const auto hotIterator = store.tiles.find(neighborKey); hotIterator != store.tiles.end()) {
                const auto& neighborPatch = hotIterator->second.patch;
                if (!tilesSharePermeableWetSeam(tile, neighborPatch) ||
                    neighborPatch.completedCanonicalSubsteps >= runningCanonicalSubstep) {
                    continue;
                }
            }
            const WorldSurfaceFlowTileKey firstKey = (tile.tileKey < neighborKey) ? tile.tileKey : neighborKey;
            const WorldSurfaceFlowTileKey secondKey = (tile.tileKey < neighborKey) ? neighborKey : tile.tileKey;
            const auto descriptor =
                resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters, tileStrideMeters);
            if (!descriptor) {
                continue;
            }

            SurfaceFlowSeamFluxRecord record{};
            record.canonicalSubstepIndex = runningCanonicalSubstep;
            record.edgeVolumeFluxesCubicMeters.assign(side, 0.0);
            record.edgeMassFluxesKilograms.assign(side, 0.0);
            record.edgeBulkEnthalpyFluxesJoules.assign(side, 0.0);
            record.edgeSkinEnthalpyFluxesJoules.assign(side, 0.0);

            const bool isFirstSide = (tile.tileKey == firstKey);
            const double outwardToSeamSign = isFirstSide ? 1.0 : -1.0;
            const bool reverseSlots = !isFirstSide && descriptor->reverseSecondTileSlotOrder;
            bool anyOpenBorderFace = false;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t globalIndex = cellOffset + static_cast<std::size_t>(row) * side + column;
                const std::uint8_t openSides = layout.cellOpenSidesMasks[globalIndex];
                const double totalOpenLength = layout.cellOpenFaceLengthsMeters[globalIndex];
                if ((openSides & borderBit) == 0U || !(totalOpenLength > 0.0)) {
                    continue;
                }
                const double sideOpenLength =
                    computeTileRimOpenFaceLengthMeters(*tile.sharedGraph, row, column, side, borderBit);
                if (!(sideOpenLength > 0.0)) {
                    continue;
                }
                anyOpenBorderFace = true;
                const double sideFraction = std::clamp(sideOpenLength / totalOpenLength, 0.0, 1.0);
                const double sideBoundaryVolume = sideFraction * workspace.boundaryVolumeFluxesCubicMeters[globalIndex];
                const double seamVolume = outwardToSeamSign * (-sideBoundaryVolume);
                const double seamMass = seamVolume * preStepSnapshot.densitiesKilogramsPerCubicMeter[globalIndex];
                const double seamBulkEnthalpy =
                    seamMass * workspace.initialSpecificEnergiesJoulesPerKilogram[globalIndex];
                const double seamSkinEnthalpy =
                    (useCoupledRadiativeSkin && globalIndex < preStepSnapshot.cellBoundarySkinEnergyDeltasJoules.size())
                        ? (outwardToSeamSign *
                           (-sideFraction * preStepSnapshot.cellBoundarySkinEnergyDeltasJoules[globalIndex]))
                        : 0.0;
                record.edgeVolumeFluxesCubicMeters[slot] = seamVolume;
                record.edgeMassFluxesKilograms[slot] = seamMass;
                record.edgeBulkEnthalpyFluxesJoules[slot] = seamBulkEnthalpy;
                record.edgeSkinEnthalpyFluxesJoules[slot] = seamSkinEnthalpy;
            }
            if (anyOpenBorderFace) {
                pendingRecordsOut.emplace_back(descriptor->seamKey, std::move(record));
            }
        }
    }
}

std::expected<void, std::string> commitOutgoingDeferredOuterSeamFluxRecords(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords) {
    for (const auto& [seamKey, record] : pendingRecords) {
        auto& history = store.seamFluxHistories[seamKey];
        if (auto appended = appendSeamFluxRecordChecked(history, record); !appended) {
            return appended;
        }
        store.deferredOuterSeamKeys.insert(seamKey);
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
