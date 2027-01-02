#include "surface-flow-patch/fn/CoupledDomainSeamAndLedgerReduction.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

void reserveSeamFluxBatchForCoupledLayout(const CoupledSurfaceFlowDomainLayout& layout,
                                          ArenaStagedSeamFluxBatch* seamFluxBatchOut) {
    if (seamFluxBatchOut == nullptr || layout.seamBindings.empty()) {
        return;
    }
    std::size_t totalSeamSlots = 0U;
    for (const auto& binding : layout.seamBindings) {
        totalSeamSlots += binding.edgeCount;
    }
    seamFluxBatchOut->reserveAdditionalCapacity(layout.seamBindings.size(), 4U * totalSeamSlots);
}

void collectCoupledDomainSeamFluxRecords(
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, std::size_t tileCount,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::span<double> tileSeamBoundaryVolumesOut,
    std::span<double> tileSeamMaximumDischargesOut, ArenaStagedSeamFluxBatch* seamFluxBatchOut) {
    reserveSeamFluxBatchForCoupledLayout(layout, seamFluxBatchOut);
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto tileSeamBoundaryFluxes = frameArena::makeFilledArenaVector<world::CompensatedSum>(scratchArena, tileCount);
    std::ranges::fill(tileSeamMaximumDischargesOut, 0.0);

    for (const auto& binding : layout.seamBindings) {
        ArenaStagedSeamFluxEntry stagedEntry{};
        if (seamFluxBatchOut != nullptr) {
            stagedEntry.seamKey = binding.descriptor.seamKey;
            stagedEntry.canonicalSubstepIndex = canonicalSubstepIndex;
            stagedEntry.edgeSlotCount = static_cast<std::uint32_t>(binding.edgeCount);
            stagedEntry.isExplicitZero = true;
        }

        for (std::size_t slot = 0U; slot < binding.edgeCount; ++slot) {
            const std::size_t edgeIndex = binding.edgeOffset + slot;
            const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            if (seamFluxBatchOut != nullptr) {
                const auto& edge = coupledGraph.edges[edgeIndex];
                const std::uint32_t donor = volumeFlux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
                const double directionSign = volumeFlux >= 0.0 ? 1.0 : -1.0;
                const double massFlux =
                    directionSign * preStepSnapshot.densitiesKilogramsPerCubicMeter[donor] * std::abs(volumeFlux);
                const double bulkEnthalpyFlux = massFlux * workspace.initialSpecificEnergiesJoulesPerKilogram[donor];
                const double skinEnthalpyFlux =
                    (useCoupledRadiativeSkin && edgeIndex < preStepSnapshot.edgeTransferredSkinEnergiesJoules.size())
                        ? preStepSnapshot.edgeTransferredSkinEnergiesJoules[edgeIndex]
                        : 0.0;
                if (volumeFlux != 0.0 || massFlux != 0.0 || bulkEnthalpyFlux != 0.0 || skinEnthalpyFlux != 0.0) {
                    if (stagedEntry.isExplicitZero) {
                        stagedEntry.isExplicitZero = false;
                        stagedEntry.payloadDoubleOffset = seamFluxBatchOut->payloadDoubles.size();
                        seamFluxBatchOut->payloadDoubles.resize(
                            stagedEntry.payloadDoubleOffset + 4U * binding.edgeCount, 0.0);
                    }
                    double* payloadBase = seamFluxBatchOut->payloadDoubles.data() + stagedEntry.payloadDoubleOffset;
                    payloadBase[slot] = volumeFlux;
                    payloadBase[binding.edgeCount + slot] = massFlux;
                    payloadBase[2U * binding.edgeCount + slot] = bulkEnthalpyFlux;
                    payloadBase[3U * binding.edgeCount + slot] = skinEnthalpyFlux;
                }
            }

            // Exact opposite-sign accounting: leaving firstTile (-volumeFlux) and entering secondTile (+volumeFlux).
            world::accumulate(tileSeamBoundaryFluxes[binding.firstTileIndex], -volumeFlux);
            world::accumulate(tileSeamBoundaryFluxes[binding.secondTileIndex], volumeFlux);
            const double dischargeMagnitude = std::abs(coupledState.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
            tileSeamMaximumDischargesOut[binding.firstTileIndex] =
                std::max(tileSeamMaximumDischargesOut[binding.firstTileIndex], dischargeMagnitude);
            tileSeamMaximumDischargesOut[binding.secondTileIndex] =
                std::max(tileSeamMaximumDischargesOut[binding.secondTileIndex], dischargeMagnitude);
        }
        if (seamFluxBatchOut != nullptr) {
            seamFluxBatchOut->entries.push_back(stagedEntry);
        }
    }

    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        tileSeamBoundaryVolumesOut[tileIndex] = world::combined(tileSeamBoundaryFluxes[tileIndex]);
    }
}

void reduceCoupledDomainTileLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    std::span<const double> tileSeamBoundaryVolumesCubicMeters, std::span<const double> tileSeamMaximumDischarges,
    std::span<const StripThermalLedgerAccumulators> stripAccumulators, std::size_t stripsPerTile,
    std::uint32_t linearSolverIterations, std::span<simulation::surfaceFlow::SurfaceFlowLedger> tileLedgersOut) {
    const std::size_t tileCount = std::min(coupledTiles.size(), tileLedgersOut.size());
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const double> tileDischarges(
            coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset, layout.internalEdgesPerTile);

        world::CompensatedSum finalMobileSum{};
        world::CompensatedSum finalTotalSum{};
        world::CompensatedSum outerBoundarySum{};
        world::CompensatedSum viscousSum{};
        world::CompensatedSum radiatedSum{};
        world::CompensatedSum solarSum{};
        world::CompensatedSum conductionSum{};
        world::CompensatedSum solidifiedSum{};
        for (std::size_t stripIndex = 0U; stripIndex < stripsPerTile; ++stripIndex) {
            const auto& strip = stripAccumulators[tileIndex * stripsPerTile + stripIndex];
            world::accumulate(finalMobileSum, strip.finalMobileVolumeCubicMeters);
            world::accumulate(finalTotalSum, strip.finalTotalVolumeCubicMeters);
            world::accumulate(outerBoundarySum, strip.outerBoundaryVolumeCubicMeters);
            world::accumulate(viscousSum, strip.viscousHeatingJoules);
            world::accumulate(radiatedSum, strip.radiatedEnergyJoules);
            world::accumulate(solarSum, strip.absorbedSolarEnergyJoules);
            world::accumulate(conductionSum, strip.substrateConductionEnergyJoules);
            world::accumulate(solidifiedSum, strip.netSolidifiedVolumeCubicMeters);
        }

        double maximumUnitDischarge = tileSeamMaximumDischarges[tileIndex];
        for (const double value : tileDischarges) {
            maximumUnitDischarge = std::max(maximumUnitDischarge, std::abs(value));
        }

        const double initialTotal = initialTileTotals[tileIndex].totalVolumeCubicMeters;
        const double finalTotal = world::combined(finalTotalSum);
        const double deferredBoundaryVolume = tileIndex < tileDeferredBoundaryVolumesCubicMeters.size()
                                                  ? tileDeferredBoundaryVolumesCubicMeters[tileIndex]
                                                  : 0.0;
        const double totalBoundaryVolume =
            world::combined(outerBoundarySum) + tileSeamBoundaryVolumesCubicMeters[tileIndex] + deferredBoundaryVolume;
        const double volumeResidual = (finalTotal - initialTotal) - totalBoundaryVolume;
        const double volumeScale =
            std::max({std::abs(initialTotal), std::abs(finalTotal), std::abs(totalBoundaryVolume), 1.0});

        tileLedgersOut[tileIndex] = simulation::surfaceFlow::SurfaceFlowLedger{
            .initialMobileVolumeCubicMeters = initialTileTotals[tileIndex].mobileVolumeCubicMeters,
            .finalMobileVolumeCubicMeters = world::combined(finalMobileSum),
            .initialTotalVolumeCubicMeters = initialTotal,
            .finalTotalVolumeCubicMeters = finalTotal,
            .boundaryVolumeFluxCubicMeters = totalBoundaryVolume,
            .volumeConservationResidualCubicMeters = volumeResidual,
            .relativeVolumeConservationError = std::abs(volumeResidual) / volumeScale,
            .availableLiquidDepthMeters = tile.meanAvailableLiquidDepthMeters,
            .netSolidifiedVolumeCubicMeters = world::combined(solidifiedSum),
            .viscousDissipationEnergyJoules = world::combined(viscousSum),
            .radiatedEnergyJoules = world::combined(radiatedSum),
            .absorbedSolarEnergyJoules = world::combined(solarSum),
            .substrateConductionEnergyJoules = world::combined(conductionSum),
            .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
            .substepCount = 1U,
            .linearSolverIterations = linearSolverIterations,
        };
    }
}

} // namespace derivean::engine::surfaceFlowPatch
