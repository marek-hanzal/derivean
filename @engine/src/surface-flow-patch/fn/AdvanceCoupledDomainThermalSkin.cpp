#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

using namespace simulation::surfaceFlow;

void captureCoupledDomainThermalSkinSnapshot(const SurfaceFlowGraph& coupledGraph, const SurfaceFlowState& coupledState,
                                             std::span<const double> coupledSkinTemperaturesKelvin,
                                             const CoupledSurfaceFlowDomainLayout& layout,
                                             const SurfaceFlowConfiguration& configuration,
                                             PreStepThermalSkinSnapshot& snapshotOut,
                                             std::vector<TileVolumeTotals>& initialTileTotalsOut,
                                             core::WorkQueue* workQueue) {
    const std::size_t cellCount = coupledState.cells.size();
    const std::size_t tileCount = layout.tileKeys.size();
    snapshotOut.surfaceElevationsMeters.resize(cellCount);
    snapshotOut.mobileVolumesCubicMeters.resize(cellCount);
    snapshotOut.densitiesKilogramsPerCubicMeter.resize(cellCount);
    snapshotOut.skinEnergyAnomaliesJoules.resize(cellCount);
    initialTileTotalsOut.resize(tileCount);

    const auto captureTile = [&](std::size_t tileIndex) noexcept {
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        world::CompensatedSum mobileVolumeSum{};
        world::CompensatedSum totalVolumeSum{};
        for (std::size_t localIndex = 0U; localIndex < layout.cellsPerTile; ++localIndex) {
            const std::size_t globalIndex = cellOffset + localIndex;
            const auto& cell = coupledState.cells[globalIndex];
            const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
            const double mobileVolume = cell.mobileDepthMeters * area;
            world::accumulate(mobileVolumeSum, mobileVolume);
            world::accumulate(totalVolumeSum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area);

            snapshotOut.surfaceElevationsMeters[globalIndex] = cell.bedElevationMeters + cell.mobileDepthMeters;
            snapshotOut.mobileVolumesCubicMeters[globalIndex] = mobileVolume;
            snapshotOut.densitiesKilogramsPerCubicMeter[globalIndex] = cell.densityKilogramsPerCubicMeter;
            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters &&
                globalIndex < coupledSkinTemperaturesKelvin.size()) {
                const double skinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
                const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
                const double bulkSpecificEnergy =
                    computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                const double skinSpecificEnergy = computeCellSpecificInternalEnergyJoulesPerKilogram(
                    cell, coupledSkinTemperaturesKelvin[globalIndex]);
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] =
                    skinMass * (skinSpecificEnergy - bulkSpecificEnergy);
            } else {
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] = 0.0;
            }
        }
        initialTileTotalsOut[tileIndex] = TileVolumeTotals{
            .mobileVolumeCubicMeters = world::combined(mobileVolumeSum),
            .totalVolumeCubicMeters = world::combined(totalVolumeSum),
        };
    };

    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            captureTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, captureTile);
    }
}

void advanceCoupledDomainRadiativeSkinAndLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const SurfaceFlowGraph& coupledGraph, SurfaceFlowState& coupledState,
    std::span<double> coupledSkinTemperaturesKelvin, PreStepThermalSkinSnapshot& preStepSnapshot,
    std::span<const TileVolumeTotals> initialTileTotals, const SurfaceFlowWorkspace& workspace, double substepSeconds,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::uint32_t linearSolverIterations,
    core::WorkQueue* workQueue, std::vector<SurfaceFlowLedger>& tileLedgersOut,
    std::vector<SurfaceFlowSeamFluxRecord>* seamRecordsOut) {
    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    if (useCoupledRadiativeSkin) {
        std::vector<double> tileAmbientSkinRatios(tileCount, 0.0);
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            const std::span<const SurfaceFlowCellState> tileCells(coupledState.cells.data() + cellOffset,
                                                                  layout.cellsPerTile);
            const std::span<const double> tileSkinTemperatures(coupledSkinTemperaturesKelvin.data() + cellOffset,
                                                               layout.cellsPerTile);
            tileAmbientSkinRatios[tileIndex] = computeMeanWetTileSkinTemperatureRatio(tileCells, tileSkinTemperatures);
        }
        advectSkinEnergyAnomaliesConservatively(coupledGraph, workspace, preStepSnapshot, coupledState.cells,
                                                tileAmbientSkinRatios, layout.cellsPerTile);
    }

    std::vector<world::CompensatedSum> tileSeamBoundaryFluxes(tileCount);
    std::vector<double> tileSeamMaximumDischarges(tileCount, 0.0);
    if (seamRecordsOut != nullptr) {
        seamRecordsOut->resize(layout.seamBindings.size());
    }
    for (std::size_t bindingIndex = 0U; bindingIndex < layout.seamBindings.size(); ++bindingIndex) {
        const auto& binding = layout.seamBindings[bindingIndex];
        SurfaceFlowSeamFluxRecord* record = seamRecordsOut != nullptr ? &(*seamRecordsOut)[bindingIndex] : nullptr;
        if (record != nullptr) {
            record->canonicalSubstepIndex = canonicalSubstepIndex;
            record->edgeVolumeFluxesCubicMeters.resize(binding.edgeCount);
            record->edgeMassFluxesKilograms.resize(binding.edgeCount);
            record->edgeBulkEnthalpyFluxesJoules.resize(binding.edgeCount);
            record->edgeSkinEnthalpyFluxesJoules.resize(binding.edgeCount);
        }

        for (std::size_t slot = 0U; slot < binding.edgeCount; ++slot) {
            const std::size_t edgeIndex = binding.edgeOffset + slot;
            const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            if (record != nullptr) {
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
                record->edgeVolumeFluxesCubicMeters[slot] = volumeFlux;
                record->edgeMassFluxesKilograms[slot] = massFlux;
                record->edgeBulkEnthalpyFluxesJoules[slot] = bulkEnthalpyFlux;
                record->edgeSkinEnthalpyFluxesJoules[slot] = skinEnthalpyFlux;
            }

            // Exact opposite-sign accounting: leaving firstTile (-volumeFlux) and entering secondTile (+volumeFlux).
            world::accumulate(tileSeamBoundaryFluxes[binding.firstTileIndex], -volumeFlux);
            world::accumulate(tileSeamBoundaryFluxes[binding.secondTileIndex], volumeFlux);
            const double dischargeMagnitude = std::abs(coupledState.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
            tileSeamMaximumDischarges[binding.firstTileIndex] =
                std::max(tileSeamMaximumDischarges[binding.firstTileIndex], dischargeMagnitude);
            tileSeamMaximumDischarges[binding.secondTileIndex] =
                std::max(tileSeamMaximumDischarges[binding.secondTileIndex], dischargeMagnitude);
        }
    }

    tileLedgersOut.resize(tileCount);
    const auto evaluateTile = [&](std::size_t tileIndex) noexcept {
        const auto& tile = *coupledTiles[tileIndex];
        const auto& configuration = tile.solverConfiguration;
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const SurfaceFlowCellState> tileCells(coupledState.cells.data() + cellOffset,
                                                              layout.cellsPerTile);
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

        for (std::size_t localIndex = 0U; localIndex < layout.cellsPerTile; ++localIndex) {
            const std::size_t globalIndex = cellOffset + localIndex;
            auto& cell = coupledState.cells[globalIndex];
            const double area = coupledGraph.cellAreasSquareMeters[globalIndex];

            if (useCoupledRadiativeSkin) {
                const auto row = static_cast<std::uint32_t>(localIndex / side);
                const auto column = static_cast<std::uint32_t>(localIndex % side);
                const double renewalRate = evaluateTileCellKinematicSkinRenewalRatePerSecond(
                    tileCells, tileDischarges, side, tile.cellSpacingMeters, row, column,
                    preStepSnapshot.surfaceElevationsMeters[globalIndex], substepSeconds);
                const CellRadiativeSkinOutcome cellOutcome =
                    advanceSingleCellRadiativeSurfaceSkin(cell, coupledSkinTemperaturesKelvin[globalIndex], area,
                                                          preStepSnapshot.advectedSkinAnomaliesJoules[globalIndex],
                                                          renewalRate, substepSeconds, configuration);
                world::accumulate(radiatedSum, cellOutcome.radiatedEnergyJoules);
                world::accumulate(solarSum, cellOutcome.absorbedSolarEnergyJoules);
                world::accumulate(conductionSum, cellOutcome.substrateConductionEnergyJoules);
                world::accumulate(solidifiedSum, cellOutcome.netSolidifiedVolumeCubicMeters);
            } else {
                coupledSkinTemperaturesKelvin[globalIndex] = cell.temperatureKelvin;
            }

            world::accumulate(finalMobileSum, cell.mobileDepthMeters * area);
            world::accumulate(finalTotalSum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area);
            world::accumulate(outerBoundarySum, workspace.boundaryVolumeFluxesCubicMeters[globalIndex]);
            world::accumulate(viscousSum, workspace.cellViscousHeatingJoules[globalIndex]);
        }

        double maximumUnitDischarge = tileSeamMaximumDischarges[tileIndex];
        for (const double value : tileDischarges) {
            maximumUnitDischarge = std::max(maximumUnitDischarge, std::abs(value));
        }

        const double initialTotal = initialTileTotals[tileIndex].totalVolumeCubicMeters;
        const double finalTotal = world::combined(finalTotalSum);
        const double totalBoundaryVolume =
            world::combined(outerBoundarySum) + world::combined(tileSeamBoundaryFluxes[tileIndex]);
        const double volumeResidual = (finalTotal - initialTotal) - totalBoundaryVolume;
        const double volumeScale =
            std::max({std::abs(initialTotal), std::abs(finalTotal), std::abs(totalBoundaryVolume), 1.0});

        tileLedgersOut[tileIndex] = SurfaceFlowLedger{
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
    };

    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            evaluateTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, evaluateTile);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
