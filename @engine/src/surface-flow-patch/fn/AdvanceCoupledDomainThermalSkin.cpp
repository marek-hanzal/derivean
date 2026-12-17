// Cohesive coupled-domain thermal-skin and ledger evaluator (~431 lines): balances 4 row strips per tile
// (36 strips across a 3 x 3 domain) across WorkQueue with precomputed tile axis velocities and exact 1T == NT
// deterministic strip-ordered compensated summation for volume, energy, and seam-flux ledgers.
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/EvaluateConvectiveCrustFoundering.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr std::size_t parallelRowStripsPerTile = 4U;

struct StripVolumeAccumulators {
    double mobileVolumeCubicMeters = 0.0;
    double totalVolumeCubicMeters = 0.0;
    std::size_t wetSilicateCellCount = 0U;
    std::size_t crystalLockedWetCellCount = 0U;
};

struct StripThermalLedgerAccumulators {
    double finalMobileVolumeCubicMeters = 0.0;
    double finalTotalVolumeCubicMeters = 0.0;
    double outerBoundaryVolumeCubicMeters = 0.0;
    double viscousHeatingJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
};

} // namespace

void captureCoupledDomainThermalSkinSnapshot(const SurfaceFlowGraph& coupledGraph, const SurfaceFlowState& coupledState,
                                             std::span<const double> coupledSkinTemperaturesKelvin,
                                             std::span<const double> coupledCrustThicknessesMeters,
                                             const CoupledSurfaceFlowDomainLayout& layout,
                                             const SurfaceFlowConfiguration& configuration,
                                             PreStepThermalSkinSnapshot& snapshotOut,
                                             std::vector<TileVolumeTotals>& initialTileTotalsOut,
                                             core::WorkQueue* workQueue) {
    const std::size_t cellCount = coupledState.cells.size();
    const std::size_t tileCount = layout.tileKeys.size();
    const std::uint32_t side = layout.gridSideCells;
    snapshotOut.surfaceElevationsMeters.resize(cellCount);
    snapshotOut.mobileVolumesCubicMeters.resize(cellCount);
    snapshotOut.densitiesKilogramsPerCubicMeter.resize(cellCount);
    snapshotOut.skinEnergyAnomaliesJoules.resize(cellCount);
    snapshotOut.domainSkinAdvectionMobility = 1.0;
    initialTileTotalsOut.resize(tileCount);

    const std::size_t stripsPerTile = side >= parallelRowStripsPerTile ? parallelRowStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    std::vector<StripVolumeAccumulators> stripTotals(totalStrips);

    const auto captureStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t beginLocal = static_cast<std::size_t>(beginRow) * side;
        const std::size_t endLocal = static_cast<std::size_t>(endRow) * side;

        world::CompensatedSum mobileVolumeSum{};
        world::CompensatedSum totalVolumeSum{};
        std::size_t wetSilicateCount = 0U;
        std::size_t crystalLockedCount = 0U;
        for (std::size_t localIndex = beginLocal; localIndex < endLocal; ++localIndex) {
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
                const double skinThickness = computeRadiativeSkinThicknessMetersInline(cell.mobileDepthMeters);
                const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
                const double bulkSpecificEnergy = computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
                const double skinTemperature = coupledSkinTemperaturesKelvin[globalIndex];
                const double skinSpecificEnergy = computeCellSpecificInternalEnergyInline(cell, skinTemperature);
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] =
                    skinMass * (skinSpecificEnergy - bulkSpecificEnergy);
                if (cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin) {
                    ++wetSilicateCount;
                    const double crustThickness = globalIndex < coupledCrustThicknessesMeters.size()
                                                      ? coupledCrustThicknessesMeters[globalIndex]
                                                      : 0.0;
                    if (isWetSilicateCellSkinCrystalLocked(cell, skinTemperature, crustThickness)) {
                        ++crystalLockedCount;
                    }
                }
            } else {
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] = 0.0;
            }
        }
        stripTotals[stripTaskIndex] = StripVolumeAccumulators{
            .mobileVolumeCubicMeters = world::combined(mobileVolumeSum),
            .totalVolumeCubicMeters = world::combined(totalVolumeSum),
            .wetSilicateCellCount = wetSilicateCount,
            .crystalLockedWetCellCount = crystalLockedCount,
        };
    };

    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            captureStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, captureStrip);
    }

    std::size_t totalWetSilicateCells = 0U;
    std::size_t totalCrystalLockedCells = 0U;
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        world::CompensatedSum tileMobileSum{};
        world::CompensatedSum tileTotalSum{};
        for (std::size_t stripIndex = 0U; stripIndex < stripsPerTile; ++stripIndex) {
            const auto& strip = stripTotals[tileIndex * stripsPerTile + stripIndex];
            world::accumulate(tileMobileSum, strip.mobileVolumeCubicMeters);
            world::accumulate(tileTotalSum, strip.totalVolumeCubicMeters);
            totalWetSilicateCells += strip.wetSilicateCellCount;
            totalCrystalLockedCells += strip.crystalLockedWetCellCount;
        }
        initialTileTotalsOut[tileIndex] = TileVolumeTotals{
            .mobileVolumeCubicMeters = world::combined(tileMobileSum),
            .totalVolumeCubicMeters = world::combined(tileTotalSum),
        };
    }
    snapshotOut.domainSkinAdvectionMobility =
        evaluateDomainCrustalLidAdvectionMobility(totalWetSilicateCells, totalCrystalLockedCells);
}

void advanceCoupledDomainRadiativeSkinAndLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const SurfaceFlowGraph& coupledGraph, SurfaceFlowState& coupledState,
    std::span<double> coupledSkinTemperaturesKelvin, std::span<double> coupledCrustThicknessesMeters,
    PreStepThermalSkinSnapshot& preStepSnapshot, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters, const SurfaceFlowWorkspace& workspace,
    double substepSeconds, double runningElapsedSeconds, std::uint64_t canonicalSubstepIndex,
    bool useCoupledRadiativeSkin, std::uint32_t linearSolverIterations, core::WorkQueue* workQueue,
    std::vector<SurfaceFlowLedger>& tileLedgersOut, std::vector<SurfaceFlowSeamFluxRecord>* seamRecordsOut) {
    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    if (useCoupledRadiativeSkin) {
        std::vector<double> tileAmbientSkinRatios(tileCount, 0.0);
        std::vector<ActiveTileConvectiveThermalSummary> tileConvectiveSummaries(tileCount);
        std::vector<const LocalSurfaceFlowPatch*> constTiles(tileCount, nullptr);
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            tileAmbientSkinRatios[tileIndex] = evaluateQuiescentAmbientSkinRatio(
                *coupledTiles[tileIndex], runningElapsedSeconds, canonicalSubstepIndex);
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            tileConvectiveSummaries[tileIndex] = summarizeTileConvectiveTemperatures(
                *coupledTiles[tileIndex],
                std::span<const SurfaceFlowCellState>(coupledState.cells.data() + cellOffset, layout.cellsPerTile),
                coupledSkinTemperaturesKelvin.subspan(cellOffset, layout.cellsPerTile), runningElapsedSeconds);
            constTiles[tileIndex] = coupledTiles[tileIndex];
        }
        advectSkinEnergyAnomaliesConservatively(coupledGraph, workspace, preStepSnapshot, coupledState.cells,
                                                tileAmbientSkinRatios, layout.cellsPerTile, workQueue,
                                                tileConvectiveSummaries, constTiles, runningElapsedSeconds);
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

    const std::size_t stripsPerTile = side >= parallelRowStripsPerTile ? parallelRowStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    if (useCoupledRadiativeSkin) {
        const std::size_t totalCells = tileCount * layout.cellsPerTile;
        preStepSnapshot.cellEastVelocitiesMetersPerSecond.resize(totalCells);
        preStepSnapshot.cellSouthVelocitiesMetersPerSecond.resize(totalCells);
        const auto computeVelocityStrip = [&](std::size_t stripTaskIndex) noexcept {
            const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
            const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
            const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
            const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
            precomputeTileRowStripAxisVelocitiesMetersPerSecond(
                std::span<const SurfaceFlowCellState>(coupledState.cells.data() + cellOffset, layout.cellsPerTile),
                std::span<const double>(coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset,
                                        layout.internalEdgesPerTile),
                side, beginRow, endRow,
                std::span<double>(preStepSnapshot.cellEastVelocitiesMetersPerSecond.data() + cellOffset,
                                  layout.cellsPerTile),
                std::span<double>(preStepSnapshot.cellSouthVelocitiesMetersPerSecond.data() + cellOffset,
                                  layout.cellsPerTile));
        };
        if (workQueue == nullptr || totalStrips <= 1U) {
            for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
                computeVelocityStrip(stripTaskIndex);
            }
        } else {
            workQueue->runBatch(totalStrips, computeVelocityStrip);
        }
    }

    std::vector<StripThermalLedgerAccumulators> stripAccumulators(totalStrips);
    const auto evaluateThermalStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const auto& tile = *coupledTiles[tileIndex];
        const auto& configuration = tile.solverConfiguration;
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const SurfaceFlowCellState> tileCells(coupledState.cells.data() + cellOffset,
                                                              layout.cellsPerTile);
        const std::span<const double> tileDischarges(
            coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset, layout.internalEdgesPerTile);
        const std::span<const double> tileEastVelocities =
            useCoupledRadiativeSkin
                ? std::span<const double>(preStepSnapshot.cellEastVelocitiesMetersPerSecond.data() + cellOffset,
                                          layout.cellsPerTile)
                : std::span<const double>{};
        const std::span<const double> tileSouthVelocities =
            useCoupledRadiativeSkin
                ? std::span<const double>(preStepSnapshot.cellSouthVelocitiesMetersPerSecond.data() + cellOffset,
                                          layout.cellsPerTile)
                : std::span<const double>{};

        world::CompensatedSum finalMobileSum{};
        world::CompensatedSum finalTotalSum{};
        world::CompensatedSum outerBoundarySum{};
        world::CompensatedSum viscousSum{};
        world::CompensatedSum radiatedSum{};
        world::CompensatedSum solarSum{};
        world::CompensatedSum conductionSum{};
        world::CompensatedSum solidifiedSum{};

        const bool hasConvectiveField = tile.cellDirectionsUnit.size() == layout.cellsPerTile &&
                                        tile.planetRadiusMeters > 0.0 &&
                                        coupledCrustThicknessesMeters.size() >= cellOffset + layout.cellsPerTile;
        const bool hasExpansivities = tile.cellThermalExpansivitiesPerKelvin.size() == layout.cellsPerTile;
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t localIndex = rowOffset + column;
                const std::size_t globalIndex = cellOffset + localIndex;
                auto& cell = coupledState.cells[globalIndex];
                const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
                if (useCoupledRadiativeSkin) {
                    const double kinematicRenewalRate =
                        evaluateTileCellKinematicSkinRenewalRateFromPrecomputedVelocities(
                            tileCells, tileDischarges, tileEastVelocities, tileSouthVelocities, side,
                            tile.cellSpacingMeters, row, column, preStepSnapshot.surfaceElevationsMeters[globalIndex],
                            substepSeconds);
                    double effectiveConductiveLayerMeters = defaultRadiativeConductiveBoundaryLayerMeters;
                    double totalRenewalRate = kinematicRenewalRate;
                    if (hasConvectiveField && tile.enableAstronomicalForcing) {
                        const double thermalExpansivity =
                            hasExpansivities ? tile.cellThermalExpansivitiesPerKelvin[localIndex] : 3.0e-5;
                        const ConvectivePlateSample convectiveGeometry =
                            localIndex < tile.cellConvectivePlateSamples.size()
                                ? tile.cellConvectivePlateSamples[localIndex]
                                : evaluateWorldConvectivePlateField(tile.cellDirectionsUnit[localIndex],
                                                                    tile.planetRadiusMeters);
                        const ConvectiveCrustStepResult convectiveStep = advanceCellConvectiveCrustThicknessMeters(
                            cell, coupledSkinTemperaturesKelvin[globalIndex], tile.surfaceGravityMetersPerSecondSquared,
                            thermalExpansivity, kinematicRenewalRate, convectiveGeometry.riftWeight,
                            convectiveGeometry.criticalCrustFactor, runningElapsedSeconds, substepSeconds, true,
                            coupledCrustThicknessesMeters[globalIndex]);
                        effectiveConductiveLayerMeters = convectiveStep.effectiveConductiveLayerMeters;
                        totalRenewalRate =
                            std::min(defaultMaximumSkinRenewalRatePerSecond,
                                     kinematicRenewalRate + convectiveStep.convectiveRenewalRatePerSecond);
                    }
                    const CellRadiativeSkinOutcome cellOutcome = advanceSingleCellRadiativeSurfaceSkin(
                        cell, coupledSkinTemperaturesKelvin[globalIndex], area,
                        preStepSnapshot.advectedSkinAnomaliesJoules[globalIndex], totalRenewalRate, substepSeconds,
                        configuration, effectiveConductiveLayerMeters);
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
        }
        stripAccumulators[stripTaskIndex] = StripThermalLedgerAccumulators{
            .finalMobileVolumeCubicMeters = world::combined(finalMobileSum),
            .finalTotalVolumeCubicMeters = world::combined(finalTotalSum),
            .outerBoundaryVolumeCubicMeters = world::combined(outerBoundarySum),
            .viscousHeatingJoules = world::combined(viscousSum),
            .radiatedEnergyJoules = world::combined(radiatedSum),
            .absorbedSolarEnergyJoules = world::combined(solarSum),
            .substrateConductionEnergyJoules = world::combined(conductionSum),
            .netSolidifiedVolumeCubicMeters = world::combined(solidifiedSum),
        };
    };

    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            evaluateThermalStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, evaluateThermalStrip);
    }

    tileLedgersOut.resize(tileCount);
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
        const double totalBoundaryVolume = world::combined(outerBoundarySum) +
                                           world::combined(tileSeamBoundaryFluxes[tileIndex]) + deferredBoundaryVolume;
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
    }
}

} // namespace derivean::engine::surfaceFlowPatch
