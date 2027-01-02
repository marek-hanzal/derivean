// Cohesive aeolian edge transfer finalization and zero-scatter stratigraphy cell gather supporting both full-planet
// and active subaerial + 1-ring halo subcycling (300 lines).
#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"
#include "column-aeolian/fn/FinalizeAeolianBlockScalars.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DepositSurficialStratigraphy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAeolian::detail {
namespace {

// Paola et al. (1992): aeolian saltation preferentially sorts coarse quartz sand grains.
inline constexpr double aeolianCoarseSortingEnergyFactor = 0.90;

} // namespace

double finalizeAeolianEdgeTransfers(const planetColumns::PlanetColumns& columns,
                                    const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                    std::size_t edgeChunkSize, ColumnAeolianWorkspace& workspace,
                                    core::WorkQueue* workQueue, bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t itemEdgeCount = activeSubsetOnly ? workspace.activeSubaerialEdgeIndices.size() : edgeCount;
    if (itemEdgeCount == 0U) {
        return 0.0;
    }
    const std::size_t dispatchEdgeChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicEdgeChunkSize(itemEdgeCount) : edgeChunkSize;
    const std::size_t dispatchEdgeChunkCount =
        planetColumns::computeDeterministicChunkCount(itemEdgeCount, dispatchEdgeChunkSize);
    if (workspace.chunkTransportedMassKilograms.size() < dispatchEdgeChunkCount) {
        workspace.chunkTransportedMassKilograms.resize(dispatchEdgeChunkCount);
    }
    const std::uint32_t* activeEdgesPointer = activeSubsetOnly ? workspace.activeSubaerialEdgeIndices.data() : nullptr;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    // 3. Finalize unsigned donor->receiver silicate, enthalpy, and rock-cycle transfers per edge.
    //    Dense metallic iron lag remains strictly immobile (surfaceIron change == 0).
    planetColumns::dispatchDeterministicChunks(
        itemEdgeCount, dispatchEdgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            world::CompensatedSum chunkMass{};
            for (std::size_t itemPosition = beginEdge; itemPosition < endEdge; ++itemPosition) {
                const std::size_t edgeIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(activeEdgesPointer[itemPosition]) : itemPosition;
                const double rawSignedMass = workspace.edgeRawSignedMassKilograms[edgeIndex];
                if (rawSignedMass == 0.0) {
                    workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                    continue;
                }
                const auto& metrics = edgeMetricsPointer[edgeIndex];
                const bool firstIsDonor = rawSignedMass > 0.0;
                const std::uint32_t donor = firstIsDonor ? metrics.firstCellIndex : metrics.secondCellIndex;
                const double donorBasaltMass = columns.basaltMassKilograms[donor];
                const double donorFelsicMass = columns.felsicMassKilograms[donor];
                const double donorSilicateMass = donorBasaltMass + donorFelsicMass;
                const double donorLimiter = workspace.cellDonorLimiter[donor];
                if (!(donorSilicateMass > 0.0) || !(donorLimiter > 0.0)) {
                    workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                    continue;
                }
                const double limitedMass = std::min(std::abs(rawSignedMass) * donorLimiter, donorSilicateMass);
                const double transferFraction = std::clamp(limitedMass / donorSilicateMass, 0.0, 1.0);
                const double movedFelsic = limitedMass * workspace.cellDonorFelsicFraction[donor];
                const double movedBasalt = std::max(0.0, limitedMass - movedFelsic);
                const double movedSilicate = movedBasalt + movedFelsic;
                const double movedEnergy =
                    movedSilicate * workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram[donor];
                const double movedCarbonate =
                    columns.crustCarbonateCarbonDioxideMassKilograms[donor] * transferFraction;
                const double donorSoilStripRatio = workspace.cellDonorSoilStripRatio[donor];
                const double removedSoil = donorSoilStripRatio > 0.0 ? (movedSilicate * donorSoilStripRatio) : 0.0;
                const double remainingSilicate =
                    removedSoil > 0.0 ? std::max(0.0, movedSilicate - removedSoil) : movedSilicate;
                const auto detachment = planetColumns::evaluateEdgeProportionSiliciclasticDetachment(
                    donorBasaltMass, donorFelsicMass, columns.coarseSiliciclasticMassKilograms[donor],
                    columns.fineSiliciclasticMassKilograms[donor], workspace.cellDonorCoverStripRatio[donor],
                    remainingSilicate, aeolianCoarseSortingEnergyFactor, 0.0);
                const double receiverFine = removedSoil > 0.0 ? (detachment.transportedFineKilograms + removedSoil)
                                                              : detachment.transportedFineKilograms;
                const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
                const double movedVolume = movedBasalt * inverseBasaltDensity + movedFelsic * inverseFelsicDensity;
                workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{
                    .directionSign = firstIsDonor ? 1.0 : -1.0,
                    .basaltMassKilograms = movedBasalt,
                    .felsicMassKilograms = movedFelsic,
                    .crustInternalEnergyJoules = movedEnergy,
                    .crustCarbonateCarbonDioxideMassKilograms = movedCarbonate,
                    .donorRemovedCoarseKilograms = detachment.donorRemovedCoarseKilograms,
                    .donorRemovedFineKilograms = detachment.donorRemovedFineKilograms,
                    .donorRemovedSoilKilograms = removedSoil,
                    .receiverAddedCoarseKilograms = detachment.transportedCoarseKilograms,
                    .receiverAddedFineKilograms = receiverFine,
                    .donorErodedRockDepthMeters = movedVolume / donorArea,
                };
                world::accumulate(chunkMass, movedSilicate);
            }
            workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkMass);
        });

    return planetColumns::sumDeterministicChunkTotals(
        std::span<const double>(workspace.chunkTransportedMassKilograms.data(), dispatchEdgeChunkCount));
}

void gatherAeolianCellTransfers(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                const ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue,
                                bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t itemCellCount =
        activeSubsetOnly ? workspace.activeSubaerialCellIndices.size() : static_cast<std::size_t>(cellCount);
    if (itemCellCount == 0U) {
        return;
    }

    // 4. Zero-scatter parallel cell gather guaranteeing bitwise 1T == NT parity, exact antisymmetric zero-sum
    //    conservation of silicate mass, carbonate mass, pore fluid, and crustal internal energy through stratigraphy.
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    std::array<columnStratigraphy::detail::StratigraphicLayerReadPointers,
               columnStratigraphy::maximumStratigraphicUnitsPerColumn>
        layerReadPointers{};
    const std::uint32_t allocatedLayerCount = std::min(columnStratigraphy::maximumStratigraphicUnitsPerColumn,
                                                       static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
    for (std::uint32_t layerIndex = 0U; layerIndex < allocatedLayerCount; ++layerIndex) {
        layerReadPointers[layerIndex] =
            columnStratigraphy::detail::buildLayerReadPointers(columns.stratigraphy.layers[layerIndex]);
    }
    const std::size_t dispatchCellChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicColumnChunkSize(itemCellCount) : cellChunkSize;
    const std::size_t dispatchCellChunkCount =
        planetColumns::computeDeterministicChunkCount(itemCellCount, dispatchCellChunkSize);
    const std::uint32_t* activeCellsPointer = activeSubsetOnly ? workspace.activeSubaerialCellIndices.data() : nullptr;
    const std::uint8_t* activeEdgeFlagsPointer =
        activeSubsetOnly ? workspace.edgeIsActiveSubaerialFlags.data() : nullptr;
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
        dispatchCellChunkCount);
    auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
    planetColumns::dispatchDeterministicChunks(
        itemCellCount, dispatchCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            constexpr std::size_t tileColumnCount = 64U;
            std::array<std::uint32_t, tileColumnCount> blockColumnIndices{};
            std::array<double, tileColumnCount> blockDeltaSoil{};
            std::array<double, tileColumnCount> blockPreviousCarbonate{};
            std::array<double, tileColumnCount> blockErodedRockDepth{};
            for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                const std::size_t blockCount = blockEnd - blockBegin;
                std::uint64_t mutatedMask = 0ULL;
                for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                    const std::size_t cellIndex =
                        activeSubsetOnly ? static_cast<std::size_t>(activeCellsPointer[blockBegin + offset])
                                         : (blockBegin + offset);
                    blockColumnIndices[offset] = static_cast<std::uint32_t>(cellIndex);
                    double deltaBasalt = 0.0;
                    double deltaFelsic = 0.0;
                    double deltaEnergy = 0.0;
                    double deltaCoarse = 0.0;
                    double deltaFine = 0.0;
                    double deltaSoil = 0.0;
                    double deltaCarbonate = 0.0;
                    double erodedRockDepth = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        if (activeSubsetOnly && activeEdgeFlagsPointer[edgeIndex] == 0U) {
                            continue;
                        }
                        const auto& transfer = workspace.edgeTransfers[edgeIndex];
                        if (transfer.directionSign == 0.0) {
                            continue;
                        }
                        const bool cellIsDonor = (static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  transfer.directionSign) > 0.0;
                        if (cellIsDonor) {
                            deltaBasalt -= transfer.basaltMassKilograms;
                            deltaFelsic -= transfer.felsicMassKilograms;
                            deltaEnergy -= transfer.crustInternalEnergyJoules;
                            deltaCoarse -= transfer.donorRemovedCoarseKilograms;
                            deltaFine -= transfer.donorRemovedFineKilograms;
                            deltaSoil -= transfer.donorRemovedSoilKilograms;
                            deltaCarbonate -= transfer.crustCarbonateCarbonDioxideMassKilograms;
                            erodedRockDepth += transfer.donorErodedRockDepthMeters;
                        } else {
                            deltaBasalt += transfer.basaltMassKilograms;
                            deltaFelsic += transfer.felsicMassKilograms;
                            deltaEnergy += transfer.crustInternalEnergyJoules;
                            deltaCoarse += transfer.receiverAddedCoarseKilograms;
                            deltaFine += transfer.receiverAddedFineKilograms;
                            deltaCarbonate += transfer.crustCarbonateCarbonDioxideMassKilograms;
                        }
                    }
                    if (deltaBasalt == 0.0 && deltaFelsic == 0.0 && deltaEnergy == 0.0 && deltaCoarse == 0.0 &&
                        deltaFine == 0.0 && deltaSoil == 0.0 && deltaCarbonate == 0.0 && erodedRockDepth == 0.0) {
                        continue;
                    }
                    const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double inverseArea = 1.0 / cellArea;
                    blockDeltaSoil[offset] = deltaSoil;
                    blockPreviousCarbonate[offset] = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
                    blockErodedRockDepth[offset] = erodedRockDepth;

                    const double removedBasaltPerArea = std::max(0.0, -deltaBasalt) * inverseArea;
                    const double removedFelsicPerArea = std::max(0.0, -deltaFelsic) * inverseArea;
                    const double removedCoarsePerArea = std::max(0.0, -deltaCoarse) * inverseArea;
                    const double removedFinePerArea = std::max(0.0, -deltaFine) * inverseArea;
                    const double removedCarbonatePerArea = std::max(0.0, -deltaCarbonate) * inverseArea;
                    if (removedBasaltPerArea > 0.0 || removedFelsicPerArea > 0.0 || removedCoarsePerArea > 0.0 ||
                        removedFinePerArea > 0.0 || removedCarbonatePerArea > 0.0) {
                        const auto removal =
                            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                                columns.stratigraphy, cellIndex, removedBasaltPerArea, removedFelsicPerArea,
                                removedCoarsePerArea, removedFinePerArea, removedCarbonatePerArea, 0.0, 0.0,
                                erodedRockDepth > 0.0);
                        const double runoff =
                            removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0
                                ? planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                      columns, cellIndex,
                                      removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea)
                                : 0.0;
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

                    const double addedBasaltPerArea = std::max(0.0, deltaBasalt) * inverseArea;
                    const double addedFelsicPerArea = std::max(0.0, deltaFelsic) * inverseArea;
                    const double addedCoarsePerArea = std::max(0.0, deltaCoarse) * inverseArea;
                    const double addedFinePerArea = std::max(0.0, deltaFine) * inverseArea;
                    const double addedCarbonatePerArea = std::max(0.0, deltaCarbonate) * inverseArea;
                    const double depositSolidThicknessMeters =
                        addedBasaltPerArea / columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter +
                        addedFelsicPerArea / columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter +
                        (addedCarbonatePerArea * columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass) /
                            columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
                    const float aeolianPorosity = columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(
                        columnStratigraphy::coarseClasticInitialPorosityFraction,
                        columnStratigraphy::coarseClasticCompactionDecayPerMeter, depositSolidThicknessMeters);
                    static_cast<void>(planetColumns::depositSurficialClasticsAndCarbonateIntoColumn(
                        columns, cellIndex, cellArea, inverseArea, addedBasaltPerArea, addedFelsicPerArea,
                        addedCoarsePerArea, addedFinePerArea, addedCarbonatePerArea, aeolianPorosity, false));

                    columns.crustInternalEnergyJoules[cellIndex] =
                        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaEnergy);
                    mutatedMask |= (1ULL << offset);
                }

                if (mutatedMask == 0ULL) {
                    continue;
                }
                const std::span<const std::uint32_t> tileColumnSpan(blockColumnIndices.data(), blockCount);
                if (activeSubsetOnly) {
                    planetColumns::refreshMutatedColumnStratigraphyForTileIndicesWithPointers(
                        columns.stratigraphy, layerReadPointers.data(), allocatedLayerCount, tileColumnSpan,
                        mutatedMask, sharedDerivedOutputs);
                } else {
                    columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedMaskWithPointers(
                        columns.stratigraphy, layerReadPointers.data(), allocatedLayerCount, blockBegin, mutatedMask,
                        sharedDerivedOutputs);
                }
                finalizeAeolianMutatedBlockScalars(columns, tileColumnSpan, mutatedMask, blockDeltaSoil,
                                                   blockPreviousCarbonate, blockErodedRockDepth);
            }
            chunkSurfacePointer[chunkIndex] = localExchange.combined();
        });
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges.span()));
}

} // namespace derivean::simulation::columnAeolian::detail
