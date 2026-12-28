#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DepositSurficialStratigraphy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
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
                                    core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    // 3. Finalize unsigned donor->receiver silicate, enthalpy, and rock-cycle transfers per edge.
    //    Dense metallic iron lag remains strictly immobile (surfaceIron change == 0).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            world::CompensatedSum chunkMass{};
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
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

    return planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms);
}

void gatherAeolianCellTransfers(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                const ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 4. Zero-scatter parallel cell gather guaranteeing bitwise 1T == NT parity, exact antisymmetric zero-sum
    //    conservation of silicate mass, carbonate mass, pore fluid, and crustal internal energy through stratigraphy.
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkRunoffSeepage(cellChunkCount, 0.0);
    double* chunkRunoffPointer = chunkRunoffSeepage.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRunoff{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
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
                const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];

                const double removedBasaltPerArea = std::max(0.0, -deltaBasalt) * inverseArea;
                const double removedFelsicPerArea = std::max(0.0, -deltaFelsic) * inverseArea;
                const double removedCoarsePerArea = std::max(0.0, -deltaCoarse) * inverseArea;
                const double removedFinePerArea = std::max(0.0, -deltaFine) * inverseArea;
                const double removedCarbonatePerArea = std::max(0.0, -deltaCarbonate) * inverseArea;
                if (removedBasaltPerArea > 0.0 || removedFelsicPerArea > 0.0 || removedCoarsePerArea > 0.0 ||
                    removedFinePerArea > 0.0 || removedCarbonatePerArea > 0.0) {
                    const double liberatedFluid =
                        columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                            columns.stratigraphy, cellIndex, removedBasaltPerArea, removedFelsicPerArea,
                            removedCoarsePerArea, removedFinePerArea, removedCarbonatePerArea, 0.0, 0.0,
                            erodedRockDepth > 0.0);
                    if (liberatedFluid > 0.0) {
                        const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                            columns, cellIndex, liberatedFluid * cellArea);
                        if (runoff > 0.0) {
                            world::accumulate(localRunoff, runoff);
                        }
                    }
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
                planetColumns::depositSurficialClasticsAndCarbonateIntoColumn(
                    columns, cellIndex, cellArea, inverseArea, addedBasaltPerArea, addedFelsicPerArea,
                    addedCoarsePerArea, addedFinePerArea, addedCarbonatePerArea, aeolianPorosity, false);

                columns.crustInternalEnergyJoules[cellIndex] =
                    std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaEnergy);
                planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
                if (deltaSoil != 0.0 && cellIndex < columns.soilRegolithMassKilograms.size()) {
                    const double maximumSoil = std::max(
                        0.0, (columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex]) -
                                 (columns.coarseSiliciclasticMassKilograms[cellIndex] +
                                  columns.fineSiliciclasticMassKilograms[cellIndex]));
                    columns.soilRegolithMassKilograms[cellIndex] =
                        std::clamp(columns.soilRegolithMassKilograms[cellIndex] + deltaSoil, 0.0, maximumSoil);
                }
                planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, previousCarbonate);
                planetColumns::erodeColumnVolcanicEdifices(columns, cellIndex, erodedRockDepth);

                const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                columns.felsicMassKilograms[cellIndex] +
                                                columns.surfaceIronMassKilograms[cellIndex];
                if (updatedCrustMass > 0.0) {
                    const double felsicFraction =
                        std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                    const double ironFraction =
                        std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                    const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
                        columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phase);
                    columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
                    columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
                }
            }
            chunkRunoffPointer[chunkIndex] = world::combined(localRunoff);
        });
    const double totalRunoffSeepage = planetColumns::sumDeterministicChunkTotals(chunkRunoffSeepage.span());
    if (totalRunoffSeepage > 0.0) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms += totalRunoffSeepage;
    }
}

} // namespace derivean::simulation::columnAeolian::detail
