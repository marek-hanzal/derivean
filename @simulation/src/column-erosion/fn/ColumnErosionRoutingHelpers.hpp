#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnErosion::detail {

struct ColumnDetachedErosionLoad {
    double erodedBasaltKilograms = 0.0;
    double erodedFelsicKilograms = 0.0;
    double erodedEnergyJoules = 0.0;
    double erodedCarbonateKilograms = 0.0;
    double actualRockDepthMeters = 0.0;
    planetColumns::SiliciclasticDetachmentSplit detachment{};
};

inline void resetColumnErosionTransferCell(ColumnErosionWorkspace& workspace, std::uint32_t cellIndex) noexcept {
    workspace.incomingSedimentBasaltKilograms[cellIndex] = 0.0;
    workspace.incomingSedimentFelsicKilograms[cellIndex] = 0.0;
    workspace.incomingSedimentEnergyJoules[cellIndex] = 0.0;
    workspace.incomingSedimentCoarseKilograms[cellIndex] = 0.0;
    workspace.incomingSedimentFineKilograms[cellIndex] = 0.0;
    workspace.incomingSedimentCarbonateKilograms[cellIndex] = 0.0;
    workspace.deltaBasaltKilograms[cellIndex] = 0.0;
    workspace.deltaFelsicKilograms[cellIndex] = 0.0;
    workspace.deltaCrustEnergyJoules[cellIndex] = 0.0;
    workspace.deltaCoarseKilograms[cellIndex] = 0.0;
    workspace.deltaFineKilograms[cellIndex] = 0.0;
    workspace.deltaCarbonateKilograms[cellIndex] = 0.0;
    workspace.deltaDepositedFreshSedimentKilograms[cellIndex] = 0.0;
    workspace.deltaErodedRockDepthMeters[cellIndex] = 0.0;
    workspace.deltaGlacialErosionDepthMeters[cellIndex] = 0.0;
    workspace.sortedCellIndices[cellIndex] = cellIndex;
}

inline void addDepositedSedimentLoadToCell(ColumnErosionWorkspace& workspace, std::uint32_t cellIndex, double basalt,
                                           double felsic, double energy, double coarse, double fine,
                                           double carbonate) noexcept {
    workspace.deltaBasaltKilograms[cellIndex] += basalt;
    workspace.deltaFelsicKilograms[cellIndex] += felsic;
    workspace.deltaCrustEnergyJoules[cellIndex] += energy;
    workspace.deltaCoarseKilograms[cellIndex] += coarse;
    workspace.deltaFineKilograms[cellIndex] += fine;
    workspace.deltaCarbonateKilograms[cellIndex] += carbonate;
    workspace.deltaDepositedFreshSedimentKilograms[cellIndex] +=
        coarse + fine + planetColumns::computeStoichiometricCarbonateMassKilograms(carbonate);
}

inline void applyCellErosionAndRouteDownslope(ColumnErosionWorkspace& workspace, std::uint32_t cellIndex,
                                              std::uint32_t receiver, double incomingBasalt, double incomingFelsic,
                                              double incomingEnergy, double incomingCoarse, double incomingFine,
                                              double incomingCarbonate, double depositedBasalt, double depositedFelsic,
                                              double depositedEnergy, double depositedCoarse, double depositedFine,
                                              double depositedCarbonate,
                                              const ColumnDetachedErosionLoad& eroded) noexcept {
    workspace.deltaBasaltKilograms[cellIndex] += depositedBasalt - eroded.erodedBasaltKilograms;
    workspace.deltaFelsicKilograms[cellIndex] += depositedFelsic - eroded.erodedFelsicKilograms;
    workspace.deltaCrustEnergyJoules[cellIndex] += depositedEnergy - eroded.erodedEnergyJoules;
    workspace.deltaCoarseKilograms[cellIndex] += depositedCoarse - eroded.detachment.donorRemovedCoarseKilograms;
    workspace.deltaFineKilograms[cellIndex] += depositedFine - eroded.detachment.donorRemovedFineKilograms;
    workspace.deltaCarbonateKilograms[cellIndex] += depositedCarbonate - eroded.erodedCarbonateKilograms;
    workspace.deltaDepositedFreshSedimentKilograms[cellIndex] +=
        depositedCoarse + depositedFine +
        planetColumns::computeStoichiometricCarbonateMassKilograms(depositedCarbonate);
    workspace.incomingSedimentBasaltKilograms[receiver] +=
        (incomingBasalt - depositedBasalt) + eroded.erodedBasaltKilograms;
    workspace.incomingSedimentFelsicKilograms[receiver] +=
        (incomingFelsic - depositedFelsic) + eroded.erodedFelsicKilograms;
    workspace.incomingSedimentEnergyJoules[receiver] += (incomingEnergy - depositedEnergy) + eroded.erodedEnergyJoules;
    workspace.incomingSedimentCoarseKilograms[receiver] +=
        (incomingCoarse - depositedCoarse) + eroded.detachment.transportedCoarseKilograms;
    workspace.incomingSedimentFineKilograms[receiver] +=
        (incomingFine - depositedFine) + eroded.detachment.transportedFineKilograms;
    workspace.incomingSedimentCarbonateKilograms[receiver] +=
        (incomingCarbonate - depositedCarbonate) + eroded.erodedCarbonateKilograms;
}

[[nodiscard]] inline ColumnDetachedErosionLoad detachConservedSilicateAndLithology(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double cellAreaSquareMeters,
    const ColumnSilicateErosionGeometry& geometry, double erodedSilicateKilograms, double sortingEnergyFactor,
    double coarseComminutionFraction, double maximumCarbonateStripFraction) noexcept {
    ColumnDetachedErosionLoad load{};
    if (!(erodedSilicateKilograms > 0.0) || !(geometry.silicateMassKilograms > 0.0)) {
        return load;
    }
    const double erodedFraction = std::clamp(erodedSilicateKilograms / geometry.silicateMassKilograms, 0.0, 1.0);
    load.erodedBasaltKilograms = geometry.basaltMassKilograms * erodedFraction;
    load.erodedFelsicKilograms = geometry.felsicMassKilograms * erodedFraction;
    const double actualErodedSilicate = load.erodedBasaltKilograms + load.erodedFelsicKilograms;
    const double specificEnthalpy =
        geometry.totalCrustMassKilograms > 0.0
            ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
            : 0.0;
    load.erodedEnergyJoules = actualErodedSilicate * specificEnthalpy;
    load.actualRockDepthMeters =
        actualErodedSilicate / (geometry.silicateDensityKilogramsPerCubicMeter * std::max(cellAreaSquareMeters, 1.0));
    load.detachment = planetColumns::evaluateTopDownSiliciclasticDetachment(
        geometry.basaltMassKilograms, geometry.felsicMassKilograms, columns.coarseSiliciclasticMassKilograms[cellIndex],
        columns.fineSiliciclasticMassKilograms[cellIndex], actualErodedSilicate, sortingEnergyFactor,
        coarseComminutionFraction);
    const double donorCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
    if (donorCarbonate > 0.0) {
        const double coverThickness =
            planetColumns::computeColumnSedimentThicknessMeters(columns, cellIndex, cellAreaSquareMeters);
        const double carbonateStripFraction = std::clamp(
            load.actualRockDepthMeters / std::max(coverThickness, minimumErodibleSilicateCrustThicknessMeters), 0.0,
            maximumCarbonateStripFraction);
        load.erodedCarbonateKilograms = std::min(donorCarbonate, donorCarbonate * carbonateStripFraction);
    }
    return load;
}

// Builds a deterministic steepest-descent directed acyclic routing graph and descending (elevation, cellIndex)
// topological order over routingSurfaceMeters.
inline void buildSteepestDescentRoutingGraph(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                             const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                             std::span<const double> routingSurfaceMeters, std::size_t cellChunkSize,
                                             ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double selfElevation = routingSurfaceMeters[cellIndex];
                std::uint32_t bestReceiver = cellIndex;
                double bestSlope = 0.0;
                double bestReceiverElevation = selfElevation;
                double bestDistance = 1.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
                    const double neighborElevation = routingSurfaceMeters[neighborIndex];
                    if (!((selfElevation - neighborElevation) > minimumFluvialRoutingElevationDropMeters)) {
                        continue;
                    }
                    const double distance = compactGeometry.cellIncidentCenterDistancesMeters[baseSlot + slot];
                    const double slope = (selfElevation - neighborElevation) / distance;
                    if (slope > bestSlope || (slope == bestSlope && (neighborElevation < bestReceiverElevation ||
                                                                     (neighborElevation == bestReceiverElevation &&
                                                                      neighborIndex < bestReceiver)))) {
                        bestSlope = slope;
                        bestReceiver = neighborIndex;
                        bestReceiverElevation = neighborElevation;
                        bestDistance = distance;
                    }
                }
                workspace.downslopeReceiverCellIndices[cellIndex] = bestReceiver;
                workspace.downslopeCenterDistancesMeters[cellIndex] = bestDistance;
            }
        });

    std::sort(workspace.sortedCellIndices.begin(), workspace.sortedCellIndices.end(),
              [&](std::uint32_t leftCell, std::uint32_t rightCell) noexcept {
                  const double leftElevation = routingSurfaceMeters[leftCell];
                  const double rightElevation = routingSurfaceMeters[rightCell];
                  return (leftElevation > rightElevation) || (leftElevation == rightElevation && leftCell > rightCell);
              });
}

inline void commitWorkspaceErosionDeltas(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                         const ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                commitColumnErosionAndLithologyDeltas(
                    columns, cellIndex, workspace.deltaBasaltKilograms[cellIndex],
                    workspace.deltaFelsicKilograms[cellIndex], workspace.deltaCrustEnergyJoules[cellIndex],
                    workspace.deltaCoarseKilograms[cellIndex], workspace.deltaFineKilograms[cellIndex],
                    workspace.deltaCarbonateKilograms[cellIndex],
                    workspace.deltaDepositedFreshSedimentKilograms[cellIndex],
                    workspace.deltaErodedRockDepthMeters[cellIndex],
                    workspace.deltaGlacialErosionDepthMeters[cellIndex]);
            }
        });
}

struct GlacialDropBounds {
    double allowedElevationDropMeters = 0.0;
    double drivingReliefMeters = 0.0;
};

// Restricts below-sea-level marine fjord overdeepening strictly to mountain-fed coastal outlet glaciers and already
// submerged grounded fjord troughs; flat coastal shelves without upstream highland ice stop cleanly at sea level.
[[nodiscard]] inline GlacialDropBounds computeGlacialDropBoundsMeters(const planetColumns::PlanetColumns& columns,
                                                                      std::uint32_t cellIndex, std::uint32_t receiver,
                                                                      bool isSubmerged, bool receiverIsSubmerged,
                                                                      double waterDepthMeters, double bedrockDropMeters,
                                                                      double flotationGroundingDepthMeters,
                                                                      bool mountainFedOutlet) noexcept {
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    GlacialDropBounds bounds{bedrockDropMeters, bedrockDropMeters};
    if (isSubmerged) {
        const double groundingFloor =
            (columns.elevationMeters[cellIndex] + waterDepthMeters) - flotationGroundingDepthMeters;
        bounds.allowedElevationDropMeters =
            std::min(bedrockDropMeters, std::max(0.0, columns.elevationMeters[cellIndex] - groundingFloor));
        bounds.drivingReliefMeters = bounds.allowedElevationDropMeters;
    } else if (receiverIsSubmerged) {
        const double receiverArea = std::max(columns.grid->cellAreasSquareMeters[receiver], 1.0);
        const double receiverWaterDepth = columns.waterMassKilograms[receiver] / (receiverArea * waterDensity);
        const double receiverSeaLevel = columns.elevationMeters[receiver] + receiverWaterDepth;
        const double freeboardMeters = std::max(0.0, columns.elevationMeters[cellIndex] - receiverSeaLevel);
        const double groundingFloor = receiverSeaLevel - flotationGroundingDepthMeters;
        bounds.allowedElevationDropMeters =
            mountainFedOutlet
                ? std::min(bedrockDropMeters, std::max(0.0, columns.elevationMeters[cellIndex] - groundingFloor))
                : std::min(bedrockDropMeters, freeboardMeters);
        bounds.drivingReliefMeters = mountainFedOutlet ? bounds.allowedElevationDropMeters : freeboardMeters;
    }
    return bounds;
}

} // namespace derivean::simulation::columnErosion::detail
