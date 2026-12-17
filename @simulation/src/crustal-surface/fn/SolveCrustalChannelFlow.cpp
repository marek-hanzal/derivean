// Cohesive implicit backward-Euler ductile crustal channel-flow solver (747 lines): EOS brittle-ductile quadrature,
// cached sorted Voronoi CSR topology, active-set SPD M-matrix solved via reusable spherical geometric multigrid PCG,
// and conservative multi-species parallel gather with exact 1T == NT determinism (Bird 1991; Clark & Royden 2000; Rey
// et al. 2001).
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t channelFlowChunkSize = 2048U;
constexpr std::uint32_t quadratureSliceCount = 6U;
constexpr double referenceChannelStrainRatePerSecond = 1.0e-15;
constexpr double poiseuilleChannelFactor = 12.0;
constexpr std::uint32_t maximumChannelActiveSetIterations = 4U;
constexpr std::uint32_t maximumChannelLinearIterations = 48U;
constexpr double intermediateChannelLinearRelativeTolerance = 1.0e-4;
constexpr double finalChannelLinearRelativeTolerance = 1.0e-6;
constexpr std::size_t maximumChannelNeighborsPerCell = 6U;

struct ChannelFlowCsrTopology {
    std::uint32_t cellCount = 0U;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<std::uint32_t> neighborEdgeIndices;
};

[[nodiscard]] std::shared_ptr<const ChannelFlowCsrTopology> acquireChannelFlowCsrTopology(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid) {
    static std::mutex cacheMutex;
    static std::array<std::shared_ptr<const ChannelFlowCsrTopology>,
                      world::voronoiSphere::maximumPlanetarySubdivisionLevel + 1U>
        cachedTopologies{};

    const std::uint32_t level = surfaceGrid.subdivisionLevel;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (level <= world::voronoiSphere::maximumPlanetarySubdivisionLevel) {
        const std::lock_guard lock{cacheMutex};
        if (cachedTopologies[level] && cachedTopologies[level]->cellCount == cellCount) {
            return cachedTopologies[level];
        }
    }

    auto topology = std::make_shared<ChannelFlowCsrTopology>();
    topology->cellCount = cellCount;
    topology->rowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        topology->rowOffsets[currentCell + 1U] =
            topology->rowOffsets[currentCell] + surfaceGrid.cellPolygonVertexCounts[currentCell];
    }
    const std::size_t entryCount = topology->rowOffsets.back();
    topology->neighborCells.resize(entryCount, 0U);
    topology->neighborEdgeIndices.resize(entryCount, 0U);

    struct NeighborEdgeSlot {
        std::uint32_t neighborCell = 0U;
        std::uint32_t edgeIndex = 0U;
    };

    std::array<NeighborEdgeSlot, maximumChannelNeighborsPerCell> sortedNeighbors{};
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        const std::size_t begin = topology->rowOffsets[currentCell];
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
            const auto& edge = surfaceGrid.edges[edgeIndex];
            sortedNeighbors[slot] = NeighborEdgeSlot{
                .neighborCell = (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex,
                .edgeIndex = edgeIndex,
            };
        }
        std::sort(sortedNeighbors.begin(), sortedNeighbors.begin() + neighborCount,
                  [](const NeighborEdgeSlot& left, const NeighborEdgeSlot& right) noexcept {
                      return left.neighborCell < right.neighborCell;
                  });
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            topology->neighborCells[begin + slot] = sortedNeighbors[slot].neighborCell;
            topology->neighborEdgeIndices[begin + slot] = sortedNeighbors[slot].edgeIndex;
        }
    }

    if (level <= world::voronoiSphere::maximumPlanetarySubdivisionLevel) {
        const std::lock_guard lock{cacheMutex};
        if (!cachedTopologies[level] || cachedTopologies[level]->cellCount != cellCount) {
            cachedTopologies[level] = topology;
        }
        return cachedTopologies[level];
    }
    return topology;
}

template <typename Callback>
void dispatchChannelChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * channelFlowChunkSize;
            const std::size_t end = std::min(begin + channelFlowChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * channelFlowChunkSize;
            const std::size_t end = std::min(begin + channelFlowChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

struct IncomingChannelFlux {
    std::uint32_t donorCellIndex = 0U;
    double crustVolumeCubicMeters = 0.0;
};

void applyConservativeChannelLayerTransfer(std::uint32_t cellCount, std::uint32_t layerIndex,
                                           std::span<const double> inverseCellAreas,
                                           std::span<const double> donorOutflowFractions,
                                           std::span<const std::uint8_t> incomingCounts,
                                           std::span<const IncomingChannelFlux> incomingFluxes,
                                           std::span<const double> donorMobileThicknesses,
                                           CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    StratigraphyLayerSnapshot snapshot{};
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, snapshot, workQueue);

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<StratigraphyChunkInventory> chunkInventories(chunkCount);

    dispatchChannelChunks(cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) {
        auto& localChunk = chunkInventories[chunkIndex];
        std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto currentCell = static_cast<std::uint32_t>(cellIndex);
            const std::uint32_t priorSlot = snapshot.priorInventorySlots.empty()
                                                ? invalidStratigraphyInventorySlot
                                                : snapshot.priorInventorySlots[currentCell];
            const auto preservePrior = [&]() {
                if (priorSlot != invalidStratigraphyInventorySlot &&
                    priorSlot + 1U < snapshot.priorInventory.entryOffsets.size()) {
                    const std::uint32_t beginOffset = snapshot.priorInventory.entryOffsets[priorSlot];
                    const std::uint32_t endOffset = snapshot.priorInventory.entryOffsets[priorSlot + 1U];
                    if (endOffset > beginOffset) {
                        localChunk.cellIndices.push_back(currentCell);
                        localChunk.entryCounts.push_back(endOffset - beginOffset);
                        localChunk.speciesEntries.insert(localChunk.speciesEntries.end(),
                                                         snapshot.priorInventory.speciesEntries.begin() + beginOffset,
                                                         snapshot.priorInventory.speciesEntries.begin() + endOffset);
                    }
                }
            };

            const double outflowFraction = donorOutflowFractions[currentCell];
            const std::uint8_t incomingCount = incomingCounts[currentCell];
            if (!(outflowFraction > 0.0) && incomingCount == 0U) {
                preservePrior();
                continue;
            }

            const double priorCellThickness =
                std::max(static_cast<double>(snapshot.priorThicknessMeters[currentCell]), 0.0);
            const double retainedThickness = priorCellThickness * std::clamp(1.0 - outflowFraction, 0.0, 1.0);
            std::uint32_t activeMask = 0U;
            if (retainedThickness > 0.0) {
                accumulateSnapshotLayerSpecies(snapshot, currentCell, priorCellThickness, retainedThickness,
                                               speciesThicknessByKey, activeMask);
            }

            const double inverseArea = inverseCellAreas[currentCell];
            const IncomingChannelFlux* incoming = incomingFluxes.data() + cellIndex * maximumChannelNeighborsPerCell;
            for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                const double donorTotalMobile = donorMobileThicknesses[donorCell];
                const double donorLayerThickness =
                    std::max(static_cast<double>(snapshot.priorThicknessMeters[donorCell]), 0.0);
                if (!(donorTotalMobile > 0.0) || !(donorLayerThickness > 0.0)) {
                    continue;
                }
                const double layerShare = donorLayerThickness / donorTotalMobile;
                const double incomingThickness = (incoming[slot].crustVolumeCubicMeters * layerShare) * inverseArea;
                if (incomingThickness > 0.0) {
                    accumulateSnapshotLayerSpecies(snapshot, donorCell, donorLayerThickness, incomingThickness,
                                                   speciesThicknessByKey, activeMask);
                }
            }

            commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey, activeMask,
                                           localChunk);
        }
    });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], chunkInventories,
                                         workQueue);
}

} // namespace

CrustalChannelFlowSummary solveImplicitCrustalChannelFlow(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                          const SpeciesPropertyLookup& lookup,
                                                          const StratigraphyEvolutionInputs& inputs,
                                                          double durationSeconds, CrustalSurfaceState& stateInOut,
                                                          core::WorkQueue* workQueue) {
    CrustalChannelFlowSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    if (!(durationSeconds > 0.0) || cellCount <= 1U || edgeCount == 0U ||
        inputs.surfaceGravityMetersPerSecondSquared.size() != cellCount ||
        inputs.lithosphereThicknessMeters.size() != cellCount ||
        inputs.upperMantleTemperatureKelvin.size() != cellCount ||
        inputs.upperMantleDensityKilogramsPerCubicMeter.size() != cellCount) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    std::vector<double> cellAreas(cellCount, 0.0);
    std::vector<double> inverseCellAreas(cellCount, 0.0);
    std::vector<double> airyElevations(cellCount, 0.0);
    std::vector<double> mobileThicknesses(cellCount, 0.0);
    std::vector<double> crustalDensities(cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    std::vector<double> buoyancyContrasts(cellCount, 0.0);
    std::vector<double> ductileChannelThicknesses(cellCount, 0.0);
    std::vector<double> ductileInverseViscositySums(cellCount, 0.0);
    std::vector<double> columnYieldStresses(cellCount, 5.0e8);

    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    // Pass 1: Evaluate local Airy elevation, EOS ductile lower-crustal channel thickness & harmonic viscosity,
    // and brittle-ductile crustal yield stress across each cell.
    dispatchChannelChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            std::size_t lowerCursor =
                findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
            std::size_t upperCursor =
                findStratigraphyInventoryCursorStart(upperCells, static_cast<std::uint32_t>(begin));
            std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));

            for (std::size_t index = begin; index < end; ++index) {
                const auto currentCell = static_cast<std::uint32_t>(index);
                const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCell];
                cellAreas[currentCell] = area;
                inverseCellAreas[currentCell] = area > 0.0 ? (1.0 / area) : 0.0;

                const double lowerThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]), 0.0);
                const double upperThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][currentCell]), 0.0);
                const double capThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][currentCell]), 0.0);

                const std::uint32_t lowerSlot =
                    lowerThickness > 0.0 ? advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell)
                                         : invalidStratigraphyInventorySlot;
                const std::uint32_t upperSlot =
                    upperThickness > 0.0 ? advanceStratigraphyInventoryCursor(upperCells, upperCursor, currentCell)
                                         : invalidStratigraphyInventorySlot;
                const std::uint32_t capSlot = capThickness > 0.0
                                                  ? advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell)
                                                  : invalidStratigraphyInventorySlot;

                const double mantleDensity =
                    std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
                const double lowerDensity =
                    lowerThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                               stateInOut, lookup, lowerCrustLayerIndex, currentCell, lowerSlot, true)
                                         : mantleDensity;
                const double upperDensity =
                    upperThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                               stateInOut, lookup, upperCrustLayerIndex, currentCell, upperSlot, true)
                                         : mantleDensity;
                const double capDensity =
                    capThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                             stateInOut, lookup, surfaceCapLayerIndex, currentCell, capSlot, true)
                                       : mantleDensity;

                const double totalThickness = lowerThickness + upperThickness + capThickness;
                const double mobileThickness = lowerThickness + upperThickness;
                mobileThicknesses[currentCell] = mobileThickness;

                const double mobileAiry = ((mantleDensity - lowerDensity) / mantleDensity) * lowerThickness +
                                          ((mantleDensity - upperDensity) / mantleDensity) * upperThickness;
                const double capAiry = ((mantleDensity - capDensity) / mantleDensity) * capThickness;
                airyElevations[currentCell] = mobileAiry + capAiry;

                if (totalThickness > 1.0) {
                    crustalDensities[currentCell] =
                        (lowerThickness * lowerDensity + upperThickness * upperDensity + capThickness * capDensity) /
                        totalThickness;
                }
                buoyancyContrasts[currentCell] =
                    mobileThickness > 1.0 ? std::clamp(mobileAiry / mobileThickness, 0.0, 0.5) : 0.0;

                const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[currentCell], 0.0);
                if (!(mobileThickness > 1000.0) || !(gravity > 0.0)) {
                    continue;
                }

                const double skinTemperature =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                const double mantleTemperature =
                    std::max(inputs.upperMantleTemperatureKelvin[currentCell], skinTemperature);
                const double lithosphereThickness = std::max(inputs.lithosphereThicknessMeters[currentCell], 1000.0);
                const double solidLithosphereBaseTemperature = computeSolidLithosphereBaseTemperatureKelvin(
                    lookup, skinTemperature, mantleTemperature, mantleDensity, gravity, lithosphereThickness);
                const double asthenosphereViscosity =
                    currentCell < inputs.asthenosphereViscosityPascalSeconds.size()
                        ? std::max(inputs.asthenosphereViscosityPascalSeconds[currentCell], 1.0e17)
                        : 1.0e19;

                const auto resolveLayerEquation =
                    [&](std::uint32_t layerIndex) noexcept -> const thermodynamics::MaterialEquationOfState* {
                    const std::uint8_t primaryKey = stateInOut.layerPrimarySpeciesKeys[layerIndex][currentCell];
                    if (primaryKey < maximumIndexedSpeciesKey && lookup.equations[primaryKey] != nullptr) {
                        return lookup.equations[primaryKey];
                    }
                    return (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                               ? lookup.equations[lookup.defaultMantleSpeciesKey]
                               : nullptr;
                };

                const double sliceThickness = totalThickness / static_cast<double>(quadratureSliceCount);
                double pressurePascals = 0.0;
                double integratedStrength = 0.0;
                double channelThickness = 0.0;
                double inverseViscosityIntegral = 0.0;

                for (std::uint32_t sliceIndex = 0U; sliceIndex < quadratureSliceCount; ++sliceIndex) {
                    const double depthMeters = (static_cast<double>(sliceIndex) + 0.5) * sliceThickness;
                    std::uint32_t sliceLayer = lowerCrustLayerIndex;
                    double sliceDensity = lowerDensity;
                    if (depthMeters < capThickness) {
                        sliceLayer = surfaceCapLayerIndex;
                        sliceDensity = capDensity;
                    } else if (depthMeters < capThickness + upperThickness) {
                        sliceLayer = upperCrustLayerIndex;
                        sliceDensity = upperDensity;
                    }
                    const double midpointPressure = pressurePascals + 0.5 * sliceDensity * gravity * sliceThickness;
                    pressurePascals += sliceDensity * gravity * sliceThickness;

                    const double depthFraction = std::clamp(depthMeters / lithosphereThickness, 0.0, 1.0);
                    const double localTemperature =
                        skinTemperature + depthFraction * (solidLithosphereBaseTemperature - skinTemperature);

                    const auto* equation = resolveLayerEquation(sliceLayer);
                    if (equation == nullptr) {
                        continue;
                    }
                    const double brittleStress =
                        equation->cohesionPascals + equation->internalFrictionCoefficient * midpointPressure;
                    const double creepViscosity = std::max(rheology::computeSolidCreepViscosityFromEquationOfState(
                                                               *equation, midpointPressure, localTemperature),
                                                           asthenosphereViscosity);
                    const double ductileStress = 2.0 * creepViscosity * referenceChannelStrainRatePerSecond;
                    integratedStrength += std::min(brittleStress, ductileStress) * sliceThickness;
                    if (ductileStress < brittleStress) {
                        channelThickness += sliceThickness;
                        inverseViscosityIntegral += sliceThickness / creepViscosity;
                    }
                }

                columnYieldStresses[currentCell] = std::max(1.0e6, integratedStrength / totalThickness);
                ductileChannelThicknesses[currentCell] = channelThickness;
                ductileInverseViscositySums[currentCell] = inverseViscosityIntegral;
            }
        });

    // Global area-weighted mean Airy elevation to evaluate each column's excess GPE height above planetary mean.
    const std::size_t cellChunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<double> chunkWeightedAiry(cellChunkCount, 0.0);
    std::vector<double> chunkAreas(cellChunkCount, 0.0);
    dispatchChannelChunks(cellCount, workQueue,
                          [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                              world::CompensatedSum localWeighted{};
                              world::CompensatedSum localArea{};
                              for (std::size_t index = begin; index < end; ++index) {
                                  world::accumulate(localWeighted, cellAreas[index] * airyElevations[index]);
                                  world::accumulate(localArea, cellAreas[index]);
                              }
                              chunkWeightedAiry[chunkIndex] = world::combined(localWeighted);
                              chunkAreas[chunkIndex] = world::combined(localArea);
                          });
    world::CompensatedSum weightedAirySum{};
    world::CompensatedSum totalAreaSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(weightedAirySum, chunkWeightedAiry[chunkIndex]);
        world::accumulate(totalAreaSum, chunkAreas[chunkIndex]);
    }
    const double totalArea = world::combined(totalAreaSum);
    const double meanAiryElevation = totalArea > 0.0 ? (world::combined(weightedAirySum) / totalArea) : 0.0;

    std::vector<double> currentOffsets(cellCount);
    dispatchChannelChunks(cellCount, workQueue,
                          [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                              for (std::size_t index = begin; index < end; ++index) {
                                  currentOffsets[index] = airyElevations[index] - meanAiryElevation;
                              }
                          });

    // Pass 2: Evaluate per-edge Poiseuille channel-flow conductance and Bingham yield height in parallel (Rey et al.
    // 2001).
    const std::size_t edgeChunkCount =
        std::max<std::size_t>(1U, (edgeCount + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<double> edgeConductances(edgeCount, 0.0);
    std::vector<double> edgeYieldHeights(edgeCount, 1.0e9);
    std::vector<std::uint8_t> chunkAnyPotentiallyActive(edgeChunkCount, 0U);
    dispatchChannelChunks(
        edgeCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint8_t localAnyActive = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double edgeChannelThickness =
                    0.5 * (ductileChannelThicknesses[first] + ductileChannelThicknesses[second]);
                const double edgeInverseViscositySum =
                    0.5 * (ductileInverseViscositySums[first] + ductileInverseViscositySums[second]);
                if (!(edgeChannelThickness > 100.0) || !(edgeInverseViscositySum > 0.0)) {
                    continue;
                }
                const double edgeViscosity = edgeChannelThickness / edgeInverseViscositySum;
                const double edgeDensity = 0.5 * (crustalDensities[first] + crustalDensities[second]);
                const double edgeGravity = 0.5 * (inputs.surfaceGravityMetersPerSecondSquared[first] +
                                                  inputs.surfaceGravityMetersPerSecondSquared[second]);
                const double edgeBuoyancy =
                    std::max(0.05, 0.5 * (buoyancyContrasts[first] + buoyancyContrasts[second]));
                const double centerArc =
                    edge.centerArcRadians > 0.0
                        ? edge.centerArcRadians
                        : std::acos(std::clamp(core::computeDotProduct(surfaceGrid.cellDirections[first],
                                                                       surfaceGrid.cellDirections[second]),
                                               -1.0, 1.0));
                if (!(centerArc > 0.0) || !(edge.edgeArcRadians > 0.0)) {
                    continue;
                }
                const double geometryRatio = edge.edgeArcRadians / centerArc;
                // Exact Bird (1991) / Clark & Royden (2000) Poiseuille lower-crustal channel conductance G_e [m^2].
                const double rawConductance = durationSeconds *
                                              ((edgeDensity * edgeGravity * edgeBuoyancy * edgeChannelThickness *
                                                edgeChannelThickness * edgeChannelThickness) /
                                               (poiseuilleChannelFactor * edgeViscosity)) *
                                              geometryRatio;
                // Bound dimensionless 1-step implicit conductance ratio G_e / min(A_i, A_j) <= 50 so over-thickened
                // hot orogens relax >= 98% toward Bingham yield equilibrium in one step without conditioning blowup
                // (G/A ~ 1e7) causing PCG residual flux spikes.
                const double maximumImplicitConductance =
                    50.0 * std::max(std::min(cellAreas[first], cellAreas[second]), 1.0);
                const double conductance = std::min(rawConductance, maximumImplicitConductance);
                if (!(conductance > 1.0)) {
                    continue;
                }

                const std::uint32_t higherCell = (currentOffsets[first] >= currentOffsets[second]) ? first : second;
                const double stressPerMeter = std::max(edgeDensity * edgeGravity, 1.0);
                const double baseYieldHeight =
                    (0.5 * (columnYieldStresses[first] + columnYieldStresses[second])) / stressPerMeter;
                // Literature physics (Bird 1991; Molnar & Lyon-Caen 1988; Clark & Royden 2000; Beaumont et al. 2001;
                // Rey, Vanderhaeghe & Teyssier 2001): lower-crustal Poiseuille conductance scales as
                // rho * g * beta * H_c^3 / (12 * eta), while an intact brittle upper-crustal lid confines lower-crustal
                // flow until column gravitational potential stress rho * g * h_Airy [Pa] exceeds integrated column
                // strength sigma_y [Pa].
                // DeRivean continuum confinement assumption: dimensionless stress-to-strength ratio
                // R = (rho * g * h_Airy) / sigma_y ramps lidConfinementFactor linearly from 1.0 (R <= 1.22, full
                // brittle-lid Bingham yield height retained) to 0.0 (R >= 1.72, unconfined Poiseuille plateau
                // spreading) across width 0.50. Rationale & limiting behavior: normal 35-45 km cratons (+1-4 km) and
                // cold 4 km mountain ridges (R ~ 0.60 << 1.22) retain 100% elevation without cliff chatter, whereas
                // over-thickened warm collisional orogens (~55-65 km, +6-8.5 km, R > 1.22) smoothly relax below ~9-10
                // km. Sensitivity: lowering the onset below 1.0 erodes 100 Myr cold 4 km ridge retention and craton
                // margins; raising it above 1.5 allows Seed 42 L=5/L=7 collisional peaks to exceed 10 km before channel
                // flow engages.
                const double columnGravitationalPotentialStress =
                    stressPerMeter * std::max(0.0, currentOffsets[higherCell]);
                const double higherYieldStress = std::max(columnYieldStresses[higherCell], 1.0e6);
                const double gravitationalStressToStrengthRatio =
                    columnGravitationalPotentialStress / higherYieldStress;
                const double lidConfinementFactor =
                    std::clamp(1.0 - (gravitationalStressToStrengthRatio - 1.22) / 0.50, 0.0, 1.0);
                const double yieldHeight = baseYieldHeight * lidConfinementFactor;

                edgeConductances[edgeIndex] = conductance;
                edgeYieldHeights[edgeIndex] = yieldHeight;
                if (std::abs(currentOffsets[first] - currentOffsets[second]) > yieldHeight) {
                    localAnyActive = 1U;
                }
            }
            chunkAnyPotentiallyActive[chunkIndex] = localAnyActive;
        });

    const bool anyPotentiallyActiveEdge =
        std::ranges::any_of(chunkAnyPotentiallyActive, [](std::uint8_t flag) noexcept {
            return flag != 0U;
        });
    if (!anyPotentiallyActiveEdge) {
        return summary;
    }

    const auto csrTopology = acquireChannelFlowCsrTopology(surfaceGrid);
    const auto& rowOffsets = csrTopology->rowOffsets;
    const auto& neighborCells = csrTopology->neighborCells;
    const auto& neighborEdgeIndices = csrTopology->neighborEdgeIndices;
    const std::size_t entryCount = neighborCells.size();

    const std::vector<double> initialOffsets = currentOffsets;
    std::vector<std::int8_t> activeSigns(edgeCount, 0);
    std::vector<std::int8_t> previousActiveSigns(edgeCount, 0);
    std::vector<std::int8_t> hierarchyBuiltActiveSigns(edgeCount, 0);
    std::vector<double> diagonalEntries(cellCount, 0.0);
    std::vector<double> neighborConductances(entryCount, 0.0);
    std::vector<double> rightHandSide(cellCount, 0.0);
    sphericalMultigrid::ScalarConjugateGradientWorkspace conjugateGradientWorkspace{};
    std::size_t hierarchyBuiltActiveCount = 0U;
    std::uint32_t lastLinearIterations = 0U;
    double lastSolvedTolerance = 1.0;

    for (std::uint32_t activeIteration = 0U; activeIteration < maximumChannelActiveSetIterations; ++activeIteration) {
        dispatchChannelChunks(edgeCount, workQueue,
                              [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
                                  for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                      std::int8_t nextSign = 0;
                                      if (edgeConductances[edgeIndex] > 0.0) {
                                          const auto& edge = surfaceGrid.edges[edgeIndex];
                                          const double difference = currentOffsets[edge.firstCellIndex] -
                                                                    currentOffsets[edge.secondCellIndex];
                                          if (std::abs(difference) > edgeYieldHeights[edgeIndex]) {
                                              nextSign = difference >= 0.0 ? 1 : -1;
                                          }
                                      }
                                      activeSigns[edgeIndex] = nextSign;
                                  }
                              });

        const auto signSummary = sphericalMultigrid::summarizeActiveSetSignTransition(
            activeSigns, previousActiveSigns, hierarchyBuiltActiveSigns, workQueue);
        const auto activeCount = static_cast<std::uint32_t>(signSummary.activeEdgeCount);
        const std::size_t previousDiffCount = signSummary.changedFromPreviousCount;
        const std::size_t hierarchyDiffCount = signSummary.changedFromHierarchyCount;

        summary.activeEdgeCount = activeCount;
        summary.activeSetIterationsCompleted = activeIteration + 1U;
        const bool activeSetConverged = (activeIteration > 0U && previousDiffCount == 0U);
        if (activeSetConverged && lastSolvedTolerance <= finalChannelLinearRelativeTolerance) {
            break;
        }
        if (activeCount == 0U) {
            currentOffsets = initialOffsets;
            break;
        }
        previousActiveSigns = activeSigns;

        dispatchChannelChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    const std::size_t rowBegin = rowOffsets[currentCell];
                    const std::size_t rowEnd = rowOffsets[currentCell + 1U];
                    double conductanceSum = 0.0;
                    double yieldOffsetSum = 0.0;
                    for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                        const std::uint32_t edgeIndex = neighborEdgeIndices[slot];
                        const std::int8_t sign = activeSigns[edgeIndex];
                        if (sign == 0) {
                            neighborConductances[slot] = 0.0;
                            continue;
                        }
                        const double conductance = edgeConductances[edgeIndex];
                        neighborConductances[slot] = conductance;
                        conductanceSum += conductance;
                        const auto& edge = surfaceGrid.edges[edgeIndex];
                        const double rowSign = (edge.firstCellIndex == currentCell) ? static_cast<double>(sign)
                                                                                    : -static_cast<double>(sign);
                        yieldOffsetSum += rowSign * conductance * edgeYieldHeights[edgeIndex];
                    }
                    diagonalEntries[currentCell] = std::max(cellAreas[currentCell] + conductanceSum, 1.0);
                    rightHandSide[currentCell] = cellAreas[currentCell] * initialOffsets[currentCell] + yieldOffsetSum;
                }
            });

        const sphericalMultigrid::ScalarMatrixView matrixView{
            .cellCount = cellCount,
            .columnCount = cellCount,
            .radialLayerCount = 1U,
            .hasCentralCore = false,
            .conductanceScale = 1.0,
            .diagonalEntries = diagonalEntries,
            .rowOffsets = rowOffsets,
            .neighborCells = neighborCells,
            .neighborConductances = neighborConductances,
        };
        const bool isFinalTightSolve =
            activeSetConverged || (activeIteration + 1U == maximumChannelActiveSetIterations);
        const double iterationTolerance =
            isFinalTightSolve ? finalChannelLinearRelativeTolerance : intermediateChannelLinearRelativeTolerance;
        const bool rebuildHierarchy = !conjugateGradientWorkspace.multigridHierarchy.has_value() ||
                                      lastLinearIterations >= 24U ||
                                      (5U * hierarchyDiffCount > std::max<std::size_t>(hierarchyBuiltActiveCount, 1U));
        if (rebuildHierarchy) {
            hierarchyBuiltActiveSigns = activeSigns;
            hierarchyBuiltActiveCount = activeCount;
        }
        lastLinearIterations = sphericalMultigrid::solveScalarMultigridConjugateGradient(
            matrixView, surfaceGrid.subdivisionLevel, rightHandSide, currentOffsets, iterationTolerance,
            maximumChannelLinearIterations, rebuildHierarchy, conjugateGradientWorkspace, workQueue);
        lastSolvedTolerance = iterationTolerance;
        if (activeSetConverged) {
            break;
        }
    }

    // Pass 3: Convert implicit Airy-height fluxes to donor-bounded conservative crustal volume fluxes in parallel.
    std::vector<double> signedEdgeCrustVolumes(edgeCount, 0.0);
    dispatchChannelChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const std::int8_t sign = activeSigns[edgeIndex];
                if (sign == 0) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const double directionSign = static_cast<double>(sign);
                const double excessHeight =
                    directionSign * (currentOffsets[edge.firstCellIndex] - currentOffsets[edge.secondCellIndex]) -
                    edgeYieldHeights[edgeIndex];
                if (!(excessHeight > 0.0)) {
                    continue;
                }
                const std::uint32_t donorCell = (sign > 0) ? edge.firstCellIndex : edge.secondCellIndex;
                const double donorBuoyancy = std::max(buoyancyContrasts[donorCell], 0.05);
                const double airyFluxVolume = edgeConductances[edgeIndex] * excessHeight;
                const double crustFluxVolume = airyFluxVolume / donorBuoyancy;
                if (crustFluxVolume > 0.0) {
                    signedEdgeCrustVolumes[edgeIndex] = directionSign * crustFluxVolume;
                }
            }
        });

    std::vector<double> donorScales(cellCount, 1.0);
    std::vector<double> donorOutflowFractions(cellCount, 0.0);
    std::vector<double> chunkTransportedVolumes(cellChunkCount, 0.0);
    dispatchChannelChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
            world::CompensatedSum localTransportedVolume{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                double requested = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[currentCell][slot]);
                    const double outwardVolume = edgeSign * signedEdgeCrustVolumes[edgeIndex];
                    if (outwardVolume > 0.0) {
                        requested += outwardVolume;
                    }
                }
                if (!(requested > 0.0)) {
                    continue;
                }
                const double availableVolume = mobileThicknesses[currentCell] * cellAreas[currentCell];
                const double maximumSafeOutflow = 0.85 * availableVolume;
                const double scale = (requested > maximumSafeOutflow) ? (maximumSafeOutflow / requested) : 1.0;
                donorScales[currentCell] = scale;
                const double actualOutflow = scale * requested;
                donorOutflowFractions[currentCell] =
                    availableVolume > 0.0 ? std::clamp(actualOutflow / availableVolume, 0.0, 0.85) : 0.0;
                world::accumulate(localTransportedVolume, actualOutflow);
            }
            chunkTransportedVolumes[chunkIndex] = world::combined(localTransportedVolume);
        });
    world::CompensatedSum totalTransportedVolume{};
    for (double value : chunkTransportedVolumes) {
        world::accumulate(totalTransportedVolume, value);
    }

    summary.transportedCrustVolumeCubicMeters = world::combined(totalTransportedVolume);
    if (!(summary.transportedCrustVolumeCubicMeters > 0.0)) {
        return summary;
    }

    // Pack canonical incoming channel-flow stencils for lock-free deterministic parallel multi-species gather.
    std::vector<std::uint8_t> incomingCounts(cellCount, 0U);
    std::vector<IncomingChannelFlux> incomingFluxes(static_cast<std::size_t>(cellCount) *
                                                    maximumChannelNeighborsPerCell);
    dispatchChannelChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                const std::size_t baseSlot = cellIndex * maximumChannelNeighborsPerCell;
                std::uint8_t count = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[currentCell][slot]);
                    const double outwardVolume = edgeSign * signedEdgeCrustVolumes[edgeIndex];
                    if (!(outwardVolume < 0.0)) {
                        continue;
                    }
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t donorCell =
                        (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex;
                    const double incomingVolume = donorScales[donorCell] * (-outwardVolume);
                    if (incomingVolume > 0.0 && count < maximumChannelNeighborsPerCell) {
                        incomingFluxes[baseSlot + count] = IncomingChannelFlux{
                            .donorCellIndex = donorCell,
                            .crustVolumeCubicMeters = incomingVolume,
                        };
                        ++count;
                    }
                }
                incomingCounts[currentCell] = count;
            }
        });

    for (std::uint32_t layerIndex : {lowerCrustLayerIndex, upperCrustLayerIndex}) {
        const bool layerHasMatter =
            std::ranges::any_of(stateInOut.layerThicknessMeters[layerIndex], [](float thickness) noexcept {
                return thickness > 0.0F;
            });
        if (!layerHasMatter) {
            continue;
        }
        applyConservativeChannelLayerTransfer(cellCount, layerIndex, inverseCellAreas, donorOutflowFractions,
                                              incomingCounts, incomingFluxes, mobileThicknesses, stateInOut, workQueue);
    }

    return summary;
}

} // namespace derivean::simulation::crustalSurface
