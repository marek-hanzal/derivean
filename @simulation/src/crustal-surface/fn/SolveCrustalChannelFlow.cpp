// Cohesive implicit backward-Euler ductile lower-crustal channel-flow solver (~1253 lines): strictly lower-crustal EOS
// continuous fractional brittle-ductile slice quadrature gated on homologous temperature T_base > 0.55 * T_solidus,
// exact Bingham Poiseuille slot yield threshold Delta_h_y = 2 * L * tau_y / (rho * g * b) (Derksen 2013 App. A.1),
// cached sorted Voronoi CSR topology, strictly local damped active-set SPD M-matrix solved via reusable spherical
// geometric multigrid PCG with strict post-solve KKT sign/yield, donor-clamp, and Airy-monotonicity verification
// (adaptive up to 32 substeps with local monotone flux damping and zero silent imperfect commits), and conservative
// multi-species parallel gather with exact 1T == NT determinism (Bird 1991; Clark & Royden 2000; Rey et al. 2001).
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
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
constexpr std::uint32_t quadratureSliceCount = 12U;
constexpr double referenceChannelStrainRatePerSecond = 1.0e-15;
constexpr double poiseuilleChannelFactor = 12.0;
constexpr double ductileChannelActivationSolidusFraction = 0.55;
constexpr std::uint32_t maximumChannelActiveSetIterations = 36U;
constexpr std::uint32_t maximumChannelLinearIterations = 64U;
constexpr std::uint32_t maximumChannelAdaptiveSubsteps = 32U;
constexpr double intermediateChannelLinearRelativeTolerance = 1.0e-4;
constexpr double finalChannelLinearRelativeTolerance = 1.0e-6;
constexpr double channelDonorScaleSubstepThreshold = 0.90;
constexpr double channelAiryOvershootToleranceMeters = 50.0;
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

struct ChannelLayerTransferConservationError {
    double totalVolumeRelativeError = 0.0;
    double maximumSpeciesVolumeRelativeError = 0.0;
};

[[nodiscard]] ChannelLayerTransferConservationError applyConservativeChannelLayerTransfer(
    std::uint32_t cellCount, std::uint32_t layerIndex, std::span<const double> cellAreas,
    std::span<const double> inverseCellAreas, std::span<const double> donorOutflowFractions,
    std::span<const std::uint8_t> incomingCounts, std::span<const IncomingChannelFlux> incomingFluxes,
    std::span<const double> donorMobileThicknesses, CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    StratigraphyLayerSnapshot snapshot{};
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, snapshot, workQueue);

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<StratigraphyChunkInventory> chunkInventories(chunkCount);
    std::vector<double> chunkBeforeTotalVolumes(chunkCount, 0.0);
    std::vector<double> chunkAfterTotalVolumes(chunkCount, 0.0);
    std::vector<std::array<double, maximumIndexedSpeciesKey>> chunkBeforeSpeciesVolumes(chunkCount);
    std::vector<std::array<double, maximumIndexedSpeciesKey>> chunkAfterSpeciesVolumes(chunkCount);

    dispatchChannelChunks(cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) {
        auto& localChunk = chunkInventories[chunkIndex];
        std::array<double, maximumIndexedSpeciesKey> priorSpeciesThicknessByKey{};
        std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};
        world::CompensatedSum localBeforeTotalVolume{};
        world::CompensatedSum localAfterTotalVolume{};
        std::array<world::CompensatedSum, maximumIndexedSpeciesKey> localBeforeSpeciesVolumes{};
        std::array<world::CompensatedSum, maximumIndexedSpeciesKey> localAfterSpeciesVolumes{};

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

            const double cellArea = cellAreas[currentCell];
            const double priorCellThickness =
                std::max(static_cast<double>(snapshot.priorThicknessMeters[currentCell]), 0.0);
            if (priorCellThickness > 0.0 && cellArea > 0.0) {
                std::uint32_t priorMask = 0U;
                accumulateSnapshotLayerSpecies(snapshot, currentCell, priorCellThickness, priorCellThickness,
                                               priorSpeciesThicknessByKey, priorMask);
                while (priorMask != 0U) {
                    const auto key = static_cast<std::uint8_t>(std::countr_zero(priorMask));
                    priorMask &= priorMask - 1U;
                    const double speciesVolume = priorSpeciesThicknessByKey[key] * cellArea;
                    world::accumulate(localBeforeSpeciesVolumes[key], speciesVolume);
                    world::accumulate(localBeforeTotalVolume, speciesVolume);
                }
            }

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

            if (activeMask != 0U && cellArea > 0.0) {
                std::uint32_t auditMask = activeMask;
                while (auditMask != 0U) {
                    const auto key = static_cast<std::uint8_t>(std::countr_zero(auditMask));
                    auditMask &= auditMask - 1U;
                    const double speciesVolume = speciesThicknessByKey[key] * cellArea;
                    world::accumulate(localAfterSpeciesVolumes[key], speciesVolume);
                    world::accumulate(localAfterTotalVolume, speciesVolume);
                }
            }

            commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey, activeMask,
                                           localChunk);
        }

        chunkBeforeTotalVolumes[chunkIndex] = world::combined(localBeforeTotalVolume);
        chunkAfterTotalVolumes[chunkIndex] = world::combined(localAfterTotalVolume);
        for (std::size_t key = 0U; key < maximumIndexedSpeciesKey; ++key) {
            chunkBeforeSpeciesVolumes[chunkIndex][key] = world::combined(localBeforeSpeciesVolumes[key]);
            chunkAfterSpeciesVolumes[chunkIndex][key] = world::combined(localAfterSpeciesVolumes[key]);
        }
    });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], chunkInventories,
                                         workQueue);

    world::CompensatedSum totalBeforeSum{};
    world::CompensatedSum totalAfterSum{};
    std::array<world::CompensatedSum, maximumIndexedSpeciesKey> beforeSpeciesSums{};
    std::array<world::CompensatedSum, maximumIndexedSpeciesKey> afterSpeciesSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalBeforeSum, chunkBeforeTotalVolumes[chunkIndex]);
        world::accumulate(totalAfterSum, chunkAfterTotalVolumes[chunkIndex]);
        for (std::size_t key = 0U; key < maximumIndexedSpeciesKey; ++key) {
            world::accumulate(beforeSpeciesSums[key], chunkBeforeSpeciesVolumes[chunkIndex][key]);
            world::accumulate(afterSpeciesSums[key], chunkAfterSpeciesVolumes[chunkIndex][key]);
        }
    }
    const double totalBefore = world::combined(totalBeforeSum);
    const double totalAfter = world::combined(totalAfterSum);
    ChannelLayerTransferConservationError conservationError{};
    if (totalBefore > 0.0) {
        conservationError.totalVolumeRelativeError = std::abs(totalAfter - totalBefore) / totalBefore;
    }
    for (std::size_t key = 1U; key < maximumIndexedSpeciesKey; ++key) {
        const double speciesBefore = world::combined(beforeSpeciesSums[key]);
        const double speciesAfter = world::combined(afterSpeciesSums[key]);
        if (speciesBefore > 0.0) {
            conservationError.maximumSpeciesVolumeRelativeError =
                std::max(conservationError.maximumSpeciesVolumeRelativeError,
                         std::abs(speciesAfter - speciesBefore) / speciesBefore);
        } else if (speciesAfter > 0.0) {
            conservationError.maximumSpeciesVolumeRelativeError = 1.0;
        }
    }
    return conservationError;
}

// Evaluates the strictly convex Bingham Poiseuille variational objective E(h) = 0.5 * sum A_i (h_i - h_i^0)^2 +
// 0.5 * sum G_e max(0, |h_i - h_j| - Y_e)^2 deterministically across threads (strictly local to active cells/edges).
[[nodiscard]] double evaluateChannelVariationalEnergy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const double> cellAreas,
    std::span<const double> initialOffsets, std::span<const double> edgeConductances,
    std::span<const double> edgeYieldHeights, std::span<const double> candidateOffsets, core::WorkQueue* workQueue) {
    const std::size_t cellCount = cellAreas.size();
    const std::size_t edgeCount = edgeConductances.size();
    const std::size_t cellChunkCount =
        std::max<std::size_t>(1U, (cellCount + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    const std::size_t edgeChunkCount =
        std::max<std::size_t>(1U, (edgeCount + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<double> cellChunkEnergies(cellChunkCount, 0.0);
    std::vector<double> edgeChunkEnergies(edgeChunkCount, 0.0);

    dispatchChannelChunks(cellCount, workQueue,
                          [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                              world::CompensatedSum localSum{};
                              for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                                  const double delta = candidateOffsets[cellIndex] - initialOffsets[cellIndex];
                                  if (delta != 0.0) {
                                      world::accumulate(localSum, 0.5 * cellAreas[cellIndex] * delta * delta);
                                  }
                              }
                              cellChunkEnergies[chunkIndex] = world::combined(localSum);
                          });
    dispatchChannelChunks(
        edgeCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            world::CompensatedSum localSum{};
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double conductance = edgeConductances[edgeIndex];
                if (!(conductance > 0.0)) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const double excess =
                    std::abs(candidateOffsets[edge.firstCellIndex] - candidateOffsets[edge.secondCellIndex]) -
                    edgeYieldHeights[edgeIndex];
                if (excess > 0.0) {
                    world::accumulate(localSum, 0.5 * conductance * excess * excess);
                }
            }
            edgeChunkEnergies[chunkIndex] = world::combined(localSum);
        });

    world::CompensatedSum totalEnergy{};
    for (double chunkEnergy : cellChunkEnergies) {
        world::accumulate(totalEnergy, chunkEnergy);
    }
    for (double chunkEnergy : edgeChunkEnergies) {
        world::accumulate(totalEnergy, chunkEnergy);
    }
    return world::combined(totalEnergy);
}

struct LowerCrustDepthSample {
    double thermalMarginKelvin = 0.0;
    double logDuctileMargin = 0.0;
    double creepViscosityPascalSeconds = 1.0e19;
};

void clipLinearPositiveSubinterval(double valueAtStart, double valueAtEnd, double& startFractionInOut,
                                   double& endFractionInOut) noexcept {
    if (startFractionInOut >= endFractionInOut) {
        return;
    }
    if (valueAtStart < 0.0 && valueAtEnd < 0.0) {
        startFractionInOut = 1.0;
        endFractionInOut = 0.0;
        return;
    }
    if (valueAtStart < 0.0 && valueAtEnd >= 0.0) {
        const double span = valueAtEnd - valueAtStart;
        const double root = (span > 0.0) ? (-valueAtStart / span) : 1.0;
        startFractionInOut = std::max(startFractionInOut, std::clamp(root, 0.0, 1.0));
    } else if (valueAtStart >= 0.0 && valueAtEnd < 0.0) {
        const double span = valueAtStart - valueAtEnd;
        const double root = (span > 0.0) ? (valueAtStart / span) : 0.0;
        endFractionInOut = std::min(endFractionInOut, std::clamp(root, 0.0, 1.0));
    }
}

struct SingleChannelSubstepResult {
    bool hasPotentiallyActiveEdge = false;
    bool qualityAccepted = true;
    bool donorClamped = false;
    bool airyOvershoot = false;
    std::uint32_t activeEdgeCount = 0U;
    std::uint32_t activeSetIterationsCompleted = 0U;
    std::uint32_t signViolationCount = 0U;
    double transportedCrustVolumeCubicMeters = 0.0;
    double totalVolumeConservationRelativeError = 0.0;
    double maximumSpeciesVolumeConservationRelativeError = 0.0;
};

[[nodiscard]] SingleChannelSubstepResult solveChannelFlowSingleSubstep(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double substepDurationSeconds, std::uint32_t totalSubstepCount,
    bool allowLocalFluxDamping, CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    SingleChannelSubstepResult substepResult{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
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
                // Strictly confine ductile channel flow to hot lowerCrustLayerIndex; brittle upperCrustLayerIndex
                // never enters Poiseuille channel transport.
                mobileThicknesses[currentCell] = lowerThickness;

                const double mobileAiry = ((mantleDensity - lowerDensity) / mantleDensity) * lowerThickness +
                                          ((mantleDensity - upperDensity) / mantleDensity) * upperThickness;
                const double capAiry = ((mantleDensity - capDensity) / mantleDensity) * capThickness;
                airyElevations[currentCell] = mobileAiry + capAiry;

                if (lowerThickness > 0.0) {
                    crustalDensities[currentCell] = lowerDensity;
                }
                if (lowerThickness > 1.0) {
                    buoyancyContrasts[currentCell] =
                        std::clamp((mantleDensity - lowerDensity) / mantleDensity, 0.0, 0.5);
                }

                const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[currentCell], 0.0);
                if (!(lowerThickness > 1000.0) || !(gravity > 0.0)) {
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

                const std::uint8_t lowerPrimaryKey =
                    stateInOut.layerPrimarySpeciesKeys[lowerCrustLayerIndex][currentCell];
                const thermodynamics::MaterialEquationOfState* lowerEquation =
                    (lowerPrimaryKey < maximumIndexedSpeciesKey && lookup.equations[lowerPrimaryKey] != nullptr)
                        ? lookup.equations[lowerPrimaryKey]
                        : ((lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                               ? lookup.equations[lookup.defaultMantleSpeciesKey]
                               : nullptr);
                if (lowerEquation == nullptr) {
                    continue;
                }

                const double overburdenDepthMeters = capThickness + upperThickness;
                const double overburdenPressurePascals =
                    (capThickness * capDensity + upperThickness * upperDensity) * gravity;
                const double lowerCrustBasePressurePascals =
                    overburdenPressurePascals + lowerThickness * lowerDensity * gravity;
                const double lowerCrustBaseDepthFraction = std::clamp(totalThickness / lithosphereThickness, 0.0, 1.0);
                const double lowerCrustBaseTemperatureKelvin =
                    skinTemperature + lowerCrustBaseDepthFraction * (solidLithosphereBaseTemperature - skinTemperature);
                const double lowerCrustBaseSolidusKelvin =
                    thermodynamics::solidusTemperatureKelvin(*lowerEquation, lowerCrustBasePressurePascals);
                if (!(lowerCrustBaseTemperatureKelvin >
                      ductileChannelActivationSolidusFraction * lowerCrustBaseSolidusKelvin)) {
                    continue;
                }

                const double sliceThickness = lowerThickness / static_cast<double>(quadratureSliceCount);
                const auto evaluateDepthSample = [&](double depthMeters) noexcept {
                    const double depthBelowTop = std::clamp(depthMeters - overburdenDepthMeters, 0.0, lowerThickness);
                    const double localPressure = overburdenPressurePascals + lowerDensity * gravity * depthBelowTop;
                    const double depthFraction = std::clamp(depthMeters / lithosphereThickness, 0.0, 1.0);
                    const double localTemperature =
                        skinTemperature + depthFraction * (solidLithosphereBaseTemperature - skinTemperature);
                    const double localSolidus = thermodynamics::solidusTemperatureKelvin(*lowerEquation, localPressure);
                    const double brittleStress = std::max(
                        lowerEquation->cohesionPascals + lowerEquation->internalFrictionCoefficient * localPressure,
                        1.0);
                    const double creepViscosity = std::max(rheology::computeSolidCreepViscosityFromEquationOfState(
                                                               *lowerEquation, localPressure, localTemperature),
                                                           asthenosphereViscosity);
                    const double ductileStress =
                        std::max(2.0 * creepViscosity * referenceChannelStrainRatePerSecond, 1.0);
                    return LowerCrustDepthSample{
                        .thermalMarginKelvin =
                            localTemperature - (ductileChannelActivationSolidusFraction * localSolidus),
                        .logDuctileMargin = std::log(brittleStress) - std::log(ductileStress),
                        .creepViscosityPascalSeconds = creepViscosity,
                    };
                };

                double channelThickness = 0.0;
                double inverseViscosityIntegral = 0.0;
                LowerCrustDepthSample startSample = evaluateDepthSample(overburdenDepthMeters);

                for (std::uint32_t sliceIndex = 0U; sliceIndex < quadratureSliceCount; ++sliceIndex) {
                    const double sliceStartDepth =
                        overburdenDepthMeters + static_cast<double>(sliceIndex) * sliceThickness;
                    const double sliceEndDepth = (sliceIndex + 1U == quadratureSliceCount)
                                                     ? (overburdenDepthMeters + lowerThickness)
                                                     : (sliceStartDepth + sliceThickness);
                    const LowerCrustDepthSample endSample = evaluateDepthSample(sliceEndDepth);
                    double activeStartFraction = 0.0;
                    double activeEndFraction = 1.0;
                    clipLinearPositiveSubinterval(startSample.thermalMarginKelvin, endSample.thermalMarginKelvin,
                                                  activeStartFraction, activeEndFraction);
                    clipLinearPositiveSubinterval(startSample.logDuctileMargin, endSample.logDuctileMargin,
                                                  activeStartFraction, activeEndFraction);
                    if (activeEndFraction > activeStartFraction) {
                        const double sliceSpan = sliceEndDepth - sliceStartDepth;
                        const double activeThickness = (activeEndFraction - activeStartFraction) * sliceSpan;
                        const double activeMidDepth =
                            sliceStartDepth + (0.5 * (activeStartFraction + activeEndFraction) * sliceSpan);
                        const LowerCrustDepthSample midSample = evaluateDepthSample(activeMidDepth);
                        channelThickness += activeThickness;
                        inverseViscosityIntegral += activeThickness / midSample.creepViscosityPascalSeconds;
                    }
                    startSample = endSample;
                }

                ductileChannelThicknesses[currentCell] = channelThickness;
                ductileInverseViscositySums[currentCell] = inverseViscosityIntegral;
            }
        });

    // Strictly local Airy elevation field (zero global meanAiryElevation subtraction or non-local height reference).
    const std::size_t cellChunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<double> currentOffsets = airyElevations;

    // Pass 2: Evaluate strictly local per-edge Poiseuille lower-crustal channel conductance and Bingham yield height
    // in parallel (Bird 1991; Clark & Royden 2000; Rey et al. 2001).
    const std::size_t edgeChunkCount =
        std::max<std::size_t>(1U, (edgeCount + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<double> edgeConductances(edgeCount, 0.0);
    std::vector<double> edgeBuoyancies(edgeCount, 0.05);
    std::vector<double> edgeYieldHeights(edgeCount, 1.0e9);
    std::vector<std::uint8_t> chunkAnyPotentiallyActive(edgeChunkCount, 0U);
    const double substepConductanceRatioCeiling =
        50.0 / static_cast<double>(std::max<std::uint32_t>(totalSubstepCount, 1U));
    dispatchChannelChunks(
        edgeCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint8_t localAnyActive = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double firstChannelThickness = ductileChannelThicknesses[first];
                const double secondChannelThickness = ductileChannelThicknesses[second];
                const double edgeChannelThickness = 0.5 * (firstChannelThickness + secondChannelThickness);
                const double edgeInverseViscositySum =
                    0.5 * (ductileInverseViscositySums[first] + ductileInverseViscositySums[second]);
                if (!(edgeChannelThickness > 1.0) || !(edgeInverseViscositySum > 0.0)) {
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
                const double rawConductance = substepDurationSeconds *
                                              ((edgeDensity * edgeGravity * edgeBuoyancy * edgeChannelThickness *
                                                edgeChannelThickness * edgeChannelThickness) /
                                               (poiseuilleChannelFactor * edgeViscosity)) *
                                              geometryRatio;
                const double maximumImplicitConductance =
                    substepConductanceRatioCeiling * std::max(std::min(cellAreas[first], cellAreas[second]), 1.0);
                const double conductance = std::min(rawConductance, maximumImplicitConductance);
                if (!(conductance > 1.0)) {
                    continue;
                }

                // Exact Bingham Poiseuille slot yield threshold (Derksen 2013 Appendix A.1; Bird 1991):
                // wall shear stress tau_w = (b / 2) * |dp/dx| = (b / 2) * rho * g * |Delta h| / L reaches the active
                // ductile channel's harmonically consistent flow stress tau_y = 2 * eta_eff *
                // referenceChannelStrainRate at Delta h_y = 2 * L * tau_y / (rho * g * b).
                const double stressPerMeter = std::max(edgeDensity * edgeGravity, 1.0);
                const double centerDistanceMeters = planetRadiusMeters * centerArc;
                const double edgeChannelYieldStress = 2.0 * edgeViscosity * referenceChannelStrainRatePerSecond;
                const double yieldHeight = (2.0 * centerDistanceMeters * edgeChannelYieldStress) /
                                           std::max(stressPerMeter * edgeChannelThickness, 1.0);

                edgeConductances[edgeIndex] = conductance;
                edgeBuoyancies[edgeIndex] = edgeBuoyancy;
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
        return substepResult;
    }
    substepResult.hasPotentiallyActiveEdge = true;

    const auto csrTopology = acquireChannelFlowCsrTopology(surfaceGrid);
    const auto& rowOffsets = csrTopology->rowOffsets;
    const auto& neighborCells = csrTopology->neighborCells;
    const auto& neighborEdgeIndices = csrTopology->neighborEdgeIndices;
    const std::size_t entryCount = neighborCells.size();

    const std::vector<double> initialOffsets = currentOffsets;
    std::vector<double> trialOffsets(cellCount, 0.0);
    std::vector<double> candidateOffsets(cellCount, 0.0);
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
    double currentVariationalEnergy = 0.0;
    bool hasVariationalEnergy = false;
    bool lastStepWasFullNewton = false;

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

        substepResult.activeEdgeCount = activeCount;
        substepResult.activeSetIterationsCompleted = activeIteration + 1U;
        const bool activeSetUnchanged = (activeIteration > 0U && previousDiffCount == 0U);
        if (activeSetUnchanged && lastStepWasFullNewton && lastSolvedTolerance <= finalChannelLinearRelativeTolerance) {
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
        const bool isFinalTightSolve = activeSetUnchanged || (activeIteration > 0U && !lastStepWasFullNewton) ||
                                       (activeIteration + 1U == maximumChannelActiveSetIterations);
        const double iterationTolerance =
            isFinalTightSolve ? finalChannelLinearRelativeTolerance : intermediateChannelLinearRelativeTolerance;
        const bool rebuildHierarchy = !conjugateGradientWorkspace.multigridHierarchy.has_value() ||
                                      lastLinearIterations >= 24U ||
                                      (5U * hierarchyDiffCount > std::max<std::size_t>(hierarchyBuiltActiveCount, 1U));
        if (rebuildHierarchy) {
            hierarchyBuiltActiveSigns = activeSigns;
            hierarchyBuiltActiveCount = activeCount;
        }
        trialOffsets = currentOffsets;
        lastLinearIterations = sphericalMultigrid::solveScalarMultigridConjugateGradient(
            matrixView, surfaceGrid.subdivisionLevel, rightHandSide, trialOffsets, iterationTolerance,
            maximumChannelLinearIterations, rebuildHierarchy, conjugateGradientWorkspace, workQueue);
        lastSolvedTolerance = iterationTolerance;

        const double trialEnergy = evaluateChannelVariationalEnergy(
            surfaceGrid, cellAreas, initialOffsets, edgeConductances, edgeYieldHeights, trialOffsets, workQueue);
        if (!hasVariationalEnergy || trialEnergy <= currentVariationalEnergy * (1.0 + 1.0e-12)) {
            currentOffsets = trialOffsets;
            currentVariationalEnergy = trialEnergy;
            hasVariationalEnergy = true;
            lastStepWasFullNewton = true;
        } else {
            bool acceptedDamped = false;
            for (const double dampingFactor : {0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625}) {
                dispatchChannelChunks(cellCount, workQueue,
                                      [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                                          for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                                              candidateOffsets[cellIndex] =
                                                  currentOffsets[cellIndex] +
                                                  dampingFactor * (trialOffsets[cellIndex] - currentOffsets[cellIndex]);
                                          }
                                      });
                const double candidateEnergy =
                    evaluateChannelVariationalEnergy(surfaceGrid, cellAreas, initialOffsets, edgeConductances,
                                                     edgeYieldHeights, candidateOffsets, workQueue);
                if (candidateEnergy <= currentVariationalEnergy) {
                    currentOffsets = candidateOffsets;
                    currentVariationalEnergy = candidateEnergy;
                    acceptedDamped = true;
                    lastStepWasFullNewton = false;
                    break;
                }
            }
            if (!acceptedDamped) {
                lastStepWasFullNewton = true;
                break;
            }
        }
    }

    // Post-solve KKT sign and Bingham yield consistency audit on all conductive edges.
    std::vector<std::uint32_t> chunkSignViolations(edgeChunkCount, 0U);
    dispatchChannelChunks(
        edgeCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint32_t localViolations = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                if (!(edgeConductances[edgeIndex] > 0.0)) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const double difference = currentOffsets[edge.firstCellIndex] - currentOffsets[edge.secondCellIndex];
                const double yieldHeight = edgeYieldHeights[edgeIndex];
                const double tolerance = 1.0e-2 * std::max(yieldHeight, 1.0);
                const std::int8_t sign = activeSigns[edgeIndex];
                const bool violated = (sign > 0 && difference < yieldHeight - tolerance) ||
                                      (sign < 0 && difference > -yieldHeight + tolerance) ||
                                      (sign == 0 && std::abs(difference) > yieldHeight + tolerance);
                if (violated) {
                    ++localViolations;
                }
            }
            chunkSignViolations[chunkIndex] = localViolations;
        });
    std::uint32_t totalSignViolations = 0U;
    for (std::uint32_t chunkCount : chunkSignViolations) {
        totalSignViolations += chunkCount;
    }
    substepResult.signViolationCount = totalSignViolations;

    // Pass 3: Convert implicit Airy-height fluxes to exact Bird (1991) Poiseuille crustal volume fluxes in parallel.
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
                const double airyFluxVolume = edgeConductances[edgeIndex] * excessHeight;
                const double crustFluxVolume = airyFluxVolume / std::max(edgeBuoyancies[edgeIndex], 0.05);
                if (crustFluxVolume > 0.0) {
                    signedEdgeCrustVolumes[edgeIndex] = directionSign * crustFluxVolume;
                }
            }
        });

    std::vector<double> donorScales(cellCount, 1.0);
    std::vector<double> donorOutflowFractions(cellCount, 0.0);
    std::vector<double> donorActualOutflowVolumes(cellCount, 0.0);
    std::vector<double> chunkTransportedVolumes(cellChunkCount, 0.0);
    std::vector<double> chunkMinimumDonorScales(cellChunkCount, 1.0);
    std::vector<std::uint8_t> incomingCounts(cellCount, 0U);
    std::vector<IncomingChannelFlux> incomingFluxes(static_cast<std::size_t>(cellCount) *
                                                    maximumChannelNeighborsPerCell);
    std::vector<std::uint8_t> chunkAnyAiryOvershoot(cellChunkCount, 0U);

    const auto evaluateFluxQuality = [&](double fluxScale) noexcept {
        dispatchChannelChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                world::CompensatedSum localTransportedVolume{};
                double localMinimumDonorScale = 1.0;
                for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                    double requested = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                        const double edgeSign =
                            static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[currentCell][slot]);
                        const double outwardVolume = fluxScale * edgeSign * signedEdgeCrustVolumes[edgeIndex];
                        if (outwardVolume > 0.0) {
                            requested += outwardVolume;
                        }
                    }
                    if (!(requested > 0.0)) {
                        donorScales[currentCell] = 1.0;
                        donorOutflowFractions[currentCell] = 0.0;
                        donorActualOutflowVolumes[currentCell] = 0.0;
                        continue;
                    }
                    const double availableVolume = mobileThicknesses[currentCell] * cellAreas[currentCell];
                    const double maximumSafeOutflow = 0.85 * availableVolume;
                    const double scale = (requested > maximumSafeOutflow) ? (maximumSafeOutflow / requested) : 1.0;
                    donorScales[currentCell] = scale;
                    localMinimumDonorScale = std::min(localMinimumDonorScale, scale);
                    const double actualOutflow = scale * requested;
                    donorActualOutflowVolumes[currentCell] = actualOutflow;
                    donorOutflowFractions[currentCell] =
                        availableVolume > 0.0 ? std::clamp(actualOutflow / availableVolume, 0.0, 0.85) : 0.0;
                    world::accumulate(localTransportedVolume, actualOutflow);
                }
                chunkTransportedVolumes[chunkIndex] = world::combined(localTransportedVolume);
                chunkMinimumDonorScales[chunkIndex] = localMinimumDonorScale;
            });
        world::CompensatedSum totalTransportedVolume{};
        double minimumDonorScale = 1.0;
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            world::accumulate(totalTransportedVolume, chunkTransportedVolumes[chunkIndex]);
            minimumDonorScale = std::min(minimumDonorScale, chunkMinimumDonorScales[chunkIndex]);
        }

        const double transportedVolume = world::combined(totalTransportedVolume);
        substepResult.transportedCrustVolumeCubicMeters = transportedVolume;
        if (!(transportedVolume > 0.0)) {
            substepResult.donorClamped = false;
            substepResult.airyOvershoot = false;
            substepResult.qualityAccepted = (totalSignViolations == 0U);
            return;
        }

        // Pack canonical incoming channel-flow stencils and verify discrete Airy-elevation maximum principle locally.
        dispatchChannelChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                std::uint8_t localOvershoot = 0U;
                for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                    const std::size_t baseSlot = cellIndex * maximumChannelNeighborsPerCell;
                    std::uint8_t count = 0U;
                    const double receiverMantleDensity =
                        std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
                    double incomingAiryElevationDeltaMeters = 0.0;
                    double maximumLocalInitialAiry = airyElevations[currentCell];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                        const double edgeSign =
                            static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[currentCell][slot]);
                        const double outwardVolume = fluxScale * edgeSign * signedEdgeCrustVolumes[edgeIndex];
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
                            const double donorBuoyancyContrast =
                                (receiverMantleDensity - crustalDensities[donorCell]) / receiverMantleDensity;
                            incomingAiryElevationDeltaMeters +=
                                (incomingVolume * inverseCellAreas[currentCell]) * donorBuoyancyContrast;
                            maximumLocalInitialAiry = std::max(maximumLocalInitialAiry, airyElevations[donorCell]);
                            ++count;
                        }
                    }
                    incomingCounts[currentCell] = count;
                    if (count > 0U) {
                        const double outgoingAiryElevationDeltaMeters =
                            (mobileThicknesses[currentCell] > 0.0)
                                ? (donorOutflowFractions[currentCell] * mobileThicknesses[currentCell] *
                                   ((receiverMantleDensity - crustalDensities[currentCell]) / receiverMantleDensity))
                                : 0.0;
                        const double predictedAiry = airyElevations[currentCell] + incomingAiryElevationDeltaMeters -
                                                     outgoingAiryElevationDeltaMeters;
                        if (predictedAiry > maximumLocalInitialAiry + channelAiryOvershootToleranceMeters) {
                            localOvershoot = 1U;
                        }
                    }
                }
                chunkAnyAiryOvershoot[chunkIndex] = localOvershoot;
            });
        const bool anyAiryOvershoot = std::ranges::any_of(chunkAnyAiryOvershoot, [](std::uint8_t flag) noexcept {
            return flag != 0U;
        });
        substepResult.donorClamped = (minimumDonorScale < channelDonorScaleSubstepThreshold);
        substepResult.airyOvershoot = anyAiryOvershoot;
        substepResult.qualityAccepted =
            (totalSignViolations == 0U) && !substepResult.donorClamped && !substepResult.airyOvershoot;
    };

    evaluateFluxQuality(1.0);
    // On the finest adaptive substepping tier, apply up to 4 monotone flux halvings before rejecting an imperfect
    // substep; never silently commit fluxes that violate KKT sign consistency, donor clamping, or Airy monotonicity.
    if (!substepResult.qualityAccepted && allowLocalFluxDamping && totalSignViolations == 0U &&
        substepResult.transportedCrustVolumeCubicMeters > 0.0) {
        for (const double fluxDampingScale : {0.5, 0.25, 0.125, 0.0625}) {
            evaluateFluxQuality(fluxDampingScale);
            if (substepResult.qualityAccepted) {
                break;
            }
        }
    }
    if (!substepResult.qualityAccepted) {
        substepResult.transportedCrustVolumeCubicMeters = 0.0;
        return substepResult;
    }
    if (!(substepResult.transportedCrustVolumeCubicMeters > 0.0)) {
        return substepResult;
    }

    const bool lowerLayerHasMatter =
        std::ranges::any_of(stateInOut.layerThicknessMeters[lowerCrustLayerIndex], [](float thickness) noexcept {
            return thickness > 0.0F;
        });
    if (lowerLayerHasMatter) {
        const ChannelLayerTransferConservationError conservationError = applyConservativeChannelLayerTransfer(
            cellCount, lowerCrustLayerIndex, cellAreas, inverseCellAreas, donorOutflowFractions, incomingCounts,
            incomingFluxes, mobileThicknesses, stateInOut, workQueue);
        substepResult.totalVolumeConservationRelativeError = conservationError.totalVolumeRelativeError;
        substepResult.maximumSpeciesVolumeConservationRelativeError =
            conservationError.maximumSpeciesVolumeRelativeError;
        if (stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex].size() == cellCount &&
            std::ranges::any_of(stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex],
                                [](float waterPerArea) noexcept {
                                    return waterPerArea > 0.0F;
                                })) {
            const std::vector<float> priorLowerWater =
                stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex];
            dispatchChannelChunks(
                cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                    for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                        const double outflowFraction = std::clamp(donorOutflowFractions[currentCell], 0.0, 1.0);
                        const std::uint8_t count = incomingCounts[currentCell];
                        if (!(outflowFraction > 0.0) && count == 0U) {
                            continue;
                        }
                        const double retainedWaterPerArea =
                            (1.0 - outflowFraction) * std::max(static_cast<double>(priorLowerWater[currentCell]), 0.0);
                        double incomingWaterMass = 0.0;
                        const std::size_t baseSlot = cellIndex * maximumChannelNeighborsPerCell;
                        for (std::uint8_t slot = 0U; slot < count; ++slot) {
                            const auto& flux = incomingFluxes[baseSlot + slot];
                            const double donorVolume =
                                mobileThicknesses[flux.donorCellIndex] * cellAreas[flux.donorCellIndex];
                            const double donorWaterPerArea =
                                std::max(static_cast<double>(priorLowerWater[flux.donorCellIndex]), 0.0);
                            if (donorVolume > 0.0 && donorWaterPerArea > 0.0 && flux.crustVolumeCubicMeters > 0.0) {
                                const double donorWaterMass = donorWaterPerArea * cellAreas[flux.donorCellIndex];
                                incomingWaterMass +=
                                    (std::min(flux.crustVolumeCubicMeters / donorVolume, 1.0)) * donorWaterMass;
                            }
                        }
                        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex][currentCell] =
                            static_cast<float>(retainedWaterPerArea +
                                               (incomingWaterMass * inverseCellAreas[currentCell]));
                    }
                });
        }
        if (isCrustalProvenanceActive(stateInOut.provenanceState, cellCount)) {
            std::vector<double> donorOutflowMasses(cellCount, 0.0);
            std::vector<ProvenanceIncomingCellFlux> provenanceIncoming(static_cast<std::size_t>(cellCount) *
                                                                       maximumChannelNeighborsPerCell);
            dispatchChannelChunks(
                cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                    for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                        donorOutflowMasses[currentCell] =
                            donorActualOutflowVolumes[currentCell] * crustalDensities[currentCell];
                        const std::uint8_t count = incomingCounts[currentCell];
                        const std::size_t baseSlot = cellIndex * maximumChannelNeighborsPerCell;
                        for (std::uint8_t slot = 0U; slot < count; ++slot) {
                            const auto& flux = incomingFluxes[baseSlot + slot];
                            provenanceIncoming[baseSlot + slot] = ProvenanceIncomingCellFlux{
                                .donorCellIndex = flux.donorCellIndex,
                                .massKilograms = flux.crustVolumeCubicMeters * crustalDensities[flux.donorCellIndex],
                            };
                        }
                    }
                });
            transportProvenanceReservoirAlongApprovedFluxes(
                stateInOut.provenanceState, provenanceLowerCrustReservoirIndex, donorOutflowMasses, incomingCounts,
                provenanceIncoming, maximumChannelNeighborsPerCell, workQueue);
        }
    }
    return substepResult;
}

[[nodiscard]] bool runChannelSubstepSequence(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                             const SpeciesPropertyLookup& lookup,
                                             const StratigraphyEvolutionInputs& inputs, double durationSeconds,
                                             std::uint32_t substepCount, bool allowLocalFluxDamping,
                                             bool abortEarlyOnRejectedSubstep, CrustalSurfaceState& stateInOut,
                                             core::WorkQueue* workQueue, CrustalChannelFlowSummary& summaryOut) {
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
    world::CompensatedSum transportedVolumeSum{};
    double maximumVolumeConservationError = 0.0;
    double maximumSpeciesVolumeConservationError = 0.0;
    std::uint32_t maximumActiveEdgeCount = 0U;
    std::uint32_t totalActiveSetIterations = 0U;
    std::uint32_t totalKktSignViolations = 0U;
    std::uint32_t donorClampCount = 0U;
    std::uint32_t airyOvershootCount = 0U;
    std::uint32_t unconvergedCount = 0U;
    bool anyActiveSubstep = false;
    bool allSubstepsAccepted = true;

    for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
        const SingleChannelSubstepResult substepOutcome =
            solveChannelFlowSingleSubstep(surfaceGrid, lookup, inputs, substepDurationSeconds, substepCount,
                                          allowLocalFluxDamping, stateInOut, workQueue);
        anyActiveSubstep = anyActiveSubstep || substepOutcome.hasPotentiallyActiveEdge;
        maximumActiveEdgeCount = std::max(maximumActiveEdgeCount, substepOutcome.activeEdgeCount);
        totalActiveSetIterations += substepOutcome.activeSetIterationsCompleted;
        if (!substepOutcome.qualityAccepted) {
            ++unconvergedCount;
            totalKktSignViolations += substepOutcome.signViolationCount;
            if (substepOutcome.donorClamped) {
                ++donorClampCount;
            }
            if (substepOutcome.airyOvershoot) {
                ++airyOvershootCount;
            }
            if (abortEarlyOnRejectedSubstep) {
                allSubstepsAccepted = false;
                break;
            }
            continue;
        }
        maximumVolumeConservationError =
            std::max(maximumVolumeConservationError, substepOutcome.totalVolumeConservationRelativeError);
        maximumSpeciesVolumeConservationError = std::max(maximumSpeciesVolumeConservationError,
                                                         substepOutcome.maximumSpeciesVolumeConservationRelativeError);
        world::accumulate(transportedVolumeSum, substepOutcome.transportedCrustVolumeCubicMeters);
    }

    summaryOut.attemptedActiveStep = anyActiveSubstep;
    summaryOut.transportedCrustVolumeCubicMeters = world::combined(transportedVolumeSum);
    summaryOut.maximumVolumeConservationRelativeError = maximumVolumeConservationError;
    summaryOut.maximumSpeciesVolumeConservationRelativeError = maximumSpeciesVolumeConservationError;
    summaryOut.activeEdgeCount = maximumActiveEdgeCount;
    summaryOut.activeSetIterationsCompleted = totalActiveSetIterations;
    summaryOut.adaptiveSubstepsCompleted = substepCount;
    summaryOut.kktSignViolationCount = totalKktSignViolations;
    summaryOut.donorClampSubstepCount = donorClampCount;
    summaryOut.airyOvershootSubstepCount = airyOvershootCount;
    summaryOut.unconvergedSubstepCount = unconvergedCount;
    return allSubstepsAccepted;
}

} // namespace

CrustalChannelFlowSummary solveImplicitCrustalChannelFlow(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                          const SpeciesPropertyLookup& lookup,
                                                          const StratigraphyEvolutionInputs& inputs,
                                                          double durationSeconds, CrustalSurfaceState& stateInOut,
                                                          core::WorkQueue* workQueue,
                                                          std::uint32_t forcedFixedSubstepCount) {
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

    if (forcedFixedSubstepCount > 0U) {
        (void)runChannelSubstepSequence(surfaceGrid, lookup, inputs, durationSeconds, forcedFixedSubstepCount, false,
                                        false, stateInOut, workQueue, summary);
        return summary;
    }

    // Fast path: solve in a single backward-Euler interval without copying stateInOut unless KKT sign consistency,
    // donor clamping, or discrete Airy-elevation monotonicity requires adaptive substepping.
    const SingleChannelSubstepResult singleAttempt =
        solveChannelFlowSingleSubstep(surfaceGrid, lookup, inputs, durationSeconds, 1U, false, stateInOut, workQueue);
    if (!singleAttempt.hasPotentiallyActiveEdge || singleAttempt.qualityAccepted) {
        summary.attemptedActiveStep = singleAttempt.hasPotentiallyActiveEdge;
        summary.transportedCrustVolumeCubicMeters = singleAttempt.transportedCrustVolumeCubicMeters;
        summary.maximumVolumeConservationRelativeError = singleAttempt.totalVolumeConservationRelativeError;
        summary.maximumSpeciesVolumeConservationRelativeError =
            singleAttempt.maximumSpeciesVolumeConservationRelativeError;
        summary.activeEdgeCount = singleAttempt.activeEdgeCount;
        summary.activeSetIterationsCompleted = singleAttempt.activeSetIterationsCompleted;
        summary.adaptiveSubstepsCompleted = 1U;
        summary.kktSignViolationCount = singleAttempt.signViolationCount;
        summary.donorClampSubstepCount = singleAttempt.donorClamped ? 1U : 0U;
        summary.airyOvershootSubstepCount = singleAttempt.airyOvershoot ? 1U : 0U;
        summary.unconvergedSubstepCount = singleAttempt.qualityAccepted ? 0U : 1U;
        return summary;
    }

    // Save lower-crust state once and adaptively retry with 2, 4, 8, 16, or 32 monotone substeps from the saved state.
    const std::vector<float> initialLowerThickness = stateInOut.layerThicknessMeters[lowerCrustLayerIndex];
    const std::vector<std::uint8_t> initialLowerPrimary = stateInOut.layerPrimarySpeciesKeys[lowerCrustLayerIndex];
    const std::vector<std::uint8_t> initialLowerSecondary = stateInOut.layerSecondarySpeciesKeys[lowerCrustLayerIndex];
    const std::vector<std::uint8_t> initialLowerSecondaryFraction =
        stateInOut.layerSecondaryFractionBytes[lowerCrustLayerIndex];
    const StratigraphyLayerMultiSpeciesInventory initialLowerInventory =
        stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex];
    const bool restoreLowerBoundWaterOnRetry =
        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex].size() == cellCount;
    const std::vector<float> initialLowerBoundWater =
        restoreLowerBoundWaterOnRetry ? stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex]
                                      : std::vector<float>{};
    const bool restoreProvenanceOnRetry = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    const CrustalProvenanceState initialProvenanceState =
        restoreProvenanceOnRetry ? stateInOut.provenanceState : CrustalProvenanceState{};

    for (std::uint32_t substepCount = 2U; substepCount <= maximumChannelAdaptiveSubsteps; substepCount *= 2U) {
        if (substepCount > 2U) {
            stateInOut.layerThicknessMeters[lowerCrustLayerIndex] = initialLowerThickness;
            stateInOut.layerPrimarySpeciesKeys[lowerCrustLayerIndex] = initialLowerPrimary;
            stateInOut.layerSecondarySpeciesKeys[lowerCrustLayerIndex] = initialLowerSecondary;
            stateInOut.layerSecondaryFractionBytes[lowerCrustLayerIndex] = initialLowerSecondaryFraction;
            stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex] = initialLowerInventory;
            if (restoreLowerBoundWaterOnRetry) {
                stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex] = initialLowerBoundWater;
            }
            if (restoreProvenanceOnRetry) {
                stateInOut.provenanceState = initialProvenanceState;
            }
        }

        const bool isFinalAdaptiveAttempt = (substepCount >= maximumChannelAdaptiveSubsteps);
        const bool allSubstepsAccepted =
            runChannelSubstepSequence(surfaceGrid, lookup, inputs, durationSeconds, substepCount,
                                      isFinalAdaptiveAttempt, !isFinalAdaptiveAttempt, stateInOut, workQueue, summary);
        if (allSubstepsAccepted || isFinalAdaptiveAttempt) {
            summary.attemptedActiveStep = true;
            return summary;
        }
    }

    return summary;
}

} // namespace derivean::simulation::crustalSurface
