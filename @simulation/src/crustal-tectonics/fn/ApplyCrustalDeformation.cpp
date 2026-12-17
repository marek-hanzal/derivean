// Cohesive parallel surface-only crustal deformation driver (~356 lines): L2-resident surface-layer SoA state,
// unconditionally monotone implicit Bingham spreading when stiff, and deterministic 1T == NT column gather.
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"
#include "crustal-tectonics/fn/CrustalDeformationColumnGather.hpp"
#include "crustal-tectonics/fn/CrustalDeformationSurfaceTable.hpp"
#include "crustal-tectonics/fn/SolveImplicitCrustalSpreading.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::size_t crustalDeformationEdgeChunkSize = 1920U;

template <typename Callback>
void dispatchDeformationChunks(std::size_t chunkCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, callback);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
    }
}

} // namespace

std::expected<CrustalDeformationSummary, std::string> applyCrustalDeformation(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds, const LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation,
    PlanetaryMorphologyMemory* morphologyMemory, core::WorkQueue* workQueue) {
    if (!(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return CrustalDeformationSummary{};
    }

    const auto& grid = *fields.grid;
    const auto network = buildCrustalTransportNetwork(fields, states, upperMantleEdgeVelocitiesMetersPerSecond,
                                                      cellCreepingViscositiesPascalSeconds, stressField, configuration);
    if (!network.hasAnyDrivingFlux) {
        if (morphologyMemory != nullptr) {
            updateCrustalMorphologyMemory(*morphologyMemory, grid, stressField, {}, durationSeconds, configuration);
        }
        return CrustalDeformationSummary{};
    }

    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::vector<double> initialRadii = fields.surfaceRadiusMeters;
    std::vector<double> currentRadii = initialRadii;
    std::vector<double> nextRadii(columnCount, 0.0);
    std::vector<double> columnSurfaceAreas(columnCount, 1.0);
    std::vector<double> inverseSurfaceAreas(columnCount, 0.0);
    std::vector<double> minimumLocalVolumes(columnCount, 0.0);
    std::vector<double> currentVolumes(columnCount, 0.0);
    std::vector<double> nextVolumes(columnCount, 0.0);
    std::vector<double> initialSurfaceEnergies(columnCount, 0.0);
    std::vector<double> currentSurfaceEnergies(columnCount, 0.0);
    std::vector<double> nextSurfaceEnergies(columnCount, 0.0);
    std::vector<std::uint8_t> neighborCounts(columnCount, 0U);

    constexpr double minimumPhysicalCrustThicknessMeters = 1000.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const double innerRadius = fields.innerRadiusMeters[surfaceCell];
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double surfaceArea = std::max(world::radialFaceAreaSquareMeters(solidAngle, currentRadii[column]), 1.0);
        columnSurfaceAreas[column] = surfaceArea;
        inverseSurfaceAreas[column] = 1.0 / surfaceArea;
        const double initialVolume = fields.volumeCubicMeters[surfaceCell];
        currentVolumes[column] = initialVolume;
        const double physicalFloor = world::columnCellVolumeCubicMeters(
            solidAngle, innerRadius, innerRadius + minimumPhysicalCrustThicknessMeters);
        minimumLocalVolumes[column] = std::min(
            initialVolume, std::max(physicalFloor, defaultMinimumLocalCellVolumeRetentionFraction * initialVolume));
        const double initialEnergy = fields.internalEnergyJoules[surfaceCell];
        initialSurfaceEnergies[column] = initialEnergy;
        currentSurfaceEnergies[column] = initialEnergy;
        neighborCounts[column] = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[column],
                                                        static_cast<std::uint8_t>(maximumCrustalColumnNeighbors));
    }

    std::vector<double> initialBasalOutflowRates(columnCount, 0.0);
    std::vector<double> initialCombinedOutflowRates(columnCount, 0.0);
    std::vector<double> columnSpreadingDiffusionRates(columnCount, 0.0);
    for (const auto& edge : network.edges) {
        const double radiusDifference = currentRadii[edge.firstColumn] - currentRadii[edge.secondColumn];
        const double basalFlux = computeBasalCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference);
        if (basalFlux > 0.0) {
            initialBasalOutflowRates[edge.firstColumn] += basalFlux;
        } else if (basalFlux < 0.0) {
            initialBasalOutflowRates[edge.secondColumn] += -basalFlux;
        }
        const double combinedFlux = computeNetCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference);
        if (combinedFlux > 0.0) {
            initialCombinedOutflowRates[edge.firstColumn] += combinedFlux;
        } else if (combinedFlux < 0.0) {
            initialCombinedOutflowRates[edge.secondColumn] += -combinedFlux;
        }
        const double edgeDiffusivitySquareMetersPerSecond =
            edge.spreadingMobilityCubicMetersPerPascalSecond * edge.surfaceGravityStressFactorPascalsPerMeter;
        if (edgeDiffusivitySquareMetersPerSecond > 0.0) {
            columnSpreadingDiffusionRates[edge.firstColumn] +=
                edgeDiffusivitySquareMetersPerSecond * inverseSurfaceAreas[edge.firstColumn];
            columnSpreadingDiffusionRates[edge.secondColumn] +=
                edgeDiffusivitySquareMetersPerSecond * inverseSurfaceAreas[edge.secondColumn];
        }
    }
    double maximumBasalAdvectiveRate = 0.0;
    double maximumCombinedAdvectiveRate = 0.0;
    double maximumSpreadingDiffusionRate = 0.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (currentVolumes[column] > 0.0) {
            maximumBasalAdvectiveRate =
                std::max(maximumBasalAdvectiveRate, initialBasalOutflowRates[column] / currentVolumes[column]);
            maximumCombinedAdvectiveRate =
                std::max(maximumCombinedAdvectiveRate, initialCombinedOutflowRates[column] / currentVolumes[column]);
        }
        maximumSpreadingDiffusionRate = std::max(maximumSpreadingDiffusionRate, columnSpreadingDiffusionRates[column]);
    }
    // Check explicit Gershgorin discrete maximum-principle stability (dt_sub * sum(M_e * rho * g) / A_i <= 0.45).
    // When soft/molten lithosphere makes explicit height diffusion stiff, switch to unconditionally monotone
    // backward-Euler implicit Bingham spreading so 2*dx pentagon ringing vanishes while remaining dt-convergent.
    constexpr double maximumExplicitDiffusiveHeightCourant = 0.45;
    const double explicitSubsteps =
        std::ceil((maximumCombinedAdvectiveRate * durationSeconds) / (0.5 * configuration.maximumCrustalCourantNumber));
    const double clampedExplicitSubsteps = std::clamp(
        explicitSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumCrustalSubsteps)));
    const bool useImplicitBinghamSpreading =
        (maximumSpreadingDiffusionRate * (durationSeconds / clampedExplicitSubsteps)) >
        maximumExplicitDiffusiveHeightCourant;
    const double rawSubsteps = useImplicitBinghamSpreading
                                   ? std::ceil((maximumBasalAdvectiveRate * durationSeconds) /
                                               (0.5 * configuration.maximumCrustalCourantNumber))
                                   : explicitSubsteps;
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        rawSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumCrustalSubsteps))));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);

    SurfaceSpeciesDenseTable surfaceSpeciesTable = unpackSurfaceLayerSpeciesTable(fields);
    const std::size_t speciesCount = surfaceSpeciesTable.componentKeys.size();
    std::vector<double> currentSpeciesMasses = std::move(surfaceSpeciesTable.surfaceSpeciesMassesKilograms);
    std::vector<double> nextSpeciesMasses(currentSpeciesMasses.size(), 0.0);
    std::vector<double> currentTotalMasses(columnCount, 0.0);
    std::vector<double> nextTotalMasses(columnCount, 0.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double* columnSpecies = currentSpeciesMasses.data() + static_cast<std::size_t>(column) * speciesCount;
        double totalMass = 0.0;
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            totalMass += columnSpecies[speciesIndex];
        }
        currentTotalMasses[column] = totalMass;
    }

    const std::size_t edgeCount = network.edges.size();
    std::vector<ColumnIncidentCrustalEdge> columnIncidentEdges = buildColumnIncidentCrustalEdges(grid, network);
    for (auto& incident : columnIncidentEdges) {
        if (incident.networkEdgeIndex == invalidCrustalTransportEdgeIndex) {
            incident.networkEdgeIndex = static_cast<std::uint32_t>(edgeCount);
            incident.directionSign = 0;
        }
    }

    std::vector<double> plannedEdgeVolumes(edgeCount + 1U, 0.0);
    std::vector<ColumnDonorTransferFactor> donorFactors(columnCount);

    const std::size_t edgeChunkCount =
        (edgeCount + crustalDeformationEdgeChunkSize - 1U) / crustalDeformationEdgeChunkSize;
    const std::size_t columnChunkCount =
        (static_cast<std::size_t>(columnCount) + crustalDeformationColumnChunkSize - 1U) /
        crustalDeformationColumnChunkSize;
    std::vector<world::CompensatedSum> chunkTransferredMasses(columnChunkCount);
    std::vector<world::CompensatedSum> chunkClippedVolumes(columnChunkCount);
    std::vector<std::uint8_t> chunkAnyTransfers(columnChunkCount, 0U);
    const double courantCap = configuration.maximumCrustalCourantNumber;
    const CrustalTransportEdge* networkEdgeData = network.edges.data();

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Crustal deformation cancelled");
        }

        // Pass 1: evaluate undirected edge transport volumes (implicit Bingham spreading when stiff, explicit
        // otherwise).
        if (useImplicitBinghamSpreading) {
            auto implicitResult = solveImplicitBinghamCrustalSpreading(grid, network, currentRadii, columnSurfaceAreas,
                                                                       inverseSurfaceAreas, substepDurationSeconds,
                                                                       plannedEdgeVolumes, workQueue);
            if (!implicitResult) {
                return std::unexpected(std::move(implicitResult.error()));
            }
        } else {
            dispatchDeformationChunks(edgeChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::size_t beginEdge = chunkIndex * crustalDeformationEdgeChunkSize;
                const std::size_t endEdge = std::min(beginEdge + crustalDeformationEdgeChunkSize, edgeCount);
                const double* radiiData = currentRadii.data();
                double* plannedData = plannedEdgeVolumes.data();
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = networkEdgeData[edgeIndex];
                    const double radiusDifference = radiiData[edge.firstColumn] - radiiData[edge.secondColumn];
                    plannedData[edgeIndex] =
                        computeNetCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference) * substepDurationSeconds;
                }
            });
        }

        // Pass 2: compute per-column Courant scale factor and pack donor transfer state once per column.
        dispatchDeformationChunks(columnChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginColumn =
                static_cast<std::uint32_t>(chunkIndex * crustalDeformationColumnChunkSize);
            const std::uint32_t endColumn = static_cast<std::uint32_t>(std::min<std::size_t>(
                static_cast<std::size_t>(beginColumn) + crustalDeformationColumnChunkSize, columnCount));
            const double* plannedData = plannedEdgeVolumes.data();

            for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
                const std::uint8_t neighborCount = neighborCounts[column];
                const ColumnIncidentCrustalEdge* incident =
                    columnIncidentEdges.data() + static_cast<std::size_t>(column) * maximumCrustalColumnNeighbors;
                double plannedOutflow = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double directedVolume = static_cast<double>(incident[slot].directionSign) *
                                                  plannedData[incident[slot].networkEdgeIndex];
                    if (directedVolume > 0.0) {
                        plannedOutflow += directedVolume;
                    }
                }

                const double currentVolume = currentVolumes[column];
                double scale = 1.0;
                if (plannedOutflow > 0.0) {
                    const double availableAboveFloor = std::max(0.0, currentVolume - minimumLocalVolumes[column]);
                    const double limit = std::min(courantCap * currentVolume, availableAboveFloor);
                    if (plannedOutflow > limit) {
                        scale = limit / plannedOutflow;
                    }
                }
                donorFactors[column] = ColumnDonorTransferFactor{
                    .scaleFactor = scale,
                    .scaleOverVolume = currentVolume > 0.0 ? (scale / currentVolume) : 0.0,
                    .totalMassKilograms = currentTotalMasses[column],
                    .currentEnergyJoules = currentSurfaceEnergies[column],
                    .currentVolumeCubicMeters = currentVolume,
                };
            }
        });

        // Pass 3: deterministic lock-free column-gather in canonical Voronoi slot order.
        runCrustalDeformationColumnGatherPass(
            CrustalDeformationGatherInputs{
                .columnCount = columnCount,
                .speciesCount = speciesCount,
                .courantCap = courantCap,
                .plannedEdgeVolumes = plannedEdgeVolumes.data(),
                .currentSpeciesMasses = currentSpeciesMasses.data(),
                .nextSpeciesMasses = nextSpeciesMasses.data(),
                .donorFactors = donorFactors.data(),
                .currentRadii = currentRadii.data(),
                .inverseSurfaceAreas = inverseSurfaceAreas.data(),
                .neighborCounts = neighborCounts.data(),
                .columnIncidentEdges = columnIncidentEdges.data(),
                .nextSurfaceEnergies = nextSurfaceEnergies.data(),
                .nextVolumes = nextVolumes.data(),
                .nextRadii = nextRadii.data(),
                .nextTotalMasses = nextTotalMasses.data(),
            },
            chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);

        currentSpeciesMasses.swap(nextSpeciesMasses);
        currentTotalMasses.swap(nextTotalMasses);
        currentVolumes.swap(nextVolumes);
        currentRadii.swap(nextRadii);
        currentSurfaceEnergies.swap(nextSurfaceEnergies);
    }

    world::CompensatedSum transferredMassSum{};
    world::CompensatedSum clippedVolumeSum{};
    bool anyTransfer = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < columnChunkCount; ++chunkIndex) {
        world::accumulate(transferredMassSum, world::combined(chunkTransferredMasses[chunkIndex]));
        world::accumulate(clippedVolumeSum, world::combined(chunkClippedVolumes[chunkIndex]));
        anyTransfer = anyTransfer || (chunkAnyTransfers[chunkIndex] != 0U);
    }

    if (anyTransfer) {
        if (auto repacked = repackSurfaceLayerSpeciesTable(surfaceSpeciesTable, currentSpeciesMasses, fields,
                                                           "Crustal deformation");
            !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
        dispatchDeformationChunks(columnChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginColumn =
                static_cast<std::uint32_t>(chunkIndex * crustalDeformationColumnChunkSize);
            const std::uint32_t endColumn = static_cast<std::uint32_t>(std::min<std::size_t>(
                static_cast<std::size_t>(beginColumn) + crustalDeformationColumnChunkSize, columnCount));
            for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
                const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
                fields.internalEnergyJoules[surfaceCell] = currentSurfaceEnergies[column];
                const double solidAngle = grid.cellSolidAnglesSteradians[column];
                const double innerRadius = fields.innerRadiusMeters[surfaceCell];
                const double outerRadius =
                    std::cbrt(innerRadius * innerRadius * innerRadius + (3.0 * currentVolumes[column]) / solidAngle);
                fields.outerRadiusMeters[surfaceCell] = outerRadius;
                fields.surfaceRadiusMeters[column] = outerRadius;
                fields.volumeCubicMeters[surfaceCell] =
                    world::columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
                fields.centroidMeters[surfaceCell] = core::scaleVector(
                    grid.cellDirections[column], world::columnCellCentroidRadiusMeters(innerRadius, outerRadius));
            }
        });
    }

    world::CompensatedSum energyDeltaSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const double finalEnergy = fields.internalEnergyJoules[surfaceCell];
        if (!std::isfinite(finalEnergy) || !(finalEnergy > 0.0)) {
            return std::unexpected(
                std::format("Crustal deformation produced invalid internal energy at column {}", column));
        }
        world::accumulate(energyDeltaSum, finalEnergy - initialSurfaceEnergies[column]);
    }

    if (morphologyMemory != nullptr) {
        std::vector<double> columnHeightChanges(columnCount, 0.0);
        if (anyTransfer) {
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                columnHeightChanges[column] = currentRadii[column] - initialRadii[column];
            }
        }
        updateCrustalMorphologyMemory(*morphologyMemory, grid, stressField, columnHeightChanges, durationSeconds,
                                      configuration);
    }

    return CrustalDeformationSummary{
        .totalTransferredCrustalMassKilograms = world::combined(transferredMassSum),
        .advectionEnergyResidualJoules = world::combined(energyDeltaSum),
        .clippedVolumeCubicMeters = world::combined(clippedVolumeSum),
        .substepCount = substepCount,
        .massTransferred = anyTransfer,
    };
}

} // namespace derivean::simulation::crustalTectonics
