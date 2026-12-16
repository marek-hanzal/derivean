#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::simulation::crustalTectonics {

std::expected<CrustalDeformationSummary, std::string> applyCrustalDeformation(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds, const LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation,
    PlanetaryMorphologyMemory* morphologyMemory) {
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
    std::vector<double> workingRadii = initialRadii;
    std::vector<double> surfaceAreas(columnCount, 0.0);
    std::vector<double> minimumLocalVolumes(columnCount, 0.0);
    std::vector<double> workingVolumes(columnCount, 0.0);
    std::vector<double> initialSurfaceEnergies(columnCount, 0.0);
    constexpr double minimumPhysicalCrustThicknessMeters = 1000.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const double innerRadius = fields.innerRadiusMeters[surfaceCell];
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        surfaceAreas[column] = world::radialFaceAreaSquareMeters(solidAngle, workingRadii[column]);
        const double initialVolume = fields.volumeCubicMeters[surfaceCell];
        workingVolumes[column] = initialVolume;
        const double physicalFloor = world::columnCellVolumeCubicMeters(
            solidAngle, innerRadius, innerRadius + minimumPhysicalCrustThicknessMeters);
        minimumLocalVolumes[column] = std::min(
            initialVolume, std::max(physicalFloor, defaultMinimumLocalCellVolumeRetentionFraction * initialVolume));
        initialSurfaceEnergies[column] = fields.internalEnergyJoules[surfaceCell];
    }

    std::vector<double> initialOutflowRates(columnCount, 0.0);
    for (const auto& edge : network.edges) {
        const double combinedFlux = computeNetCrustalEdgeFluxCubicMetersPerSecond(
            edge, workingRadii[edge.firstColumn] - workingRadii[edge.secondColumn]);
        if (combinedFlux > 0.0) {
            initialOutflowRates[edge.firstColumn] += combinedFlux;
        } else if (combinedFlux < 0.0) {
            initialOutflowRates[edge.secondColumn] += -combinedFlux;
        }
    }
    double maximumRate = 0.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (workingVolumes[column] > 0.0) {
            maximumRate = std::max(maximumRate, initialOutflowRates[column] / workingVolumes[column]);
        }
    }
    const double rawSubsteps =
        std::ceil((maximumRate * durationSeconds) / (0.5 * configuration.maximumCrustalCourantNumber));
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        rawSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumCrustalSubsteps))));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);

    matter::DenseSpeciesTable speciesTable = matter::unpackDenseSpeciesTable(fields);
    const std::size_t speciesCount = speciesTable.componentKeys.size();
    std::vector<double> plannedEdgeVolumes(network.edges.size(), 0.0);
    std::vector<double> columnPlannedOutflow(columnCount, 0.0);
    std::vector<double> donorScale(columnCount, 1.0);
    std::vector<double> snapshotVolumes(columnCount, 0.0);
    std::vector<double> snapshotSurfaceSpeciesMasses(static_cast<std::size_t>(columnCount) * speciesCount, 0.0);
    std::vector<double> snapshotSurfaceEnergies(columnCount, 0.0);
    world::CompensatedSum transferredMassSum{};
    world::CompensatedSum clippedVolumeSum{};
    bool anyTransfer = false;

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Crustal deformation cancelled");
        }
        std::ranges::fill(columnPlannedOutflow, 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < network.edges.size(); ++edgeIndex) {
            const auto& edge = network.edges[edgeIndex];
            const double radiusDifference = workingRadii[edge.firstColumn] - workingRadii[edge.secondColumn];
            const double edgeVolume =
                computeNetCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference) * substepDurationSeconds;
            plannedEdgeVolumes[edgeIndex] = edgeVolume;
            if (edgeVolume > 0.0) {
                columnPlannedOutflow[edge.firstColumn] += edgeVolume;
            } else if (edgeVolume < 0.0) {
                columnPlannedOutflow[edge.secondColumn] += -edgeVolume;
            }
        }

        const double courantCap = configuration.maximumCrustalCourantNumber;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            // Purely local non-negative residual cell guard (zero global mean-volume fences).
            snapshotVolumes[column] = workingVolumes[column];
            const double availableAboveFloor = std::max(0.0, snapshotVolumes[column] - minimumLocalVolumes[column]);
            const double limit = std::min(courantCap * snapshotVolumes[column], availableAboveFloor);
            donorScale[column] = (columnPlannedOutflow[column] > limit && columnPlannedOutflow[column] > 0.0)
                                     ? (limit / columnPlannedOutflow[column])
                                     : 1.0;
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
            snapshotSurfaceEnergies[column] = fields.internalEnergyJoules[surfaceCell];
            const std::size_t cellOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
            const std::size_t columnOffset = static_cast<std::size_t>(column) * speciesCount;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                snapshotSurfaceSpeciesMasses[columnOffset + speciesIndex] =
                    speciesTable.cellSpeciesMassesKilograms[cellOffset + speciesIndex];
            }
        }

        for (std::size_t edgeIndex = 0U; edgeIndex < network.edges.size(); ++edgeIndex) {
            const double plannedVolume = plannedEdgeVolumes[edgeIndex];
            if (plannedVolume == 0.0) {
                continue;
            }
            const auto& edge = network.edges[edgeIndex];
            const std::uint32_t donorColumn = plannedVolume > 0.0 ? edge.firstColumn : edge.secondColumn;
            const std::uint32_t receiverColumn = plannedVolume > 0.0 ? edge.secondColumn : edge.firstColumn;
            const double requestedVolume = std::abs(plannedVolume);
            const double realizedVolume = donorScale[donorColumn] * requestedVolume;
            // Divide by start-of-substep snapshotVolumes so multi-edge outflow fractions stay strictly <= courantCap.
            const double donorVolume = snapshotVolumes[donorColumn];
            if (!(donorVolume > 0.0)) {
                continue;
            }
            const double rawDonorFraction = realizedVolume / donorVolume;
            const double donorFraction = std::clamp(rawDonorFraction, 0.0, courantCap);
            if (donorScale[donorColumn] < 1.0 || rawDonorFraction > courantCap) {
                const double appliedVolume = donorFraction * donorVolume;
                if (requestedVolume > appliedVolume) {
                    world::accumulate(clippedVolumeSum, requestedVolume - appliedVolume);
                }
            }
            if (!(donorFraction > 0.0)) {
                continue;
            }
            const std::uint32_t donorCell = world::surfaceCellIndex(donorColumn, radialLayerCount);
            const std::uint32_t receiverCell = world::surfaceCellIndex(receiverColumn, radialLayerCount);
            const std::size_t donorOffset = static_cast<std::size_t>(donorCell) * speciesCount;
            const std::size_t donorSnapshotOffset = static_cast<std::size_t>(donorColumn) * speciesCount;
            const std::size_t receiverOffset = static_cast<std::size_t>(receiverCell) * speciesCount;
            double donorTotalMass = 0.0;
            double edgeMovedMass = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                const double sourceMass = snapshotSurfaceSpeciesMasses[donorSnapshotOffset + speciesIndex];
                donorTotalMass += sourceMass;
                const double deltaMass = donorFraction * sourceMass;
                if (deltaMass > 0.0) {
                    speciesTable.cellSpeciesMassesKilograms[donorOffset + speciesIndex] -= deltaMass;
                    speciesTable.cellSpeciesMassesKilograms[receiverOffset + speciesIndex] += deltaMass;
                    edgeMovedMass += deltaMass;
                }
            }
            if (edgeMovedMass > 0.0 && donorTotalMass > 0.0) {
                anyTransfer = true;
                world::accumulate(transferredMassSum, edgeMovedMass);
                const double energyFraction = std::clamp(edgeMovedMass / donorTotalMass, 0.0, courantCap);
                const double movedEnergy = energyFraction * snapshotSurfaceEnergies[donorColumn];
                fields.internalEnergyJoules[donorCell] -= movedEnergy;
                fields.internalEnergyJoules[receiverCell] += movedEnergy;
                const double appliedVolume = donorFraction * donorVolume;
                workingVolumes[donorColumn] -= appliedVolume;
                workingVolumes[receiverColumn] += appliedVolume;
                workingRadii[donorColumn] -= appliedVolume / std::max(surfaceAreas[donorColumn], 1.0);
                workingRadii[receiverColumn] += appliedVolume / std::max(surfaceAreas[receiverColumn], 1.0);
            }
        }
    }

    if (anyTransfer) {
        if (auto repacked = matter::repackDenseSpeciesTable(speciesTable, fields, "Crustal deformation"); !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
            const double solidAngle = grid.cellSolidAnglesSteradians[column];
            const double innerRadius = fields.innerRadiusMeters[surfaceCell];
            const double outerRadius =
                std::cbrt(innerRadius * innerRadius * innerRadius + (3.0 * workingVolumes[column]) / solidAngle);
            fields.outerRadiusMeters[surfaceCell] = outerRadius;
            fields.surfaceRadiusMeters[column] = outerRadius;
            fields.volumeCubicMeters[surfaceCell] =
                world::columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
            fields.centroidMeters[surfaceCell] = core::scaleVector(
                grid.cellDirections[column], world::columnCellCentroidRadiusMeters(innerRadius, outerRadius));
        }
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
                columnHeightChanges[column] = workingRadii[column] - initialRadii[column];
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
