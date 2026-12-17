// Cohesive planetary-scale viscous surface flow driver (268 lines): couples tidal potential, Casulli-Huppert
// shallow-layer solve, conservative multi-species shell mass/energy transfer, and EOS recovery.
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "surface-flow/fn/BuildPlanetSurfaceFlowState.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <mutex>
#include <optional>
#include <utility>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] std::expected<void, std::string> recoverSurfaceShellStates(
    const world::MaterialFields& workingFields, std::span<const thermodynamics::ComponentLaw> laws,
    std::vector<thermodynamics::ThermodynamicState>& states, core::WorkQueue* workQueue) {
    const auto validatedLaws = thermodynamics::validateComponentLaws(laws);
    if (!validatedLaws) {
        return std::unexpected("Planet surface flow EOS recovery failed: " + validatedLaws.error().reason);
    }
    const std::uint32_t columnCount = workingFields.grid->totalCellCount;
    std::atomic<std::uint32_t> firstFailedColumn{columnCount};
    std::mutex errorMutex;
    std::optional<std::string> errorText;

    dispatchSurfaceFlowChunks(columnCount, 64U, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * 64U;
        const std::size_t end = std::min(begin + 64U, static_cast<std::size_t>(columnCount));
        for (std::size_t column = begin; column < end; ++column) {
            if (column >= firstFailedColumn.load(std::memory_order_relaxed)) {
                return;
            }
            const std::uint32_t surfaceCell =
                world::surfaceCellIndex(static_cast<std::uint32_t>(column), workingFields.radialLayerCount);
            auto recovered = thermodynamics::recoverFromVolumeAndEnergy(
                world::componentsAt(workingFields, surfaceCell), *validatedLaws,
                workingFields.volumeCubicMeters[surfaceCell], workingFields.internalEnergyJoules[surfaceCell],
                states[surfaceCell].pressurePascals);
            if (!recovered) {
                const std::lock_guard lock{errorMutex};
                if (column < firstFailedColumn.load(std::memory_order_relaxed)) {
                    firstFailedColumn.store(static_cast<std::uint32_t>(column), std::memory_order_relaxed);
                    errorText = std::format("Planet surface flow EOS recovery failed at column {}: {}", column,
                                            recovered.error().reason);
                }
                return;
            }
            states[surfaceCell] = std::move(*recovered);
        }
    });
    if (errorText) {
        return std::unexpected(std::move(*errorText));
    }
    return {};
}

} // namespace

PlanetSurfaceFlowConfiguration makeDefaultPlanetSurfaceFlowConfiguration() noexcept {
    PlanetSurfaceFlowConfiguration configuration{};
    configuration.orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    return configuration;
}

std::expected<PlanetSurfaceFlowResult, std::string> evolvePlanetSurfaceFlow(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const PlanetSurfaceFlowConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet surface flow cancelled");
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells) {
        return std::unexpected("Planet surface flow requires consistent material fields and thermodynamic states");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Planet surface flow requires a positive finite physical interval");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    std::vector<double> tidalCoefficients(columnCount, 0.0);
    if (configuration.enableTidalPotential) {
        auto computed =
            radialMechanics::computeColumnTidalRadialCoefficients(fields, interval, configuration.orbitConfiguration);
        if (!computed) {
            return std::unexpected(std::move(computed.error()));
        }
        tidalCoefficients = std::move(*computed);
    }

    auto assembly = buildPlanetSurfaceFlowAssembly(fields, initialStates, tidalCoefficients, laws, configuration);
    if (!assembly) {
        return std::unexpected(std::move(assembly.error()));
    }
    if (!assembly->hasMobileSurface) {
        return PlanetSurfaceFlowResult{
            .fields = fields,
            .states = {initialStates.begin(), initialStates.end()},
            .ledger = {},
        };
    }

    SurfaceFlowWorkspace workspace{};
    auto stepSummary =
        evolveSurfaceFlowWithFluxes(assembly->graph, assembly->state, durationSeconds,
                                    configuration.solverConfiguration, workspace, cancellation, workQueue);
    if (!stepSummary) {
        return std::unexpected(std::move(stepSummary.error()));
    }

    const bool anyTransfer = std::ranges::any_of(stepSummary->edgeVolumeFluxesCubicMeters,
                                                 [](double value) {
                                                     return value != 0.0;
                                                 }) ||
                             std::ranges::any_of(stepSummary->edgeViscousHeatingJoules, [](double value) {
                                 return value > 0.0;
                             });
    if (!anyTransfer) {
        return PlanetSurfaceFlowResult{
            .fields = fields,
            .states = {initialStates.begin(), initialStates.end()},
            .ledger = stepSummary->ledger,
        };
    }

    world::MaterialFields workingFields = fields;
    std::vector<double> nextSurfaceVolumes(columnCount, 0.0);
    std::vector<double> columnOutflowVolumes(columnCount, 0.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        nextSurfaceVolumes[column] = fields.volumeCubicMeters[world::surfaceCellIndex(column, fields.radialLayerCount)];
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < assembly->graph.edges.size(); ++edgeIndex) {
        if (const double flux = stepSummary->edgeVolumeFluxesCubicMeters[edgeIndex]; flux != 0.0) {
            const auto& edge = assembly->graph.edges[edgeIndex];
            columnOutflowVolumes[flux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex] += std::abs(flux);
        }
    }
    // Purely local non-negative residual cell guard (zero global mean-volume fences); any safety-clipped transfer
    // volume is accounted explicitly in ledger.clippedTransferVolumeCubicMeters.
    const double maximumTransferFraction = std::clamp(configuration.maximumCellTransferFraction, 0.05, 0.95);
    std::vector<double> donorScaleByColumn(columnCount, 1.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double allowedOutflow = maximumTransferFraction * nextSurfaceVolumes[column];
        if (columnOutflowVolumes[column] > allowedOutflow && columnOutflowVolumes[column] > 0.0) {
            donorScaleByColumn[column] = allowedOutflow / columnOutflowVolumes[column];
        }
    }

    matter::DenseSpeciesTable speciesTable = matter::unpackDenseSpeciesTable(fields);
    const std::vector<double> initialSpeciesMasses = speciesTable.cellSpeciesMassesKilograms;
    const std::size_t speciesCount = speciesTable.componentKeys.size();
    bool anyMassTransferred = false;

    world::CompensatedSum realizedViscousHeatingSum{};
    world::CompensatedSum clippedTransferVolumeSum{};
    for (std::size_t edgeIndex = 0U; edgeIndex < assembly->graph.edges.size(); ++edgeIndex) {
        const auto& edge = assembly->graph.edges[edgeIndex];
        const std::uint32_t firstCell = world::surfaceCellIndex(edge.firstCellIndex, fields.radialLayerCount);
        const std::uint32_t secondCell = world::surfaceCellIndex(edge.secondCellIndex, fields.radialLayerCount);
        const double volumeFlux = stepSummary->edgeVolumeFluxesCubicMeters[edgeIndex];
        double edgeScale = 1.0;
        if (volumeFlux != 0.0) {
            const std::uint32_t donorColumn = volumeFlux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t receiverColumn = volumeFlux > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const std::uint32_t donorCell = volumeFlux > 0.0 ? firstCell : secondCell;
            const std::uint32_t receiverCell = volumeFlux > 0.0 ? secondCell : firstCell;
            edgeScale = donorScaleByColumn[donorColumn];
            const double requestedVolume = std::abs(volumeFlux);
            const double movedVolume = edgeScale * requestedVolume;
            if (edgeScale < 1.0) {
                world::accumulate(clippedTransferVolumeSum, requestedVolume - movedVolume);
            }
            const double donorFraction = movedVolume / fields.volumeCubicMeters[donorCell];
            const std::size_t donorOffset = static_cast<std::size_t>(donorCell) * speciesCount;
            const std::size_t receiverOffset = static_cast<std::size_t>(receiverCell) * speciesCount;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                const double deltaMass = donorFraction * initialSpeciesMasses[donorOffset + speciesIndex];
                if (deltaMass > 0.0) {
                    speciesTable.cellSpeciesMassesKilograms[donorOffset + speciesIndex] -= deltaMass;
                    speciesTable.cellSpeciesMassesKilograms[receiverOffset + speciesIndex] += deltaMass;
                    anyMassTransferred = true;
                }
            }
            const double movedEnergy = donorFraction * fields.internalEnergyJoules[donorCell];
            workingFields.internalEnergyJoules[donorCell] -= movedEnergy;
            workingFields.internalEnergyJoules[receiverCell] += movedEnergy;
            nextSurfaceVolumes[donorColumn] -= movedVolume;
            nextSurfaceVolumes[receiverColumn] += movedVolume;
        }
        const double viscousHeat = (edgeScale * edgeScale) * stepSummary->edgeViscousHeatingJoules[edgeIndex];
        if (viscousHeat > 0.0) {
            workingFields.internalEnergyJoules[firstCell] += 0.5 * viscousHeat;
            workingFields.internalEnergyJoules[secondCell] += 0.5 * viscousHeat;
            world::accumulate(realizedViscousHeatingSum, viscousHeat);
        }
    }
    if (anyMassTransferred) {
        if (auto repacked = matter::repackDenseSpeciesTable(speciesTable, workingFields, "Planet surface flow");
            !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
    }
    stepSummary->ledger.viscousDissipationEnergyJoules = world::combined(realizedViscousHeatingSum);
    stepSummary->ledger.clippedTransferVolumeCubicMeters = world::combined(clippedTransferVolumeSum);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double innerRadius = workingFields.innerRadiusMeters[surfaceCell];
        const double outerRadius =
            std::cbrt(innerRadius * innerRadius * innerRadius + (3.0 * nextSurfaceVolumes[column]) / solidAngle);
        workingFields.outerRadiusMeters[surfaceCell] = outerRadius;
        workingFields.surfaceRadiusMeters[column] = outerRadius;
        workingFields.volumeCubicMeters[surfaceCell] =
            world::columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
        workingFields.centroidMeters[surfaceCell] = core::scaleVector(
            grid.cellDirections[column], world::columnCellCentroidRadiusMeters(innerRadius, outerRadius));
    }

    if (auto validFields = world::validateMaterialFields(workingFields); !validFields) {
        return std::unexpected("Planet surface flow produced invalid material fields: " + validFields.error());
    }

    std::vector<thermodynamics::ThermodynamicState> finalStates(initialStates.begin(), initialStates.end());
    if (auto recovered = recoverSurfaceShellStates(workingFields, laws, finalStates, workQueue); !recovered) {
        return std::unexpected(std::move(recovered.error()));
    }

    if (auto conserved = verifySurfaceFlowSpeciesConservation(fields, workingFields,
                                                              configuration.speciesMassConservationRelativeTolerance);
        !conserved) {
        return std::unexpected(std::move(conserved.error()));
    }

    return PlanetSurfaceFlowResult{
        .fields = std::move(workingFields),
        .states = std::move(finalStates),
        .ledger = stepSummary->ledger,
    };
}

std::expected<PlanetSurfaceFlowResult, std::string> evolvePlanetSurfaceFlow(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return evolvePlanetSurfaceFlow(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                   makeDefaultPlanetSurfaceFlowConfiguration(), std::move(cancellation), workQueue);
}

} // namespace derivean::simulation::surfaceFlow
