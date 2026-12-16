// Cohesive mantle convection face-network builder (~353 lines): evaluates parallel radial and lateral Voronoi
// face buoyancy/conductance profiles, Brinkman-Stokes shear filtering, and canonical deterministic face assembly.
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"

#include "mantle-convection/constant/MantleConvectionConstants.hpp"
#include "mantle-convection/fn/ApplyHorizontalViscousShearFilter.hpp"
#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"
#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

[[nodiscard]] double computeHarmonicMeanViscosity(double firstViscosity, double secondViscosity) noexcept {
    const double sum = firstViscosity + secondViscosity;
    return sum > 0.0 ? ((2.0 * firstViscosity * secondViscosity) / sum) : 0.0;
}

} // namespace

std::expected<ConvectionNetwork, std::string> buildConvectionNetwork(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U ||
        totalCells != world::totalColumnCellCount(fields.grid->totalCellCount, fields.radialLayerCount) ||
        states.size() != totalCells) {
        return std::unexpected("Convection network requires consistent Voronoi column material fields and states");
    }

    ConvectionNetwork network{};
    network.cellCount = totalCells;
    network.subdivisionLevel = fields.grid->subdivisionLevel;
    network.columnCount = fields.grid->totalCellCount;
    network.radialLayerCount = fields.radialLayerCount;
    if (auto populated = populateCellBuoyancyAndRheology(fields, states, laws, configuration, network, workQueue);
        !populated) {
        return std::unexpected(std::move(populated.error()));
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;

    world::CompensatedSum weightedSurfaceRadiusSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(weightedSurfaceRadiusSum, solidAngle * fields.surfaceRadiusMeters[columnIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double meanSurfaceRadius = world::combined(solidAngleSum) > 0.0
                                         ? (world::combined(weightedSurfaceRadiusSum) / world::combined(solidAngleSum))
                                         : grid.planetRadiusMeters;
    const double radialSpanMeters = std::max(meanSurfaceRadius - fields.coreInnerRadiusMeters, 1.0);
    network.characteristicLengthMeters = configuration.convectiveLengthFraction * radialSpanMeters;

    const auto thermalProfiles = computeCellThermalTransportProfiles(states, laws, workQueue);
    const auto& cellThermalExpansions = thermalProfiles.thermalExpansionsPerKelvin;
    const auto& cellThermalDiffusivities = thermalProfiles.thermalDiffusivitiesSquareMetersPerSecond;

    std::vector<double> centroidRadiiMeters(totalCells, 0.0);
    if (workQueue != nullptr && totalCells >= 8192U) {
        constexpr std::size_t centroidChunkSize = 4096U;
        const std::size_t chunkCount = (totalCells + centroidChunkSize - 1U) / centroidChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = std::max<std::size_t>(1U, chunkIndex * centroidChunkSize);
            const std::size_t end = std::min((chunkIndex + 1U) * centroidChunkSize, totalCells);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(
                    fields.innerRadiusMeters[cellIndex], fields.outerRadiusMeters[cellIndex]);
            }
        });
    } else {
        for (std::size_t cellIndex = 1U; cellIndex < totalCells; ++cellIndex) {
            centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                                   fields.outerRadiusMeters[cellIndex]);
        }
    }

    if (auto filtered = applyHorizontalViscousShearFilter(fields, states, laws, centroidRadiiMeters, meanSurfaceRadius,
                                                          configuration, network, workQueue);
        !filtered) {
        return std::unexpected(std::move(filtered.error()));
    }
    network.upperMantleDynamicPressurePascals.assign(columnCount, 0.0);

    network.upperMantleLateralFaceByVoronoiEdge.assign(grid.edges.size(), invalidVoronoiEdgeIndex);
    network.upperMantleBottomRadialFaceByColumn.assign(columnCount, invalidVoronoiEdgeIndex);

    const auto shellReferenceDensity = [&](std::uint32_t cellIndex) noexcept -> double {
        if (cellIndex == 0U) {
            return states[0].densityKilogramsPerCubicMeter;
        }
        return network.shellMeanDensitiesKilogramsPerCubicMeter[fields.layerIndexByCell[cellIndex]];
    };

    const auto buildRadialFace = [&](std::uint32_t lowerCell, std::uint32_t upperCell, std::uint32_t upperLayer,
                                     double faceArea, double centerDistance,
                                     std::vector<ConvectionFace>& outFaces) noexcept {
        if (!(faceArea > 0.0) || !(centerDistance > 0.0)) {
            return;
        }
        const double faceViscosity =
            computeHarmonicMeanViscosity(network.cellCreepingViscositiesPascalSeconds[lowerCell],
                                         network.cellCreepingViscositiesPascalSeconds[upperCell]);
        if (!(faceViscosity > 0.0)) {
            return;
        }
        const double referenceDensity = 0.5 * (shellReferenceDensity(lowerCell) + shellReferenceDensity(upperCell));
        if (!(referenceDensity > 0.0)) {
            return;
        }
        const double stratificationDamping =
            computeRadialStratificationDampingFactor(fields, states, laws, lowerCell, upperCell, configuration);
        const double faceGravity = 0.5 * (network.cellGravityMetersPerSecondSquared[lowerCell] +
                                          network.cellGravityMetersPerSecondSquared[upperCell]);
        const double faceExpansion = 0.5 * (cellThermalExpansions[lowerCell] + cellThermalExpansions[upperCell]);
        const double faceDiffusivity =
            0.5 * (cellThermalDiffusivities[lowerCell] + cellThermalDiffusivities[upperCell]);
        const double permeabilityScale = computeFacePermeabilityScaleSquareMeters(
            network.characteristicLengthMeters, radialSpanMeters, referenceDensity, faceGravity, faceExpansion,
            faceDiffusivity, faceViscosity, configuration.stokesDragCoefficient);
        const double mobility = stratificationDamping * (permeabilityScale / faceViscosity);
        const double faceBuoyancy = 0.5 * (network.cellRadialBuoyancyNewtonsPerCubicMeter[lowerCell] +
                                           network.cellRadialBuoyancyNewtonsPerCubicMeter[upperCell]);
        const double conductance = referenceDensity * faceArea * (mobility / centerDistance);
        outFaces.push_back(ConvectionFace{
            .firstCellIndex = lowerCell,
            .secondCellIndex = upperCell,
            .layerIndex = upperLayer,
            .voronoiEdgeIndex = invalidVoronoiEdgeIndex,
            .isRadialFace = true,
            .faceAreaSquareMeters = faceArea,
            .centerDistanceMeters = centerDistance,
            .referenceDensityKilogramsPerCubicMeter = referenceDensity,
            .faceViscosityPascalSeconds = faceViscosity,
            .mobilityMetersSquaredPerPascalSecond = mobility,
            .pressureConductanceKilogramsPerPascalSecond = conductance,
            .preliminaryVelocityMetersPerSecond = mobility * faceBuoyancy,
        });
    };

    constexpr std::uint32_t columnChunkSize = 512U;
    constexpr std::uint32_t edgeChunkSize = 1024U;
    const std::size_t columnChunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t edgeChunkCount =
        edgeCount > 0U ? std::max<std::size_t>(1U, (edgeCount + edgeChunkSize - 1U) / edgeChunkSize) : 0U;

    std::vector<std::vector<ConvectionFace>> coreChunks(columnChunkCount);
    std::vector<std::vector<ConvectionFace>> radialChunks(columnChunkCount);
    std::vector<std::vector<ConvectionFace>> lateralChunks(edgeChunkCount);
    const double coreRadiusMeters = fields.coreInnerRadiusMeters;

    const auto evaluateColumnChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginColumn + columnChunkSize, columnCount));
        auto& coreOut = coreChunks[chunkIndex];
        auto& radialOut = radialChunks[chunkIndex];
        coreOut.reserve(endColumn - beginColumn);
        radialOut.reserve(static_cast<std::size_t>(endColumn - beginColumn) *
                          (radialLayerCount > 1U ? (radialLayerCount - 1U) : 0U));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            const std::uint32_t innerCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
            const double coreArea = world::radialFaceAreaSquareMeters(solidAngle, coreRadiusMeters);
            const double coreDistance = std::max(centroidRadiiMeters[innerCell] - 0.5 * coreRadiusMeters,
                                                 0.5 * (fields.outerRadiusMeters[innerCell] - coreRadiusMeters));
            buildRadialFace(0U, innerCell, 0U, coreArea, coreDistance, coreOut);
            for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
                const std::uint32_t lowerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const std::uint32_t upperCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
                const double faceRadius = fields.outerRadiusMeters[lowerCell];
                const double faceArea = world::radialFaceAreaSquareMeters(solidAngle, faceRadius);
                const double centerDistance = centroidRadiiMeters[upperCell] - centroidRadiiMeters[lowerCell];
                buildRadialFace(lowerCell, upperCell, layerIndex + 1U, faceArea, centerDistance, radialOut);
            }
        }
    };

    const auto evaluateEdgeChunk = [&](std::size_t chunkIndex) {
        const std::size_t beginEdge = chunkIndex * edgeChunkSize;
        const std::size_t endEdge = std::min(beginEdge + edgeChunkSize, edgeCount);
        auto& lateralOut = lateralChunks[chunkIndex];
        lateralOut.reserve((endEdge - beginEdge) * radialLayerCount);
        for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double centerArcRadians =
                edge.centerArcRadians > 0.0
                    ? edge.centerArcRadians
                    : std::acos(std::clamp(core::computeDotProduct(grid.cellDirections[edge.firstCellIndex],
                                                                   grid.cellDirections[edge.secondCellIndex]),
                                           -1.0, 1.0));
            for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                const std::uint32_t firstCell =
                    world::columnCellIndex(edge.firstCellIndex, layerIndex, radialLayerCount);
                const std::uint32_t secondCell =
                    world::columnCellIndex(edge.secondCellIndex, layerIndex, radialLayerCount);
                const double faceArea = world::lateralFaceAreaSquareMeters(
                    edge.edgeArcRadians, fields.innerRadiusMeters[firstCell], fields.outerRadiusMeters[firstCell],
                    fields.innerRadiusMeters[secondCell], fields.outerRadiusMeters[secondCell]);
                if (!(faceArea > 0.0)) {
                    continue;
                }
                const double midpointRadius = 0.5 * (centroidRadiiMeters[firstCell] + centroidRadiiMeters[secondCell]);
                const double centerDistance = midpointRadius * centerArcRadians;
                const double faceViscosity =
                    computeHarmonicMeanViscosity(network.cellCreepingViscositiesPascalSeconds[firstCell],
                                                 network.cellCreepingViscositiesPascalSeconds[secondCell]);
                const double referenceDensity = network.shellMeanDensitiesKilogramsPerCubicMeter[layerIndex];
                if (!(centerDistance > 0.0) || !(faceViscosity > 0.0) || !(referenceDensity > 0.0)) {
                    continue;
                }
                const double faceGravity = 0.5 * (network.cellGravityMetersPerSecondSquared[firstCell] +
                                                  network.cellGravityMetersPerSecondSquared[secondCell]);
                const double faceExpansion =
                    0.5 * (cellThermalExpansions[firstCell] + cellThermalExpansions[secondCell]);
                const double faceDiffusivity =
                    0.5 * (cellThermalDiffusivities[firstCell] + cellThermalDiffusivities[secondCell]);
                const double permeabilityScale = computeFacePermeabilityScaleSquareMeters(
                    network.characteristicLengthMeters, radialSpanMeters, referenceDensity, faceGravity, faceExpansion,
                    faceDiffusivity, faceViscosity, configuration.stokesDragCoefficient);
                const double mobility = permeabilityScale / faceViscosity;
                const double conductance = referenceDensity * faceArea * (mobility / centerDistance);
                lateralOut.push_back(ConvectionFace{
                    .firstCellIndex = firstCell,
                    .secondCellIndex = secondCell,
                    .layerIndex = layerIndex,
                    .voronoiEdgeIndex = static_cast<std::uint32_t>(edgeIndex),
                    .isRadialFace = false,
                    .faceAreaSquareMeters = faceArea,
                    .centerDistanceMeters = centerDistance,
                    .referenceDensityKilogramsPerCubicMeter = referenceDensity,
                    .faceViscosityPascalSeconds = faceViscosity,
                    .mobilityMetersSquaredPerPascalSecond = mobility,
                    .pressureConductanceKilogramsPerPascalSecond = conductance,
                    .preliminaryVelocityMetersPerSecond = 0.0,
                });
            }
        }
    };

    const std::size_t totalBuildTasks = columnChunkCount + edgeChunkCount;
    if (workQueue != nullptr && totalBuildTasks >= 2U) {
        workQueue->runBatch(totalBuildTasks, [&](std::size_t taskIndex) {
            if (taskIndex < columnChunkCount) {
                evaluateColumnChunk(taskIndex);
            } else {
                evaluateEdgeChunk(taskIndex - columnChunkCount);
            }
        });
    } else {
        for (std::size_t index = 0U; index < columnChunkCount; ++index) {
            evaluateColumnChunk(index);
        }
        for (std::size_t index = 0U; index < edgeChunkCount; ++index) {
            evaluateEdgeChunk(index);
        }
    }

    // Assemble network.faces in exact canonical order (core -> radial -> lateral) and populate upper-mantle indices.
    std::vector<std::size_t> coreOffsets(columnChunkCount + 1U, 0U);
    for (std::size_t index = 0U; index < columnChunkCount; ++index) {
        coreOffsets[index + 1U] = coreOffsets[index] + coreChunks[index].size();
    }
    std::vector<std::size_t> radialOffsets(columnChunkCount + 1U, coreOffsets.back());
    for (std::size_t index = 0U; index < columnChunkCount; ++index) {
        radialOffsets[index + 1U] = radialOffsets[index] + radialChunks[index].size();
    }
    std::vector<std::size_t> lateralOffsets(edgeChunkCount + 1U, radialOffsets.back());
    for (std::size_t index = 0U; index < edgeChunkCount; ++index) {
        lateralOffsets[index + 1U] = lateralOffsets[index] + lateralChunks[index].size();
    }

    network.faces.resize(lateralOffsets.back());
    const auto copyFaceChunk = [&](std::size_t taskIndex) noexcept {
        if (taskIndex < columnChunkCount) {
            const auto& coreSource = coreChunks[taskIndex];
            if (!coreSource.empty()) {
                const std::size_t destination = coreOffsets[taskIndex];
                std::memcpy(network.faces.data() + destination, coreSource.data(),
                            coreSource.size() * sizeof(ConvectionFace));
                if (0U == upperMantleLayer) {
                    for (std::size_t local = 0U; local < coreSource.size(); ++local) {
                        const std::uint32_t columnIndex = fields.columnIndexByCell[coreSource[local].secondCellIndex];
                        if (columnIndex < columnCount) {
                            network.upperMantleBottomRadialFaceByColumn[columnIndex] =
                                static_cast<std::uint32_t>(destination + local);
                        }
                    }
                }
            }
            const auto& radialSource = radialChunks[taskIndex];
            if (!radialSource.empty()) {
                const std::size_t destination = radialOffsets[taskIndex];
                std::memcpy(network.faces.data() + destination, radialSource.data(),
                            radialSource.size() * sizeof(ConvectionFace));
                for (std::size_t local = 0U; local < radialSource.size(); ++local) {
                    if (radialSource[local].layerIndex == upperMantleLayer) {
                        const std::uint32_t columnIndex = fields.columnIndexByCell[radialSource[local].secondCellIndex];
                        if (columnIndex < columnCount) {
                            network.upperMantleBottomRadialFaceByColumn[columnIndex] =
                                static_cast<std::uint32_t>(destination + local);
                        }
                    }
                }
            }
        } else {
            const std::size_t edgeChunk = taskIndex - columnChunkCount;
            const auto& lateralSource = lateralChunks[edgeChunk];
            if (!lateralSource.empty()) {
                const std::size_t destination = lateralOffsets[edgeChunk];
                std::memcpy(network.faces.data() + destination, lateralSource.data(),
                            lateralSource.size() * sizeof(ConvectionFace));
                for (std::size_t local = 0U; local < lateralSource.size(); ++local) {
                    if (lateralSource[local].layerIndex == upperMantleLayer) {
                        network.upperMantleLateralFaceByVoronoiEdge[lateralSource[local].voronoiEdgeIndex] =
                            static_cast<std::uint32_t>(destination + local);
                    }
                }
            }
        }
    };
    if (workQueue != nullptr && totalBuildTasks >= 2U) {
        workQueue->runBatch(totalBuildTasks, copyFaceChunk);
    } else {
        for (std::size_t index = 0U; index < totalBuildTasks; ++index) {
            copyFaceChunk(index);
        }
    }

    assemblePressureProjectionOperator(network, configuration.pressureGaugeRegularization, workQueue);
    return network;
}

} // namespace derivean::simulation::mantleConvection
