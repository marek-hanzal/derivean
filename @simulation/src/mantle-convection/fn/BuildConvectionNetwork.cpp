#include "mantle-convection/fn/BuildConvectionNetwork.hpp"

#include "mantle-convection/constant/MantleConvectionConstants.hpp"
#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"
#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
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

    const auto thermalProfiles = computeCellThermalTransportProfiles(states, laws);
    const auto& cellThermalExpansions = thermalProfiles.thermalExpansionsPerKelvin;
    const auto& cellThermalDiffusivities = thermalProfiles.thermalDiffusivitiesSquareMetersPerSecond;

    std::vector<double> centroidRadiiMeters(totalCells, 0.0);
    for (std::size_t cellIndex = 1U; cellIndex < totalCells; ++cellIndex) {
        centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                               fields.outerRadiusMeters[cellIndex]);
    }

    const std::size_t estimatedFaceCount = static_cast<std::size_t>(columnCount) * radialLayerCount +
                                           grid.edges.size() * static_cast<std::size_t>(radialLayerCount);
    network.faces.reserve(estimatedFaceCount);
    network.upperMantleLateralFaceByVoronoiEdge.assign(grid.edges.size(), invalidVoronoiEdgeIndex);
    network.upperMantleBottomRadialFaceByColumn.assign(columnCount, invalidVoronoiEdgeIndex);

    const auto shellReferenceDensity = [&](std::uint32_t cellIndex) noexcept -> double {
        if (cellIndex == 0U) {
            return states[0].densityKilogramsPerCubicMeter;
        }
        return network.shellMeanDensitiesKilogramsPerCubicMeter[fields.layerIndexByCell[cellIndex]];
    };

    const auto appendRadialFace = [&](std::uint32_t lowerCell, std::uint32_t upperCell, std::uint32_t upperLayer,
                                      double faceArea, double centerDistance) {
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
        const std::uint32_t faceIndex = static_cast<std::uint32_t>(network.faces.size());
        network.faces.push_back(ConvectionFace{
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
        if (upperLayer == upperMantleLayer) {
            const std::uint32_t columnIndex = fields.columnIndexByCell[upperCell];
            if (columnIndex < columnCount) {
                network.upperMantleBottomRadialFaceByColumn[columnIndex] = faceIndex;
            }
        }
    };

    // 1. Central core sphere (cell 0) <-> innermost column layer (layer 0).
    const double coreRadiusMeters = fields.coreInnerRadiusMeters;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t innerCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
        const double faceArea =
            world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], coreRadiusMeters);
        const double centerDistance = std::max(centroidRadiiMeters[innerCell] - 0.5 * coreRadiusMeters,
                                               0.5 * (fields.outerRadiusMeters[innerCell] - coreRadiusMeters));
        appendRadialFace(0U, innerCell, 0U, faceArea, centerDistance);
    }

    // 2. Intra-column radial faces (column, layer) <-> (column, layer + 1).
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
            const std::uint32_t lowerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const std::uint32_t upperCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
            const double faceRadius = fields.outerRadiusMeters[lowerCell];
            const double faceArea = world::radialFaceAreaSquareMeters(solidAngle, faceRadius);
            const double centerDistance = centroidRadiiMeters[upperCell] - centroidRadiiMeters[lowerCell];
            appendRadialFace(lowerCell, upperCell, layerIndex + 1U, faceArea, centerDistance);
        }
    }

    // 3. Lateral Voronoi faces (firstColumn, layer) <-> (secondColumn, layer).
    for (std::uint32_t edgeIndex = 0U; edgeIndex < static_cast<std::uint32_t>(grid.edges.size()); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double centerArcRadians =
            edge.centerArcRadians > 0.0
                ? edge.centerArcRadians
                : std::acos(std::clamp(core::computeDotProduct(grid.cellDirections[edge.firstCellIndex],
                                                               grid.cellDirections[edge.secondCellIndex]),
                                       -1.0, 1.0));
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::uint32_t firstCell = world::columnCellIndex(edge.firstCellIndex, layerIndex, radialLayerCount);
            const std::uint32_t secondCell = world::columnCellIndex(edge.secondCellIndex, layerIndex, radialLayerCount);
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
            const double faceExpansion = 0.5 * (cellThermalExpansions[firstCell] + cellThermalExpansions[secondCell]);
            const double faceDiffusivity =
                0.5 * (cellThermalDiffusivities[firstCell] + cellThermalDiffusivities[secondCell]);
            const double permeabilityScale = computeFacePermeabilityScaleSquareMeters(
                network.characteristicLengthMeters, radialSpanMeters, referenceDensity, faceGravity, faceExpansion,
                faceDiffusivity, faceViscosity, configuration.stokesDragCoefficient);
            const double mobility = permeabilityScale / faceViscosity;
            const double conductance = referenceDensity * faceArea * (mobility / centerDistance);
            const std::uint32_t faceIndex = static_cast<std::uint32_t>(network.faces.size());
            network.faces.push_back(ConvectionFace{
                .firstCellIndex = firstCell,
                .secondCellIndex = secondCell,
                .layerIndex = layerIndex,
                .voronoiEdgeIndex = edgeIndex,
                .isRadialFace = false,
                .faceAreaSquareMeters = faceArea,
                .centerDistanceMeters = centerDistance,
                .referenceDensityKilogramsPerCubicMeter = referenceDensity,
                .faceViscosityPascalSeconds = faceViscosity,
                .mobilityMetersSquaredPerPascalSecond = mobility,
                .pressureConductanceKilogramsPerPascalSecond = conductance,
                .preliminaryVelocityMetersPerSecond = 0.0,
            });
            if (layerIndex == upperMantleLayer) {
                network.upperMantleLateralFaceByVoronoiEdge[edgeIndex] = faceIndex;
            }
        }
    }

    assemblePressureProjectionOperator(network, configuration.pressureGaugeRegularization);
    return network;
}

} // namespace derivean::simulation::mantleConvection
