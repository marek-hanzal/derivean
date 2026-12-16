#include "crustal-tectonics/fn/ReconstructBasalVelocities.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::crustalTectonics {

BasalVelocityReconstruction reconstructUpperMantleBasalVelocities(
    const world::MaterialFields& fields, std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;

    BasalVelocityReconstruction reconstructed{};
    reconstructed.basalVelocitiesMetersPerSecond.resize(columnCount);
    reconstructed.horizontalDivergencesPerSecond.assign(columnCount, 0.0);
    reconstructed.upperMantleRadiiMeters.assign(columnCount, 0.0);

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, radialLayerCount);
        const double radius = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[mantleCell],
                                                                    fields.outerRadiusMeters[mantleCell]);
        reconstructed.upperMantleRadiiMeters[columnIndex] = radius;
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
        core::Vector3Double tangentAccumulator{};
        double divergenceFlux = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
            const double edgeSign = static_cast<double>(grid.cellIncidentEdgeSigns[columnIndex][slot]);
            const auto& edge = grid.edges[edgeIndex];
            const double outwardSpeed = edgeSign * upperMantleEdgeVelocitiesMetersPerSecond[edgeIndex];
            const auto& outwardTangent =
                (edgeSign > 0.0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double weight = edge.edgeArcRadians * edge.centerArcRadians * outwardSpeed;
            tangentAccumulator = core::addVectors(tangentAccumulator, core::scaleVector(outwardTangent, weight));
            divergenceFlux += edge.edgeArcRadians * outwardSpeed;
        }
        if (solidAngle > 0.0) {
            reconstructed.basalVelocitiesMetersPerSecond[columnIndex] = core::projectOntoTangentPlane(
                core::scaleVector(tangentAccumulator, 0.5 / solidAngle), grid.cellDirections[columnIndex]);
            reconstructed.horizontalDivergencesPerSecond[columnIndex] =
                radius > 0.0 ? (divergenceFlux / (solidAngle * radius)) : 0.0;
        }
    }
    return reconstructed;
}

} // namespace derivean::simulation::crustalTectonics
