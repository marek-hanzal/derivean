#include "column-tectonics/fn/CellStrainRateTensor.hpp"

#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::columnTectonics {

std::shared_ptr<const StaticStrainRateGeometry> acquireStaticStrainRateGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<StaticStrainRateGeometry>(grid, [&]() {
        auto geometry = std::make_shared<StaticStrainRateGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t edgeCount = grid.edges.size();
        const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);
        geometry->cellStencils.resize(cellCount);
        geometry->edgeShearEntries.resize(edgeCount);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& stencil = geometry->cellStencils[cellIndex];
            const auto& normalSelf = grid.cellDirections[cellIndex];
            const auto& east = grid.cellEastTangents[cellIndex];
            const auto& north = grid.cellNorthTangents[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            stencil.neighborCount = neighborCount;

            double gramEastEast = 0.0;
            double gramEastNorth = 0.0;
            double gramNorthNorth = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& normalNeighbor = grid.cellDirections[neighborIndex];
                const double cosineAngle = core::computeDotProduct(normalSelf, normalNeighbor);
                const double displacementEast = radiusMeters * core::computeDotProduct(normalNeighbor, east);
                const double displacementNorth = radiusMeters * core::computeDotProduct(normalNeighbor, north);
                stencil.edgeIndices[slot] = edgeIndex;
                stencil.neighborIndices[slot] = neighborIndex;
                stencil.cosineAngles[slot] = cosineAngle;
                stencil.displacementEast[slot] = displacementEast;
                stencil.displacementNorth[slot] = displacementNorth;
                gramEastEast += displacementEast * displacementEast;
                gramEastNorth += displacementEast * displacementNorth;
                gramNorthNorth += displacementNorth * displacementNorth;
            }
            const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
            if (determinant > 1.0e-12) {
                stencil.unweightedValid = 1U;
                const double inverseDeterminant = 1.0 / determinant;
                const double inverseGramEastEast = gramNorthNorth * inverseDeterminant;
                const double inverseGramEastNorth = -gramEastNorth * inverseDeterminant;
                const double inverseGramNorthNorth = gramEastEast * inverseDeterminant;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double displacementEastMeters = stencil.displacementEast[slot];
                    const double displacementNorthMeters = stencil.displacementNorth[slot];
                    stencil.unweightedGradientWeightEast[slot] =
                        inverseGramEastEast * displacementEastMeters + inverseGramEastNorth * displacementNorthMeters;
                    stencil.unweightedGradientWeightNorth[slot] =
                        inverseGramEastNorth * displacementEastMeters + inverseGramNorthNorth * displacementNorthMeters;
                }
            }
        }

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            auto& entry = geometry->edgeShearEntries[edgeIndex];
            entry.outwardTangentFromFirst = edge.outwardTangentFromFirst;
            entry.outwardTangentFromSecond = edge.outwardTangentFromSecond;
            entry.inverseCenterDistanceMeters = 1.0 / std::max(edge.centerDistanceMeters, 1.0);
            entry.firstCellIndex = edge.firstCellIndex;
            entry.secondCellIndex = edge.secondCellIndex;

            const core::Vector3Double chordVector = core::subtractVectors(grid.cellDirections[edge.secondCellIndex],
                                                                          grid.cellDirections[edge.firstCellIndex]);
            const double chordLength = core::computeVectorLength(chordVector);
            if (!(chordLength > 1.0e-12)) {
                continue;
            }
            const core::Vector3Double chordMidpointSum =
                core::addVectors(grid.cellDirections[edge.firstCellIndex], grid.cellDirections[edge.secondCellIndex]);
            const double chordMidpointLength = core::computeVectorLength(chordMidpointSum);
            if (!(chordMidpointLength > 1.0e-12)) {
                continue;
            }
            const core::Vector3Double chordMidpointUnit =
                core::scaleVector(chordMidpointSum, 1.0 / chordMidpointLength);
            const core::Vector3Double edgeTangentRaw = core::computeCrossProduct(chordMidpointUnit, chordVector);
            const double edgeTangentLength = core::computeVectorLength(edgeTangentRaw);
            if (!(edgeTangentLength > 1.0e-12)) {
                continue;
            }
            const double inverseTangentialScale = 1.0 / (edgeTangentLength * radiusMeters * chordLength);
            entry.scaledEdgeTangentUnit = core::scaleVector(edgeTangentRaw, inverseTangentialScale);
            entry.inverseChordMidpointLength = 1.0 / chordMidpointLength;

            // Project unit edge normal (pointing first -> second) into each endpoint's local (East, North) frame.
            const double rawFirstEast =
                core::computeDotProduct(edge.outwardTangentFromFirst, grid.cellEastTangents[edge.firstCellIndex]);
            const double rawFirstNorth =
                core::computeDotProduct(edge.outwardTangentFromFirst, grid.cellNorthTangents[edge.firstCellIndex]);
            const double firstNorm = std::hypot(rawFirstEast, rawFirstNorth);
            const double firstNormalEast = (firstNorm > 1.0e-12) ? (rawFirstEast / firstNorm) : 1.0;
            const double firstNormalNorth = (firstNorm > 1.0e-12) ? (rawFirstNorth / firstNorm) : 0.0;
            entry.firstNormalEastSquared = firstNormalEast * firstNormalEast;
            entry.firstNormalNorthSquared = firstNormalNorth * firstNormalNorth;
            entry.firstNormalCrossProduct = firstNormalEast * firstNormalNorth;

            const double rawSecondEast =
                -core::computeDotProduct(edge.outwardTangentFromSecond, grid.cellEastTangents[edge.secondCellIndex]);
            const double rawSecondNorth =
                -core::computeDotProduct(edge.outwardTangentFromSecond, grid.cellNorthTangents[edge.secondCellIndex]);
            const double secondNorm = std::hypot(rawSecondEast, rawSecondNorth);
            const double secondNormalEast = (secondNorm > 1.0e-12) ? (rawSecondEast / secondNorm) : 1.0;
            const double secondNormalNorth = (secondNorm > 1.0e-12) ? (rawSecondNorth / secondNorm) : 0.0;
            entry.secondNormalEastSquared = secondNormalEast * secondNormalEast;
            entry.secondNormalNorthSquared = secondNormalNorth * secondNormalNorth;
            entry.secondNormalCrossProduct = secondNormalEast * secondNormalNorth;
            entry.isValid = 1U;
        }

        return geometry;
    });
}

double computeKillingInvariantEdgeStrainRatePerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
    std::span<const CellVelocityGradient2D> intactCellVelocityGradientsPerSecond, double normalStrainRatePerSecond) {
    const auto geometry = acquireStaticStrainRateGeometry(grid);
    const auto& edge = grid.edges[edgeIndex];
    return computeKillingInvariantEdgeStrainRateFast(geometry->edgeShearEntries[edgeIndex], edge.firstCellIndex,
                                                     edge.secondCellIndex, plateVelocityVectorsMetersPerSecond.data(),
                                                     intactCellVelocityGradientsPerSecond.data(),
                                                     normalStrainRatePerSecond);
}

} // namespace derivean::simulation::columnTectonics
