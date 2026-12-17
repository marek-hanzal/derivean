#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>

namespace derivean::simulation::crustalSurface {

std::shared_ptr<const ThinShellMeshTopology> acquireThinShellMeshTopology(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid) {
    static std::mutex cacheMutex;
    static std::array<std::shared_ptr<const ThinShellMeshTopology>,
                      world::voronoiSphere::maximumPlanetarySubdivisionLevel + 1U>
        cachedTopologies{};

    const std::uint32_t level = surfaceGrid.subdivisionLevel;
    if (level <= world::voronoiSphere::maximumPlanetarySubdivisionLevel) {
        const std::lock_guard lock{cacheMutex};
        if (cachedTopologies[level] && cachedTopologies[level]->cellCount == surfaceGrid.totalCellCount) {
            return cachedTopologies[level];
        }
    }

    auto topology = std::make_shared<ThinShellMeshTopology>();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    topology->subdivisionLevel = level;
    topology->cellCount = cellCount;
    topology->rowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
    topology->neighborCells.reserve(surfaceGrid.edges.size() * 2U);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        topology->rowOffsets[cellIndex] = topology->neighborCells.size();
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
        std::array<std::uint32_t, 6> sortedNeighbors{};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            sortedNeighbors[slot] = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        }
        std::sort(sortedNeighbors.begin(), sortedNeighbors.begin() + neighborCount);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            topology->neighborCells.push_back(sortedNeighbors[slot]);
        }
    }
    topology->rowOffsets[cellCount] = topology->neighborCells.size();

    topology->cellIncidentTriangleCounts.assign(cellCount, 0U);
    topology->cellIncidentTriangles.assign(cellCount, {0U, 0U, 0U, 0U, 0U, 0U});
    topology->cellIncidentLocalVertices.assign(cellCount, {0U, 0U, 0U, 0U, 0U, 0U});
    topology->cellIncidentOffDiagonalSlots.assign(cellCount, {});
    const std::uint32_t triangleCount = static_cast<std::uint32_t>(surfaceGrid.triangles.size());
    topology->triangleFrames.resize(triangleCount);
    for (std::uint32_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        topology->triangleFrames[triangleIndex] = computeFlatChordTriangleFrame(surfaceGrid, triangleIndex);
        const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
        for (std::uint8_t localVertex = 0U; localVertex < 3U; ++localVertex) {
            const std::uint32_t vertexCell = vertices[localVertex];
            const std::uint8_t count = topology->cellIncidentTriangleCounts[vertexCell];
            if (count < 6U) {
                topology->cellIncidentTriangles[vertexCell][count] = triangleIndex;
                topology->cellIncidentLocalVertices[vertexCell][count] = localVertex;
                const std::size_t rowBegin = topology->rowOffsets[vertexCell];
                const std::size_t rowEnd = topology->rowOffsets[static_cast<std::size_t>(vertexCell) + 1U];
                const std::array<std::uint32_t, 2> otherNeighbors{
                    vertices[(localVertex + 1U) % 3U],
                    vertices[(localVertex + 2U) % 3U],
                };
                for (std::size_t otherIndex = 0U; otherIndex < 2U; ++otherIndex) {
                    std::uint32_t foundSlot = static_cast<std::uint32_t>(rowEnd);
                    for (std::size_t edgeSlot = rowBegin; edgeSlot < rowEnd; ++edgeSlot) {
                        if (topology->neighborCells[edgeSlot] == otherNeighbors[otherIndex]) {
                            foundSlot = static_cast<std::uint32_t>(edgeSlot);
                            break;
                        }
                    }
                    topology->cellIncidentOffDiagonalSlots[vertexCell][count][otherIndex] = foundSlot;
                }
                topology->cellIncidentTriangleCounts[vertexCell] = static_cast<std::uint8_t>(count + 1U);
            }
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

FlatChordTriangleFrame computeFlatChordTriangleFrame(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     std::uint32_t triangleIndex) noexcept {
    FlatChordTriangleFrame frame{};
    const auto& triangle = surfaceGrid.triangles[triangleIndex];
    const auto& directionZero = surfaceGrid.cellDirections[triangle.vertexIndices[0]];
    const auto& directionOne = surfaceGrid.cellDirections[triangle.vertexIndices[1]];
    const auto& directionTwo = surfaceGrid.cellDirections[triangle.vertexIndices[2]];

    const core::Vector3Double chordZeroToOne = core::subtractVectors(directionOne, directionZero);
    const core::Vector3Double chordZeroToTwo = core::subtractVectors(directionTwo, directionZero);
    const double edgeLengthZeroToOne = core::computeVectorLength(chordZeroToOne);
    if (!(edgeLengthZeroToOne > 0.0)) {
        return frame;
    }
    const core::Vector3Double basisAxisU = core::scaleVector(chordZeroToOne, 1.0 / edgeLengthZeroToOne);
    core::Vector3Double triangleNormal = core::computeCrossProduct(chordZeroToOne, chordZeroToTwo);
    const double doubleArea = core::computeVectorLength(triangleNormal);
    if (!(doubleArea > 0.0)) {
        return frame;
    }
    if (core::computeDotProduct(triangleNormal, directionZero) < 0.0) {
        triangleNormal = core::scaleVector(triangleNormal, -1.0);
    }
    const core::Vector3Double unitTriangleNormal = core::scaleVector(triangleNormal, 1.0 / doubleArea);
    const core::Vector3Double basisAxisW = core::computeCrossProduct(unitTriangleNormal, basisAxisU);

    const double coordinateOneU = edgeLengthZeroToOne;
    const double coordinateTwoU = core::computeDotProduct(chordZeroToTwo, basisAxisU);
    const double coordinateTwoW = core::computeDotProduct(chordZeroToTwo, basisAxisW);
    const double signedDoubleArea = coordinateOneU * coordinateTwoW;
    if (std::abs(signedDoubleArea) <= 1.0e-18) {
        return frame;
    }
    const double inverseDoubleArea = 1.0 / signedDoubleArea;
    frame.unitSphereArea = 0.5 * std::abs(signedDoubleArea);
    frame.gradientAlongAxisU = {-coordinateTwoW * inverseDoubleArea, coordinateTwoW * inverseDoubleArea, 0.0};
    frame.gradientAlongAxisW = {(coordinateTwoU - coordinateOneU) * inverseDoubleArea,
                                -coordinateTwoU * inverseDoubleArea, coordinateOneU * inverseDoubleArea};

    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
        const std::uint32_t cellIndex = triangle.vertexIndices[localVertex];
        const auto& eastTangent = surfaceGrid.cellEastTangents[cellIndex];
        const auto& northTangent = surfaceGrid.cellNorthTangents[cellIndex];
        frame.tangentProjectionMatrices[localVertex] = {
            core::computeDotProduct(basisAxisU, eastTangent),
            core::computeDotProduct(basisAxisU, northTangent),
            core::computeDotProduct(basisAxisW, eastTangent),
            core::computeDotProduct(basisAxisW, northTangent),
        };
    }
    frame.valid = true;
    return frame;
}

std::array<double, 6> buildVertexStrainMatrix(const FlatChordTriangleFrame& frame, std::size_t localVertex) noexcept {
    const double gradientU = frame.gradientAlongAxisU[localVertex];
    const double gradientW = frame.gradientAlongAxisW[localVertex];
    const auto& projection = frame.tangentProjectionMatrices[localVertex];
    return {
        gradientU * projection[0],
        gradientU * projection[1],
        gradientW * projection[2],
        gradientW * projection[3],
        gradientW * projection[0] + gradientU * projection[2],
        gradientW * projection[1] + gradientU * projection[3],
    };
}

sphericalMultigrid::Block2x2 computeSymmetricThinSheetBlock(const std::array<double, 6>& strainMatrixP,
                                                            const std::array<double, 6>& strainMatrixQ,
                                                            double stiffnessScale, double stabilizationScale) noexcept {
    sphericalMultigrid::Block2x2 block{};
    for (std::size_t rowComponent = 0U; rowComponent < 2U; ++rowComponent) {
        const double entryP0 = strainMatrixP[rowComponent];
        const double entryP1 = strainMatrixP[2U + rowComponent];
        const double entryP2 = strainMatrixP[4U + rowComponent];
        const double divergenceP = entryP0 + entryP1;
        for (std::size_t columnComponent = 0U; columnComponent < 2U; ++columnComponent) {
            const double entryQ0 = strainMatrixQ[columnComponent];
            const double entryQ1 = strainMatrixQ[2U + columnComponent];
            const double entryQ2 = strainMatrixQ[4U + columnComponent];
            const double divergenceQ = entryQ0 + entryQ1;
            const double symmetricInnerProduct = 2.0 * (entryP0 * entryQ0 + entryP1 * entryQ1) +
                                                 (entryP0 * entryQ1 + entryP1 * entryQ0) + 0.5 * (entryP2 * entryQ2);
            block[2U * rowComponent + columnComponent] =
                stiffnessScale * symmetricInnerProduct + stabilizationScale * (divergenceP * divergenceQ);
        }
    }
    return block;
}

} // namespace derivean::simulation::crustalSurface
