#include "globe/fn/BuildPlanetGlobeMesh.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::globe {

void buildPlanetGlobeMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& landedAnchor,
    voxel::SurfaceMeshData& meshOut
) {
    const std::uint32_t totalCellCount = planetGrid.totalCellCount;
    // Upper bound: each hexagon uses 7 vertices (1 center + 6 perimeter) and 6 triangles (18 indices).
    const std::size_t maximumVertices = static_cast<std::size_t>(totalCellCount) * 7U;
    const std::size_t maximumIndices = static_cast<std::size_t>(totalCellCount) * 18U;
    if (meshOut.vertices.size() < maximumVertices) {
        meshOut.vertices.resize(maximumVertices);
        meshOut.indices.resize(maximumIndices);
    }

    voxel::SurfaceVertex* vertexWriteCursor = meshOut.vertices.data();
    std::uint32_t* indexWriteCursor = meshOut.indices.data();
    std::uint32_t currentVertexOffset = 0U;
    std::uint32_t emittedTriangleCount = 0U;

    constexpr float radialReliefScale = 0.0045f;

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const std::uint8_t vertexCount = planetGrid.cellPolygonVertexCounts[cellIndex];
        const auto& corners = planetGrid.cellPolygonCornerDirections[cellIndex];
        const auto& centerDirection = planetGrid.cellDirections[cellIndex];

        const double depth = planetState.magmaDepthMeters[cellIndex];
        const float elevationOffsetMeters = static_cast<float>(depth - planetConfiguration.referenceMagmaDepthMeters);
        const float temperatureKelvin = static_cast<float>(planetState.temperatureKelvin[cellIndex]);

        const double inverseDepth = 1.0 / std::max(depth, 1.0e-6);
        const double velocityX = planetState.momentumComponentX[cellIndex] * inverseDepth;
        const double velocityY = planetState.momentumComponentY[cellIndex] * inverseDepth;
        const double velocityZ = planetState.momentumComponentZ[cellIndex] * inverseDepth;
        const float flowSpeed = static_cast<float>(
            std::sqrt(velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ)
        );

        const bool isLandedCell = (cellIndex == landedAnchor.hostingPlanetCellIndex);
        const float renderRadius = orbitalGlobeRenderRadius + elevationOffsetMeters * radialReliefScale + (isLandedCell ? 0.05f : 0.0f);
        const float highlightOcclusion = isLandedCell ? 1.35f : 1.0f;

        const float normalX = static_cast<float>(centerDirection.coordinateX);
        const float normalY = static_cast<float>(centerDirection.coordinateY);
        const float normalZ = static_cast<float>(centerDirection.coordinateZ);

        // Emit center vertex (cellCoordinateU = 0.5 -> interior brightness) followed by CCW Voronoi corners
        // (cellCoordinateU = 0.0 -> crisp subtle hexagonal/pentagonal Voronoi cell border).
        const std::uint32_t centerVertexIndex = currentVertexOffset;
        *vertexWriteCursor++ = voxel::SurfaceVertex{
            normalX * renderRadius,
            normalY * renderRadius,
            normalZ * renderRadius,
            normalX,
            normalY,
            normalZ,
            temperatureKelvin,
            elevationOffsetMeters,
            flowSpeed,
            highlightOcclusion,
            0.5f,
            0.5f,
        };
        currentVertexOffset += 1U;

        for (std::uint8_t cornerSlot = 0; cornerSlot < vertexCount; ++cornerSlot) {
            const auto& cornerDirection = corners[cornerSlot];
            *vertexWriteCursor++ = voxel::SurfaceVertex{
                static_cast<float>(cornerDirection.coordinateX) * renderRadius,
                static_cast<float>(cornerDirection.coordinateY) * renderRadius,
                static_cast<float>(cornerDirection.coordinateZ) * renderRadius,
                normalX,
                normalY,
                normalZ,
                temperatureKelvin,
                elevationOffsetMeters,
                flowSpeed,
                highlightOcclusion,
                0.0f,
                0.5f,
            };
        }

        for (std::uint8_t cornerSlot = 0; cornerSlot < vertexCount; ++cornerSlot) {
            const std::uint8_t nextCornerSlot = static_cast<std::uint8_t>((cornerSlot + 1U) % vertexCount);
            *indexWriteCursor++ = centerVertexIndex;
            *indexWriteCursor++ = centerVertexIndex + 1U + cornerSlot;
            *indexWriteCursor++ = centerVertexIndex + 1U + nextCornerSlot;
            emittedTriangleCount += 1U;
        }
        currentVertexOffset += vertexCount;
    }

    meshOut.activeVertexCount = currentVertexOffset;
    meshOut.activeIndexCount = static_cast<std::uint32_t>(indexWriteCursor - meshOut.indices.data());
    meshOut.emittedQuadCount = emittedTriangleCount / 2U;
}

} // namespace derivean::engine::globe
