#include "gpu/fn/BuildGpuPlanetGlobeVertices.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::engine::gpu {

namespace {

constexpr float halfTurnRadians = std::numbers::pi_v<float>;
constexpr float quarterTurnRadians = halfTurnRadians * 0.5f;
constexpr float fullTurnRadians = halfTurnRadians * 2.0f;

float unwrapLongitudeNear(float longitudeRadians, float referenceLongitudeRadians) noexcept {
    const float difference = longitudeRadians - referenceLongitudeRadians;
    if (difference > halfTurnRadians) {
        return longitudeRadians - fullTurnRadians;
    }
    if (difference < -halfTurnRadians) {
        return longitudeRadians + fullTurnRadians;
    }
    return longitudeRadians;
}

} // namespace

std::vector<GpuPlanetGlobeVertex> buildGpuPlanetGlobeVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
) {
    std::vector<GpuPlanetGlobeVertex> verticesByCell;
    verticesByCell.reserve(planetGrid.cellDirections.size());
    std::size_t polarCapVertexCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < planetGrid.cellDirections.size(); ++cellIndex) {
        const auto& direction = planetGrid.cellDirections[cellIndex];
        const double horizontalLength = std::hypot(direction.coordinateX, direction.coordinateZ);
        // The symmetric grid contains both poles. Allow one unit-scale float epsilon for
        // symmetry roundoff. Unlike acos/asin of Y, this resolves the colatitude directly.
        const bool atPole = horizontalLength <= std::numeric_limits<float>::epsilon();
        if (atPole) {
            polarCapVertexCount += 3U * planetGrid.cellPolygonVertexCounts[cellIndex];
        }
        verticesByCell.push_back(GpuPlanetGlobeVertex{
            .directionX = static_cast<float>(direction.coordinateX),
            .directionY = static_cast<float>(direction.coordinateY),
            .directionZ = static_cast<float>(direction.coordinateZ),
            .flatMapLongitudeRadians = atPole ? 0.0f : static_cast<float>(
                std::atan2(-direction.coordinateZ, direction.coordinateX)
            ),
            .flatMapLatitudeRadians = atPole ? std::copysign(quarterTurnRadians, static_cast<float>(direction.coordinateY))
                : static_cast<float>(std::atan2(direction.coordinateY, horizontalLength)),
            .cellIndex = cellIndex,
        });
    }

    std::vector<GpuPlanetGlobeVertex> vertices;
    vertices.reserve(planetGrid.triangles.size() * 3U + polarCapVertexCount);
    std::vector<GpuPlanetGlobeVertex> polarCapVertices;
    polarCapVertices.reserve(polarCapVertexCount);
    for (const auto& triangle : planetGrid.triangles) {
        auto orderedIndices = triangle.vertexIndices;
        const auto& firstDirection = planetGrid.cellDirections[orderedIndices[0]];
        const auto firstEdge = simulation::math::subtractVectors(planetGrid.cellDirections[orderedIndices[1]], firstDirection);
        const auto secondEdge = simulation::math::subtractVectors(planetGrid.cellDirections[orderedIndices[2]], firstDirection);
        if (simulation::math::computeDotProduct(
                simulation::math::computeCrossProduct(firstEdge, secondEdge), firstDirection
            ) < 0.0) {
            std::swap(orderedIndices[1], orderedIndices[2]);
        }

        std::array corners{
            verticesByCell[orderedIndices[0]], verticesByCell[orderedIndices[1]], verticesByCell[orderedIndices[2]],
        };
        // Both projected halves of a polar face use the original spherical face for shading.
        for (std::uint32_t cornerIndex = 0U; cornerIndex < corners.size(); ++cornerIndex) {
            corners[cornerIndex].sourceTriangleFirstVertex = static_cast<std::uint32_t>(vertices.size());
            corners[cornerIndex].sourceTriangleCorner = cornerIndex;
        }
        const auto pole = std::find_if(corners.begin(), corners.end(), [](const GpuPlanetGlobeVertex& vertex) {
            return std::abs(vertex.flatMapLatitudeRadians) == quarterTurnRadians;
        });
        if (pole != corners.end()) {
            const auto poleIndex = static_cast<std::size_t>(pole - corners.begin());
            const auto& firstNeighbor = corners[(poleIndex + 1U) % corners.size()];
            auto& secondNeighbor = corners[(poleIndex + 2U) % corners.size()];
            secondNeighbor.flatMapLongitudeRadians = unwrapLongitudeNear(
                secondNeighbor.flatMapLongitudeRadians, firstNeighbor.flatMapLongitudeRadians
            );
            // A pole is a line in this projection. Stretch its edge between the two neighbor
            // longitudes to fill the quad, keeping both polar corners attached to the same cell.
            pole->flatMapLongitudeRadians = firstNeighbor.flatMapLongitudeRadians;
            auto farPole = *pole;
            farPole.flatMapLongitudeRadians = secondNeighbor.flatMapLongitudeRadians;
            polarCapVertices.insert(polarCapVertices.end(), {*pole, secondNeighbor, farPole});
        } else {
            for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
                auto& cornerLongitude = corners[cornerIndex].flatMapLongitudeRadians;
                cornerLongitude = unwrapLongitudeNear(cornerLongitude, corners.front().flatMapLongitudeRadians);
            }
        }
        vertices.insert(vertices.end(), corners.begin(), corners.end());
    }
    vertices.insert(vertices.end(), polarCapVertices.begin(), polarCapVertices.end());
    return vertices;
}

} // namespace derivean::engine::gpu
