#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] glm::dvec2 stitchedChartVertex(glm::ivec2 vertex, glm::vec4 chunk) noexcept {
    const auto coarseEdges = static_cast<std::uint8_t>(chunk.w);
    if ((vertex.x == 0 && (coarseEdges & westCoarseEdge)) ||
        (vertex.x == cellsPerSide && (coarseEdges & eastCoarseEdge))) vertex.y -= vertex.y & 1;
    if ((vertex.y == 0 && (coarseEdges & northCoarseEdge)) ||
        (vertex.y == cellsPerSide && (coarseEdges & southCoarseEdge))) vertex.x -= vertex.x & 1;
    return glm::dvec2{chunk.x, chunk.y} + glm::dvec2{vertex} * (static_cast<double>(chunk.z) / cellsPerSide);
}

[[nodiscard]] double crossPlanar(glm::dvec2 first, glm::dvec2 second) noexcept {
    return first.x * second.y - first.y * second.x;
}

void appendWallWithinTriangle(std::vector<glm::vec4>& destination, const std::array<glm::dvec2, 3>& triangle,
    glm::dvec2 start, glm::dvec2 end, glm::dvec3 ownerPlane, double lower, double upper, double radius) {
    // Keep an edge that coincides with a tessellation edge on the owning side only.
    // A bisector just inside a tile still owns a wall across the full height of its sliver.
    if (std::ranges::none_of(triangle, [&](auto point) {
            return glm::dot(glm::dvec2{ownerPlane}, point) + ownerPlane.z < 0.0;
        })) return;
    const auto firstEdge = triangle[1] - triangle[0];
    const auto secondEdge = triangle[2] - triangle[0];
    const double area = crossPlanar(firstEdge, secondEdge);
    if (area == 0.0) return; // A stitched odd vertex can collapse a triangle.
    const auto barycentric = [&](auto point) {
        const auto relative = point - triangle[0];
        const double secondWeight = crossPlanar(relative, secondEdge) / area;
        const double thirdWeight = crossPlanar(firstEdge, relative) / area;
        return glm::dvec3{1.0 - secondWeight - thirdWeight, secondWeight, thirdWeight};
    };
    const auto firstWeights = barycentric(start);
    const auto secondWeights = barycentric(end);
    double begin = 0.0;
    double finish = 1.0;
    for (glm::length_t coordinate = 0; coordinate < 3; ++coordinate) {
        const auto first = firstWeights[coordinate];
        const auto second = secondWeights[coordinate];
        if (first < 0.0 && second < 0.0) return;
        if (first < 0.0) begin = std::max(begin, first / (first - second));
        if (second < 0.0) finish = std::min(finish, first / (first - second));
    }
    if (finish <= begin) return;

    std::array<glm::dvec3, 3> surface;
    std::array<glm::dvec3, 3> outward;
    for (std::size_t vertex = 0; vertex < triangle.size(); ++vertex) {
        const auto point = triangle[vertex];
        surface[vertex] = projectSurfaceChart(point, radius);
        outward[vertex] = glm::normalize(glm::dvec3{point.x / radius, 1.0, point.y / radius});
    }
    const auto endPoint = [&](double distance, double elevation) {
        const auto weight = firstWeights + (secondWeights - firstWeights) * distance;
        return glm::vec4{glm::vec3{weight.x * (surface[0] + outward[0] * elevation) +
            weight.y * (surface[1] + outward[1] * elevation) + weight.z * (surface[2] + outward[2] * elevation)}, static_cast<float>(elevation)};
    };
    // These are interpolated on the same triangles that draw the chunk roofs.
    // Directly projecting the clipped endpoints onto the sphere would leave gaps at coarse detail levels.
    const auto lowerStart = endPoint(begin, lower);
    const auto lowerEnd = endPoint(finish, lower);
    const auto upperStart = endPoint(begin, upper);
    const auto upperEnd = endPoint(finish, upper);
    // Discard segments that collapse at GPU precision.
    const auto upperStartPosition = glm::vec3{upperStart};
    if (upperStartPosition == glm::vec3{upperEnd} || upperStartPosition == glm::vec3{lowerStart}) return;
    destination.insert(destination.end(), {lowerStart, lowerEnd, upperStart, upperEnd});
}

} // namespace

void appendRegionalSurfaceWall(std::vector<glm::vec4>& destination, glm::vec4 chunk,
    glm::dvec2 start, glm::dvec2 end, glm::dvec3 ownerPlane, double lower, double upper, double radius) {
    const auto minimum = glm::min(start, end);
    const auto maximum = glm::max(start, end);
    const auto tileOrigin = glm::dvec2{chunk.x, chunk.y};
    const double spacing = chunk.z / cellsPerSide;
    // Include a neighbor at each end for stitched triangles spanning two cells.
    const auto first = glm::clamp(glm::ivec2(glm::floor((minimum - tileOrigin) / spacing)) - glm::ivec2{1},
        glm::ivec2{0}, glm::ivec2{cellsPerSide - 1});
    const auto last = glm::clamp(glm::ivec2(glm::floor((maximum - tileOrigin) / spacing)) + glm::ivec2{1},
        glm::ivec2{0}, glm::ivec2{cellsPerSide - 1});
    for (int south = first.y; south <= last.y; ++south) {
        for (int east = first.x; east <= last.x; ++east) {
            const auto corner = stitchedChartVertex({east, south}, chunk);
            const auto nextRow = stitchedChartVertex({east, south + 1}, chunk);
            const auto nextColumn = stitchedChartVertex({east + 1, south}, chunk);
            const auto diagonal = stitchedChartVertex({east + 1, south + 1}, chunk);
            appendWallWithinTriangle(destination, {corner, nextRow, nextColumn}, start, end, ownerPlane, lower, upper, radius);
            appendWallWithinTriangle(destination, {nextColumn, nextRow, diagonal}, start, end, ownerPlane, lower, upper, radius);
        }
    }
}

} // namespace derivean::render::world
