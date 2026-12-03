#include "hydrology/fn/ChannelMesh.hpp"

#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>

namespace derivean::hydrology {
namespace {

// Margin for roundoff on unit great-circle plane normals.
constexpr double PlaneRoundoff = 64.0 * std::numeric_limits<double>::epsilon();

using Triangle = std::array<geometry::Vec3, 3>;

Triangle bankVertices(const Channel& channel, int side) {
    assert(side == 0 || side == 1);
    return {channel.rim[0], channel.rim[1], channel.rim[size_t(side) + 2]};
}

Triangle edgePlanes(const Triangle& triangle) {
    Triangle planes;
    for (size_t i = 0; i < planes.size(); ++i) {
        const geometry::Vec3 a = triangle[(i + 1) % 3];
        planes[i] = cross(a, triangle[(i + 2) % 3] - a);
    }
    return planes;
}

geometry::Vec3 faceNormal(const Triangle& triangle) {
    return cross(triangle[1] - triangle[0], triangle[2] - triangle[0]);
}

struct TriangleFootprint {
    Triangle vertices;
    Triangle inward{};
    bool valid{};
};

TriangleFootprint footprint(const Triangle& triangle) {
    TriangleFootprint result{triangle};
    const double orientation = dot(faceNormal(triangle), triangle[0]);
    if (orientation == 0.0 || !std::isfinite(orientation)) return result;
    result.inward = edgePlanes(triangle);
    const double sign = std::copysign(1.0, orientation);
    for (geometry::Vec3& plane : result.inward) {
        const double norm = length(plane);
        if (!(norm > 0.0)) return result;
        plane = plane * (sign / norm);
    }
    result.valid = true;
    return result;
}

double minPlaneDistance(const TriangleFootprint& triangle, geometry::Vec3 direction) {
    return std::min({dot(triangle.inward[0], direction), dot(triangle.inward[1], direction),
                     dot(triangle.inward[2], direction)});
}

bool outsideEdge(const TriangleFootprint& a, const TriangleFootprint& b, double threshold) {
    for (geometry::Vec3 plane : a.inward) {
        const auto& v = b.vertices;
        if (std::max({dot(plane, v[0]), dot(plane, v[1]), dot(plane, v[2])}) < threshold) return true;
    }
    return false;
}

bool mayIntersect(const TriangleFootprint& a, const TriangleFootprint& b, double threshold) {
    return a.valid && b.valid && !outsideEdge(a, b, threshold) && !outsideEdge(b, a, threshold);
}

bool interiorsIntersect(const TriangleFootprint& a, const TriangleFootprint& b) {
    if (!mayIntersect(a, b, PlaneRoundoff)) return false;
    geometry::Vec3 interior{};
    for (geometry::Vec3 vertex : a.vertices) {
        const double margin = minPlaneDistance(b, vertex);
        if (margin > PlaneRoundoff) return true;
        if (margin >= -PlaneRoundoff) interior = interior + vertex;
    }
    for (geometry::Vec3 vertex : b.vertices) {
        const double margin = minPlaneDistance(a, vertex);
        if (margin > PlaneRoundoff) return true;
        if (margin >= -PlaneRoundoff) interior = interior + vertex;
    }
    // The closed intersection's vertices are admitted corners and edge
    // crossings. Their sum is strictly inside both cones iff they have area.
    for (geometry::Vec3 edgeA : a.inward) {
        for (geometry::Vec3 edgeB : b.inward) {
            const geometry::Vec3 direction = cross(edgeA, edgeB);
            const double norm = length(direction);
            if (norm <= PlaneRoundoff) continue;
            const geometry::Vec3 vertex = direction * (1.0 / norm);
            for (geometry::Vec3 candidate : {vertex, -vertex})
                if (minPlaneDistance(a, candidate) >= -PlaneRoundoff &&
                    minPlaneDistance(b, candidate) >= -PlaneRoundoff)
                    interior = interior + candidate;
        }
    }
    const geometry::Vec3 witness = normalized(interior);
    return minPlaneDistance(a, witness) > PlaneRoundoff && minPlaneDistance(b, witness) > PlaneRoundoff;
}

} // namespace

void channelCoarseFaces(const grid::IcoGrid& grid, const Channel& channel,
                        std::vector<int32_t>& found, int32_t hint) {
    const std::array banks{footprint(bankVertices(channel, 0)), footprint(bankVertices(channel, 1))};
    found.clear();
    for (const auto& bank : banks) {
        if (!bank.valid) continue;
        const geometry::Vec3 centre = bank.vertices[0] + bank.vertices[1] + bank.vertices[2];
        int32_t seed = -1;
        const auto sample = grid::locateTriangle(grid, centre, hint, &seed);
        hint = sample.v[0];
        if (seed < 0) seed = grid::coarseFaceOf(grid, sample.v);
        if (found.empty() || found.front() != seed) found.push_back(seed);
    }
    // Walk the connected covering faces. Closed-set half-space tests can
    // admit an extra face but cannot drop a footprint crossing an edge.
    for (size_t i = 0; i < found.size(); ++i) {
        const int32_t face = found[i];
        const auto& v = grid.triangles[size_t(face)].v;
        for (size_t side = 0; side < v.size(); ++side) {
            const int32_t a = v[side], b = v[(side + 1) % 3];
            const auto& neighbors = grid.neighbors[size_t(a)];
            const auto slot = std::find(neighbors.begin(), neighbors.end(), b);
            assert(slot != neighbors.end());
            const auto& edge = grid.edges[size_t(grid.cellEdges[size_t(a)][size_t(slot - neighbors.begin())])];
            const int32_t next = edge.triA == face ? edge.triB : edge.triA;
            if (std::find(found.begin(), found.end(), next) != found.end()) continue;
            const auto& corners = grid.triangles[size_t(next)].v;
            const auto candidate = footprint({grid.centre[size_t(corners[0])],
                                              grid.centre[size_t(corners[1])],
                                              grid.centre[size_t(corners[2])]});
            if (mayIntersect(banks[0], candidate, -PlaneRoundoff) || mayIntersect(banks[1], candidate, -PlaneRoundoff))
                found.push_back(next);
        }
    }
    std::sort(found.begin(), found.end());
}

std::vector<int32_t> channelCoarseFaces(const grid::IcoGrid& grid, const Channel& channel, int32_t hint) {
    std::vector<int32_t> found;
    channelCoarseFaces(grid, channel, found, hint);
    return found;
}

bool channelsOverlap(const Channel& a, const Channel& b) {
    const std::array first{footprint(bankVertices(a, 0)), footprint(bankVertices(a, 1))};
    const std::array second{footprint(bankVertices(b, 0)), footprint(bankVertices(b, 1))};
    for (const auto& left : first)
        for (const auto& right : second)
            if (interiorsIntersect(left, right)) return true;
    return false;
}

} // namespace derivean::hydrology
