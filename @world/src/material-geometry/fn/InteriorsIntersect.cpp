#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>

namespace derivean::world {
namespace {

bool separatedByFace(const MaterialVolume& first, const MaterialVolume& second) {
    const auto& corners = first.cornersMeters;
    int interior = orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], corners[3]});
    for (std::size_t start = 0; start < 4; ++start) {
        // A shared opposite vertex is already on the interior side of this face.
        if (std::ranges::find(second.cornersMeters, corners[(start + 3) % 4]) != second.cornersMeters.end()) {
            interior = -interior;
            continue;
        }
        const auto origin = corners[start];
        const auto next = corners[(start + 1) % 4];
        const auto last = corners[(start + 2) % 4];
        bool enters = false;
        for (const auto& position : second.cornersMeters) {
            if (position == origin || position == next || position == last) {
                continue;
            }
            if (orientationSign({origin, next}, {origin, last}, {origin, position}) == interior) {
                enters = true;
                break;
            }
        }
        if (!enters) {
            return true;
        }
        interior = -interior;
    }
    return false;
}

std::array<DirectedSegment, 6> edges(const MaterialVolume& volume) {
    std::array<DirectedSegment, 6> result;
    std::size_t next = 0;
    for (std::size_t start = 0; start < 3; ++start) {
        for (std::size_t end = start + 1; end < 4; ++end) {
            result[next++] = {volume.cornersMeters[start], volume.cornersMeters[end]};
        }
    }
    return result;
}

bool separatedAcrossEdges(const MaterialVolume& first, const MaterialVolume& second, const DirectedSegment& firstEdge,
                          const DirectedSegment& secondEdge) {
    // All cross-body differences must project in the same direction. If they all
    // vanish, the edges are parallel and supply no separating axis.
    int direction = 0;
    for (const auto& from : first.cornersMeters) {
        for (const auto& to : second.cornersMeters) {
            const int sign = orientationSign(firstEdge, secondEdge, {from, to});
            if (sign != 0) {
                if (direction == -sign) {
                    return false;
                }
                direction = sign;
            }
        }
    }
    return direction != 0;
}
} // namespace

bool interiorsIntersect(const MaterialVolume& first, const MaterialVolume& second) {
    // A separating support plane touches a face or a pair of edges (credits.md).
    if (separatedByFace(first, second) || separatedByFace(second, first)) {
        return false;
    }
    const auto secondEdges = edges(second);
    for (const auto& firstEdge : edges(first)) {
        for (const auto& secondEdge : secondEdges) {
            if (separatedAcrossEdges(first, second, firstEdge, secondEdge)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace derivean::world
