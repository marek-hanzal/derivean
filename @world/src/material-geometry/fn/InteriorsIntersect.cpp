#include "material-geometry/fn/BoxBounds.hpp"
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

bool separatedByBoxEdge(const MaterialVolume& volume, SpaceBox box) {
    for (const auto& edge : edges(volume)) {
        for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
            const auto across = coordinateAxes[(axis + 1) % coordinateAxes.size()];
            const auto up = coordinateAxes[(axis + 2) % coordinateAxes.size()];
            const auto& [start, end] = edge;
            // Box direction crossed with the material edge has normal components
            // (-edgeUp, edgeAcross) in this cyclic basis. Coordinate axes were tested by the bounds.
            if (start.*across == end.*across || start.*up == end.*up) {
                continue;
            }
            const auto coordinate = coordinateAxes[axis];
            Vector3Double unitDirection{};
            unitDirection.*coordinate = 1;
            auto projectedEdge = edge;
            projectedEdge[0].*coordinate = projectedEdge[1].*coordinate = 0;
            auto minimum = box.lowerMeters;
            auto maximum = box.upperMeters;
            if (end.*up > start.*up) {
                std::swap(minimum.*across, maximum.*across);
            }
            if (end.*across < start.*across) {
                std::swap(minimum.*up, maximum.*up);
            }
            bool below = true;
            bool above = true;
            for (auto corner : volume.cornersMeters) {
                // The eliminated coordinate has no influence on the determinant or its scale.
                minimum.*coordinate = maximum.*coordinate = corner.*coordinate;
                below =
                    below && orientationSign({Vector3Double{}, unitDirection}, projectedEdge, {minimum, corner}) <= 0;
                above =
                    above && orientationSign({Vector3Double{}, unitDirection}, projectedEdge, {maximum, corner}) >= 0;
                if (!below && !above) {
                    break;
                }
            }
            if (below || above) {
                return true;
            }
        }
    }
    return false;
}
} // namespace derivean::world
