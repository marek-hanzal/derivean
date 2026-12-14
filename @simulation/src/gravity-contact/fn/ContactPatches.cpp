#include "gravity-contact/fn/ContactPatches.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::gravity {
namespace {
using world::Vector3Double;
using Corners = std::array<Vector3Double, 4>;

Vector3Double faceArea(const Corners& corners, std::size_t opposite) {
    const auto start = corners[(opposite + 1) % 4];
    const auto area = orientedAreaVector(subtractVectors(corners[(opposite + 2) % 4], start),
                                         subtractVectors(corners[(opposite + 3) % 4], start));
    return opposite % 2 == 0 ? area : scaleVector(area, -1.0);
}

// A projected edge cuts a triangle into a triangle and a quadrilateral.
// Preserve the fractional area of each piece, even if a vertex is on the cut.
void cut(std::vector<ContactPatch>& patches, const ContactPatch& patch, Vector3Double distances, double tolerance) {
    std::array<double, 3> values;
    std::size_t positive = 0;
    std::size_t negative = 0;
    std::size_t positives = 0;
    std::size_t negatives = 0;
    for (std::size_t index = 0; index < 3; ++index) {
        const double value = computeDotProduct(patch.vertices[index], distances);
        values[index] = std::abs(value) <= tolerance ? 0 : value;
        if (values[index] > 0) {
            positive = index;
            ++positives;
        } else if (values[index] < 0) {
            negative = index;
            ++negatives;
        }
    }
    if (!positives || !negatives) {
        patches.push_back(patch);
        return;
    }
    const auto origin = positives == 1 ? positive : negative;
    const auto left = (origin + 1) % 3;
    const auto right = (origin + 2) % 3;
    const auto& vertices = patch.vertices;
    const auto crossing = [&](std::size_t index) {
        const double weight = values[origin] / (values[origin] - values[index]);
        const auto edge = subtractVectors(vertices[index], vertices[origin]);
        return std::pair{addVectors(vertices[origin], scaleVector(edge, weight)), weight};
    };
    const auto [first, along] = crossing(left);
    const auto [second, across] = crossing(right);
    const auto append = [&](Vector3Double start, Vector3Double middle, Vector3Double end, double fraction) {
        if (fraction > 0) {
            patches.push_back({{start, middle, end}, patch.depth, patch.rim, fraction * patch.fraction});
        }
    };
    append(vertices[origin], first, second, along * across);
    append(vertices[left], vertices[right], first, 1 - along);
    append(vertices[right], first, second, along * (1 - across));
}

void splitAtEdges(std::vector<ContactPatch>& result, const ContactPatch& initial, const Corners& source,
                  Vector3Double direction, double tolerance) {
    std::vector<ContactPatch> patches{initial};
    std::vector<ContactPatch> next;
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = first + 1; second < 4; ++second) {
            const auto edge = subtractVectors(source[second], source[first]);
            const auto projected = orientedAreaVector(edge, direction);
            // An edge parallel to the depth axis projects to a point. A rotation
            // can leave a rounding residual whose direction defines no stable cut.
            if (computeVectorLength(projected) <= tolerance) {
                continue;
            }
            const auto normal = normalizeVector(projected);
            const auto distance = [&](Vector3Double vertex) {
                return computeDotProduct(normal, subtractVectors(vertex, source[first]));
            };
            const Vector3Double distances{distance(initial.depth[0]), distance(initial.rim[0]),
                                          distance(initial.rim[1])};
            next.clear();
            for (const auto& patch : patches) {
                cut(next, patch, distances, tolerance);
            }
            next.swap(patches);
        }
    }
    result.insert(result.end(), patches.begin(), patches.end());
}
} // namespace

std::optional<PlateGeometry> plateGeometry(const GravityBody& body) {
    const auto& corners = body.centeredVolume.cornersMeters;
    const double areaScale = body.radiusMeters * body.radiusMeters;
    double largest = 0;
    Vector3Double direction{};
    for (std::size_t index = 0; index < 4; ++index) {
        const auto area = scaleVector(faceArea(corners, index), 1 / areaScale);
        const double magnitude = computeVectorLength(area);
        if (magnitude > largest) {
            largest = magnitude;
            direction = area;
        }
    }
    const double thickness = 6 * materialVolumeCubicMeters(body.centeredVolume) / areaScale / largest;
    if (largest < 0.125 || !(thickness <= body.radiusMeters / 32)) {
        return std::nullopt;
    }
    // A short bevel can simplify the projection even when it points far from the face normal.
    const auto normal = normalizeVector(direction);
    double shortest = 2 * thickness;
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = first + 1; second < 4; ++second) {
            const auto edge = subtractVectors(corners[second], corners[first]);
            const double length = computeVectorLength(edge);
            if (length < shortest) {
                direction = edge;
                shortest = length;
            }
        }
    }
    return PlateGeometry{normal, normalizeVector(direction), thickness};
}

std::vector<ContactPatch> contactPatches(const GravityBody& target, const GravityBody& source,
                                         Vector3Double direction) {
    const auto& corners = target.centeredVolume.cornersMeters;
    auto projected = source.centeredVolume.cornersMeters;
    const auto offset = subtractVectors(source.centroidMeters, target.centroidMeters);
    for (auto& vertex : projected) {
        vertex = addVectors(vertex, offset);
    }
    // The signed areas are a null vector of the projected barycentric map.
    // Its two signs give endpoints that coincide in projection (docs/gravity-contact.md).
    std::array<double, 4> areas{};
    std::array<double, 2> totals{};
    std::array<Vector3Double, 2> depth{};
    const double tolerance = 64 * std::numeric_limits<double>::epsilon();
    for (std::size_t index = 0; index < 4; ++index) {
        const double area =
            computeDotProduct(faceArea(corners, index), direction) / (target.radiusMeters * target.radiusMeters);
        if (std::abs(area) <= tolerance) {
            continue;
        }
        const unsigned side = area > 0 ? 1 : 0;
        areas[index] = area;
        totals[side] += std::abs(area);
        depth[side] = addVectors(depth[side], scaleVector(corners[index], std::abs(area)));
    }
    for (unsigned side : {0, 1}) {
        if (!(totals[side] > 0)) {
            return {};
        }
        depth[side] = scaleVector(depth[side], 1 / totals[side]);
    }
    std::vector<ContactPatch> result;
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = 0; second < 4; ++second) {
            if (!(areas[first] < 0 && areas[second] > 0)) {
                continue;
            }
            std::array<Vector3Double, 2> rim{};
            std::size_t next = 0;
            for (std::size_t index = 0; index < 4; ++index) {
                if (index != first && index != second) {
                    rim[next++] = corners[index];
                }
            }
            const double fraction = (-areas[first] / totals[0]) * (areas[second] / totals[1]);
            const ContactPatch patch{{Vector3Double{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, depth, rim, fraction};
            splitAtEdges(result, patch, projected, direction, tolerance * (target.radiusMeters + source.radiusMeters));
        }
    }
    return result;
}
} // namespace derivean::simulation::gravity
