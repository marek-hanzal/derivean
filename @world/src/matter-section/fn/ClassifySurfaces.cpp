#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ResolveContacts.hpp"
#include "matter-section/fn/SectionPassages.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <unordered_map>
#include <unordered_set>

namespace derivean::world {
constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};

std::optional<FaceCorners> coplanarFace(const FaceCorners& reference, const MaterialVolume& volume) {
    FaceCorners face;
    std::size_t count = 0;
    for (auto vertex : volume.cornersMeters) {
        if (std::ranges::find(reference, vertex) != reference.end() ||
            orientationSign({reference[0], reference[1]}, {reference[0], reference[2]}, {reference[0], vertex}) == 0) {
            face[count++] = vertex;
            // A valid tetrahedron has at most three vertices on a plane.
            if (count == 3) {
                return face;
            }
        }
    }
    return std::nullopt;
}

namespace {
bool sharedLength(Vector3Double first, Vector3Double second, Vector3Double start, Vector3Double end) {
    for (auto coordinate : coordinates) {
        if (first.*coordinate != second.*coordinate) {
            const auto [lower, upper] = std::minmax(first.*coordinate, second.*coordinate);
            const auto [left, right] = std::minmax(start.*coordinate, end.*coordinate);
            return lower < right && left < upper;
        }
    }
    return false;
}

// A supporting edge separates two coplanar triangles if the other triangle
// lies entirely outside and touches at most one point. Include partial edges
// at a T-junction even when neither endpoint is a common vertex.
bool separates(const FaceCorners& face, const FaceCorners& other, Vector3Double normal) {
    for (std::size_t index = 0; index < 3; ++index) {
        const auto first = face[index];
        const auto second = face[(index + 1) % 3];
        const auto side = [&](Vector3Double vertex) {
            return orientationSign({first, second}, {first, vertex}, {Vector3Double{}, normal});
        };
        const int inward = side(face[(index + 2) % 3]);
        bool enters = false;
        std::optional<Vector3Double> contact;
        for (auto vertex : other) {
            const auto sign = side(vertex);
            if (sign == inward) {
                enters = true;
                break;
            }
            if (sign == 0) {
                if (contact && sharedLength(first, second, *contact, vertex)) {
                    enters = true;
                    break;
                }
                contact = vertex;
            }
        }
        if (!enters) {
            return true;
        }
    }
    return false;
}

bool connected(const FaceCorners& face, const FaceCorners& other, Vector3Double normal) {
    if (std::ranges::count_if(face, [&](Vector3Double vertex) {
            return std::ranges::find(other, vertex) != other.end();
        }) >= 2) {
        return true;
    }
    return !separates(face, other, normal) && !separates(other, face, normal);
}

} // namespace

SpaceBox closedFaceBounds(const FaceCorners& face, SpaceBox coverage) {
    // The index normally excludes upper boundaries. Include owners on
    // either side of the triangle's bounding box for this adjacency query.
    auto bounds = volumeBounds({{face[0], face[1], face[2], face[0]}});
    for (auto coordinate : coordinates) {
        bounds.lowerMeters.*coordinate =
            std::nextafter(bounds.lowerMeters.*coordinate, coverage.lowerMeters.*coordinate);
        bounds.upperMeters.*coordinate =
            std::nextafter(bounds.upperMeters.*coordinate, coverage.upperMeters.*coordinate);
    }
    return bounds;
}

void classifySurfaces(std::span<SectionContact> surfaces, const SectionPlane& plane, const MatterSnapshot& snapshot) {
    const auto normal = orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    std::vector<Vector3Double> corners;
    for (std::size_t start = 0; start < surfaces.size(); ++start) {
        const auto& seed = surfaces[start];
        if (seed.group != 0) {
            continue;
        }
        // Traverse in world coordinates. A crop can hide the joint or the
        // extreme vertex that determines the rounding band for this plane.
        std::unordered_set<std::uint32_t> members{seed.point};
        std::unordered_map<std::uint32_t, std::optional<FaceCorners>> examined;
        corners.assign(seed.cornersMeters.begin(), seed.cornersMeters.end());
        for (std::size_t index = 0; index < corners.size(); index += 3) {
            const FaceCorners face{corners[index], corners[index + 1], corners[index + 2]};
            for (auto point : candidates(snapshot, closedFaceBounds(face, snapshot.layout.coverage))) {
                if (members.contains(point)) {
                    continue;
                }
                auto [entry, inserted] = examined.try_emplace(point);
                if (inserted) {
                    entry->second = coplanarFace(seed.cornersMeters, snapshot.fields->extents[point]);
                }
                const auto& other = entry->second;
                if (other && connected(face, *other, normal)) {
                    members.insert(point);
                    corners.insert(corners.end(), other->begin(), other->end());
                }
            }
        }
        const bool eligible =
            withinContactBand(corners, plane.originMeters, plane.horizontalSpanMeters, plane.verticalSpanMeters);
        for (auto& surface : surfaces.subspan(start)) {
            if (surface.group != 0 || !members.contains(surface.point)) {
                continue;
            }
            surface.group = start + 1;
            // If even the opposite vertex lies in the rounding band, a
            // projection can reach through the entire tetrahedron. Retain
            // the actual cut for such a thin tip.
            const auto& volume = snapshot.fields->extents[surface.point];
            surface.eligible = eligible && !withinContactBand(volume.cornersMeters, plane.originMeters,
                                                              plane.horizontalSpanMeters, plane.verticalSpanMeters);
        }
    }
}
} // namespace derivean::world
