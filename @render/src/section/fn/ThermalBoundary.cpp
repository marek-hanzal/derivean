#include "section/fn/ThermalBoundary.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "matter-section/fn/SectionPassages.hpp"
#include <map>
#include <tuple>

namespace derivean::render {
namespace {
using Corners = std::array<world::Vector3Double, 3>;

std::vector<SurfaceTriangle> unpairedFaces(const world::MaterialFields& fields) {
    // S01 supplies the same ordered corners on either side. Its non-overlap invariant permits at most two owners.
    const auto less = [](const Corners& first, const Corners& second) {
        const auto coordinates = [](const auto& corner) {
            return std::tie(corner.coordinateX, corner.coordinateY, corner.coordinateZ);
        };
        return std::ranges::lexicographical_compare(first, second, std::ranges::less{}, coordinates, coordinates);
    };
    std::map<Corners, std::pair<std::uint32_t, world::Vector3Double>, decltype(less)> pending;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        for (const auto& face : world::volumePlanes(fields.extents[point])) {
            const auto [entry, first] = pending.try_emplace(face.cornersMeters, point, face.inward);
            if (!first) {
                pending.erase(entry);
            }
        }
    }
    std::vector<SurfaceTriangle> unmatched;
    unmatched.reserve(pending.size());
    for (const auto& [corners, owner] : pending) {
        unmatched.push_back({owner.first, corners, world::scaleVector(owner.second, -1)});
    }
    return unmatched;
}

bool oppositeContact(const SurfaceTriangle& first, const SurfaceTriangle& second) {
    const auto& corners = first.cornersMeters;
    const auto& other = second.cornersMeters;
    if (other.back().coordinateX < corners.front().coordinateX ||
        world::computeDotProduct(first.outward, second.outward) >= 0) {
        return false;
    }
    // A real gap, however thin, must survive. Do not match by approximate normals or a distance tolerance.
    return std::ranges::all_of(other, [&](auto vertex) {
        return world::orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], vertex}) == 0;
    });
}

void expose(std::vector<SurfaceTriangle>& triangles, const SurfaceTriangle& face,
            std::span<const SurfaceTriangle> candidates) {
    const auto& corners = face.cornersMeters;
    // Use this triangle's barycentric plane for the S01 polygon difference. A neighbour can cover a fraction
    // of the face or tile it with a different diagonal. Keep each uncovered portion with its original material.
    const world::SectionPlane plane{corners[0], world::subtractVectors(corners[1], corners[0]),
                                    world::subtractVectors(corners[2], corners[0])};
    std::vector<world::SectionPatch> visible;
    for (const auto& other : candidates) {
        if (other.cornersMeters.front().coordinateX > corners.back().coordinateX) {
            break;
        }
        if (!oppositeContact(face, other)) {
            continue;
        }
        if (visible.empty()) {
            visible.push_back({face.point, {{0, 0}, {1, 0}, {0, 1}}, 0.5});
        }
        std::array<world::SectionInequality, 3> edges;
        const auto movement = world::sectionDirection(face.outward, true);
        for (std::size_t edge = 0; edge < edges.size(); ++edge) {
            edges[edge] = world::projectedEdge(other.cornersMeters, edge, plane.originMeters,
                                               plane.horizontalSpanMeters, plane.verticalSpanMeters, movement);
        }
        std::vector<world::SectionPatch> outside, inside;
        for (auto& patch : visible) {
            world::splitSectionPatch(outside, inside, patch, 1, edges);
        }
        if (outside.empty()) {
            return;
        }
        visible = std::move(outside);
    }
    if (visible.empty()) {
        triangles.push_back(face);
        return;
    }
    for (const auto& patch : visible) {
        const auto& polygon = patch.polygon;
        for (std::size_t corner = 2; corner < polygon.size(); ++corner) {
            triangles.push_back(
                {face.point,
                 {world::sectionPosition(plane, polygon[0]), world::sectionPosition(plane, polygon[corner - 1]),
                  world::sectionPosition(plane, polygon[corner])},
                 face.outward});
        }
    }
}
} // namespace

ThermalBoundary thermalBoundary(const std::shared_ptr<const world::MaterialFields>& fields) {
    ThermalBoundary boundary{fields, {}};
    const auto candidates = unpairedFaces(*fields);
    boundary.triangles.reserve(candidates.size());
    for (const auto& face : candidates) {
        expose(boundary.triangles, face, candidates);
    }
    return boundary;
}
} // namespace derivean::render
