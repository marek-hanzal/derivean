#include "matter-section/fn/ResolveContacts.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <unordered_set>

namespace derivean::world {
namespace {
bool overlapping(const SectionContact& first, const SectionContact& second) {
    return first.lower.horizontal < second.upper.horizontal && second.lower.horizontal < first.upper.horizontal &&
           first.lower.vertical < second.upper.vertical && second.lower.vertical < first.upper.vertical;
}

bool samePlane(const SectionContact& first, const SectionContact& second) {
    const auto& corners = first.cornersMeters;
    return std::ranges::all_of(second.cornersMeters, [&](Vector3Double vertex) {
        return std::ranges::find(corners, vertex) != corners.end() ||
               orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], vertex}) == 0;
    });
}

bool connected(const SectionContact& first, const SectionContact& second) {
    if (first.lower.horizontal > second.upper.horizontal || second.lower.horizontal > first.upper.horizontal ||
        first.lower.vertical > second.upper.vertical || second.lower.vertical > first.upper.vertical) {
        return false;
    }
    const int common = static_cast<int>(std::ranges::count_if(first.cornersMeters, [&](Vector3Double corner) {
        return std::ranges::find(second.cornersMeters, corner) != second.cornersMeters.end();
    }));
    if (common >= 2) {
        return samePlane(first, second);
    }
    if (first.requestedSide == second.requestedSide || !overlapping(first, second) || !samePlane(first, second)) {
        return false;
    }
    std::array<SectionInequality, 6> edges;
    std::ranges::copy(first.edges, edges.begin());
    std::ranges::copy(second.edges, edges.begin() + 3);
    return sectionPolygonArea(sectionFootprint(edges)) > 0;
}

// Extend across mesh edges beyond the requested rectangle. In particular,
// a crop may see only one side of the diagonal that split a planar face.
void extendSupport(const MatterSnapshot& snapshot, std::vector<Vector3Double>& corners,
                   std::unordered_set<std::uint32_t>& visited) {
    for (std::size_t start = 0; start < corners.size(); start += 3) {
        const auto first = corners[start];
        const auto second = corners[start + 1];
        const auto third = corners[start + 2];
        // Every complete edge contains at least one of the first two vertices.
        for (auto vertex : {first, second}) {
            for (auto point : candidates(snapshot, {vertex, vertex})) {
                if (visited.contains(point)) {
                    continue;
                }
                const auto& positions = snapshot.fields->extents[point].cornersMeters;
                std::array<Vector3Double, 3> face;
                std::size_t common = 0;
                for (auto position : positions) {
                    if (position == first || position == second || position == third) {
                        face[common++] = position;
                    }
                }
                if (common < 2) {
                    continue;
                }
                visited.insert(point);
                if (common == 3) {
                    continue;
                }
                for (auto position : positions) {
                    if (position != face[0] && position != face[1] &&
                        orientationSign({first, second}, {first, third}, {first, position}) == 0) {
                        face[2] = position;
                        corners.insert(corners.end(), face.begin(), face.end());
                        break;
                    }
                }
            }
        }
    }
}

// Flood through shared edges and opposing overlaps. Classify the supporting
// plane once, including vertices on the other side of a changed diagonal.
void classifySurfaces(std::span<SectionContact> surfaces, const SectionPlane& plane, const MatterSnapshot& snapshot) {
    std::vector<std::size_t> members;
    std::vector<Vector3Double> corners;
    for (std::size_t start = 0; start < surfaces.size(); ++start) {
        if (surfaces[start].group != 0) {
            continue;
        }
        members.clear();
        corners.clear();
        members.push_back(start);
        surfaces[start].group = start + 1;
        for (std::size_t next = 0; next < members.size(); ++next) {
            const auto& face = surfaces[members[next]];
            corners.insert(corners.end(), face.cornersMeters.begin(), face.cornersMeters.end());
            for (std::size_t other = start + 1; other < surfaces.size(); ++other) {
                if (surfaces[other].group == 0 && connected(face, surfaces[other])) {
                    surfaces[other].group = start + 1;
                    members.push_back(other);
                }
            }
        }
        std::unordered_set<std::uint32_t> visited;
        for (auto member : members) {
            visited.insert(surfaces[member].point);
        }
        extendSupport(snapshot, corners, visited);
        const bool eligible =
            withinContactBand(corners, plane.originMeters, plane.horizontalSpanMeters, plane.verticalSpanMeters);
        for (auto member : members) {
            auto& surface = surfaces[member];
            // If even the opposite vertex lies in the rounding band, a
            // projection can reach through the entire tetrahedron. Retain
            // the actual cut for such a thin tip.
            const auto& volume = snapshot.fields->extents[surface.point];
            surface.eligible = eligible && !withinContactBand(volume.cornersMeters, plane.originMeters,
                                                              plane.horizontalSpanMeters, plane.verticalSpanMeters);
        }
    }
}

void extractRegion(std::vector<SectionPatch>& patches, std::vector<SectionPatch>& interior, double area,
                   std::span<const SectionInequality> edges) {
    std::vector<SectionPatch> retained;
    retained.reserve(patches.size() + 1);
    for (auto& patch : patches) {
        splitSectionPatch(retained, interior, patch, area, edges);
    }
    patches.swap(retained);
}

// Near the edge of a triangular face the displaced cut can pass through
// the adjoining tetrahedron. Require a full shared face with the opposite
// owner. A common vertex on its own does not rule out a real gap.
bool adjacentVolume(const MaterialVolume& volume, const MaterialVolume& opposite) {
    return std::ranges::count_if(opposite.cornersMeters, [&](Vector3Double vertex) {
               return std::ranges::find(volume.cornersMeters, vertex) != volume.cornersMeters.end();
           }) == 3;
}

void applyInterface(SectionReading& reading, double area, const SectionContact& selected,
                    const SectionContact& opposite, std::span<const SectionContact> surfaces) {
    std::array<SectionInequality, 6> edges;
    std::ranges::copy(selected.edges, edges.begin());
    std::ranges::copy(opposite.edges, edges.begin() + 3);
    if (sectionPolygonArea(sectionFootprint(edges)) == 0) {
        return;
    }
    // Change the owner only where the original query actually found the
    // opposing material. A projected footprint alone cannot fill a gap.
    std::vector<SectionPatch> retained;
    retained.reserve(reading.patches.size() + 1);
    std::vector<SectionPatch> replacements;
    for (auto& patch : reading.patches) {
        if (patch.point != selected.point &&
            (patch.point == opposite.point ||
             adjacentVolume(reading.fields->extents[patch.point], reading.fields->extents[opposite.point]))) {
            splitSectionPatch(retained, replacements, patch, area, edges);
        } else {
            retained.push_back(std::move(patch));
        }
    }
    reading.patches.swap(retained);
    for (const auto& other : surfaces) {
        if (replacements.empty()) {
            return;
        }
        if (other.eligible && other.group != selected.group && overlapping(selected, other) &&
            overlapping(opposite, other) && !samePlane(selected, other)) {
            // Keep the true intersection where two interface bands overlap.
            extractRegion(replacements, reading.patches, area, other.edges);
        }
    }
    for (auto& replacement : replacements) {
        replacement.point = selected.point;
        reading.patches.push_back(std::move(replacement));
    }
}
} // namespace

void resolveContacts(SectionReading& reading, double area, std::span<SectionContact> surfaces,
                     const MatterSnapshot& snapshot) {
    if (std::ranges::none_of(surfaces, [](const SectionContact& face) {
            return face.requestedSide && !face.coincident;
        })) {
        return;
    }
    classifySurfaces(surfaces, reading.plane, snapshot);
    for (const auto& selected : surfaces) {
        if (!selected.eligible || !selected.requestedSide || selected.coincident) {
            continue;
        }
        for (const auto& opposite : surfaces) {
            if (opposite.eligible && !opposite.requestedSide && selected.group == opposite.group &&
                overlapping(selected, opposite)) {
                applyInterface(reading, area, selected, opposite, surfaces);
            }
        }
    }
}
} // namespace derivean::world
