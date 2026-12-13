#include "matter-section/fn/ResolveContacts.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "matter-section/fn/SectionClipping.hpp"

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
