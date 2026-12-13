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

void applyInterface(SectionReading& reading, double area, const SectionContact& selected,
                    const SectionContact& opposite, std::span<const SectionContact> surfaces) {
    // Only the overlap of opposing faces is a shared interface. The two
    // triangulations may meet at an edge, span different areas or cross.
    std::array<SectionInequality, 6> edges;
    std::ranges::copy(selected.edges, edges.begin());
    std::ranges::copy(opposite.edges, edges.begin() + 3);
    auto polygon = sectionFootprint(edges);
    if (!(area * sectionPolygonArea(polygon) > 0)) {
        return;
    }
    // Split both the original reading and the replacement on the same
    // inequalities. Reconstructing edges from rounded polygon vertices can
    // turn a short edge around and leave the original patch underneath.
    std::vector<SectionPatch> original;
    extractRegion(reading.patches, original, area, edges);
    std::vector<SectionPatch> replacements;
    appendSectionPatch(replacements, area, selected.point, std::move(polygon));
    for (const auto& other : surfaces) {
        if (&other != &selected && &other != &opposite && overlapping(selected, other) &&
            overlapping(opposite, other) && !samePlane(selected, other)) {
            // In an ambiguous region put back the true intersection once.
            std::vector<SectionPatch> discarded;
            extractRegion(replacements, discarded, area, other.edges);
            extractRegion(original, reading.patches, area, other.edges);
        }
    }
    for (auto& replacement : replacements) {
        reading.patches.push_back(std::move(replacement));
    }
}
} // namespace

void resolveContacts(SectionReading& reading, double area, std::span<const SectionContact> surfaces) {
    for (const auto& selected : surfaces) {
        if (!selected.requestedSide || selected.coincident) {
            continue;
        }
        for (const auto& opposite : surfaces) {
            if (!opposite.requestedSide && overlapping(selected, opposite) && samePlane(selected, opposite)) {
                applyInterface(reading, area, selected, opposite, surfaces);
            }
        }
    }
}
} // namespace derivean::world
