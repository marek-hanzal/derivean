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

void removeRegion(std::vector<SectionPatch>& patches, double area, std::span<const SectionInequality> edges) {
    std::vector<SectionPatch> retained;
    retained.reserve(patches.size() + 1);
    for (auto& patch : patches) {
        subtractSectionContact(retained, patch, area, edges);
    }
    patches.swap(retained);
}

std::vector<SectionInequality> boundaryOf(const SectionPolygon& polygon) {
    // All clipping operations preserve the counterclockwise order of the unit square.
    std::vector<SectionInequality> edges;
    auto previous = polygon.back();
    for (auto current : polygon) {
        const double horizontal = previous.vertical - current.vertical;
        const double vertical = current.horizontal - previous.horizontal;
        if (horizontal != 0 || vertical != 0) {
            edges.push_back(
                {-horizontal * previous.horizontal - vertical * previous.vertical, horizontal, vertical, 0});
        }
        previous = current;
    }
    return edges;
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
    // A second nearby plane makes snapping ambiguous. Keep the actual
    // intersection there, regardless of inventory order or requested side.
    std::vector<SectionPatch> replacements;
    appendSectionPatch(replacements, area, selected.point, std::move(polygon));
    bool trimmed = false;
    for (const auto& other : surfaces) {
        if (&other != &selected && &other != &opposite && overlapping(selected, other) &&
            overlapping(opposite, other) && !samePlane(selected, other)) {
            removeRegion(replacements, area, other.edges);
            if (replacements.empty()) {
                return;
            }
            trimmed = true;
        }
    }
    if (!trimmed) {
        removeRegion(reading.patches, area, edges);
        reading.patches.push_back(std::move(replacements.front()));
        return;
    }
    for (auto& replacement : replacements) {
        removeRegion(reading.patches, area, boundaryOf(replacement.polygon));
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
