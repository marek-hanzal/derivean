#include "planet-view/fn/PlanetView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::engine::planetView {
void adjustSectionZoom(const Source& source, const View& previous, View& next) {
    if (!next.section) {
        return;
    }
    auto& section = *next.section;
    if (!next.selection || section.zoom <= 1) {
        section.offsetMeters = {};
        return;
    }
    const auto& selection = *next.selection;
    const auto radius = world::subtractVectors(selection.positionMeters, source.reference.centerOfMassMeters);
    const auto across = world::computeDotProduct(radius, section.right);
    const auto above = world::computeDotProduct(radius, section.up);
    // A cut click already lies in the viewport. Center and explicit XYZ edits can move beyond it.
    const bool cutPick = !selection.surfaceRay && selection.anchorMeters == selection.positionMeters;
    if (!cutPick && (!previous.selection || selection.positionMeters != previous.selection->positionMeters)) {
        const double factor = selection.surfaceRay ? 1 - 1 / section.zoom : 1;
        section.offsetMeters = {across * factor, above * factor};
        return;
    }
    const double previousZoom = previous.section ? std::max(previous.section->zoom, 1.) : 1;
    if (section.zoom == previousZoom) {
        return;
    }
    // Preserve (site - offset) * zoom independently along each image axis.
    const double ratio = previousZoom / section.zoom;
    section.offsetMeters.horizontal = std::lerp(across, section.offsetMeters.horizontal, ratio);
    section.offsetMeters.vertical = std::lerp(above, section.offsetMeters.vertical, ratio);
}
} // namespace derivean::engine::planetView
