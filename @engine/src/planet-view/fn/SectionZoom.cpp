#include "planet-view/fn/PlanetView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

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
    // Keep an explicit depth traversal in view. An ordinary pick on the cut never moves the camera.
    if (selection.surfaceRay && previous.selection && selection.positionMeters != previous.selection->positionMeters) {
        section.offsetMeters = {across * (1 - 1 / section.zoom), above * (1 - 1 / section.zoom)};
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
