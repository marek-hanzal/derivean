#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/fn/SectionClipping.hpp"

namespace derivean::world {
std::expected<SectionReading, std::string> clipSection(const SectionReading& source, SectionCoordinate lower,
                                                       SectionCoordinate upper) {
    const auto valid = [](double start, double end) {
        return 0 <= start && start < end && end <= 1;
    };
    if (!source.fields || !valid(lower.horizontal, upper.horizontal) || !valid(lower.vertical, upper.vertical)) {
        return std::unexpected("section clipping requires a reading and a positive window inside the unit square");
    }
    const auto& plane = source.plane;
    const double area = computeVectorLength(orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters));
    SectionReading result{source.fields, plane, {}};
    for (const auto& patch : source.patches) {
        auto polygon = clipSectionPolygon(patch.polygon, {-lower.horizontal, 1, 0, 0});
        polygon = clipSectionPolygon(polygon, {upper.horizontal, -1, 0, 0});
        polygon = clipSectionPolygon(polygon, {-lower.vertical, 0, 1, 0});
        polygon = clipSectionPolygon(polygon, {upper.vertical, 0, -1, 0});
        // Interpolation can land one rounding step across the clipping edge.
        for (auto& vertex : polygon) {
            vertex.horizontal = std::clamp(vertex.horizontal, lower.horizontal, upper.horizontal);
            vertex.vertical = std::clamp(vertex.vertical, lower.vertical, upper.vertical);
        }
        appendSectionPatch(result.patches, area, patch.point, std::move(polygon));
    }
    return result;
}
} // namespace derivean::world
