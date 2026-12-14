#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <cstddef>
#include <expected>
#include <optional>
#include <string>
#include <utility>

namespace derivean::world {
namespace {

bool selectsTrace(const MaterialVolume& volume, Vector3Double position, Vector3Double direction) {
    const auto& corners = volume.cornersMeters;
    for (std::size_t edge = 0; edge < corners.size(); ++edge) {
        const auto origin = corners[edge];
        const DirectedSegment first{origin, corners[(edge + 1) % corners.size()]};
        const DirectedSegment second{origin, corners[(edge + 2) % corners.size()]};
        const int inward = orientationSign(first, second, {origin, corners[(edge + 3) % corners.size()]});
        int side = orientationSign(first, second, {origin, position});
        if (side == 0) {
            side = orientationSign(first, second, {Vector3Double{}, direction});
            // For a direction parallel to the face, continue with the ordinary S01 tie order.
            for (const auto basis :
                 std::array{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}}) {
                if (side != 0) {
                    break;
                }
                side = orientationSign(first, second, {Vector3Double{}, basis});
            }
        }
        if (side != inward) {
            return false;
        }
    }
    return true;
}

std::expected<PointReading, std::string> readTrace(const MatterView& view, Vector3Double position,
                                                   std::optional<Vector3Double> direction) {
    if (!view || !view->fields || !finitePosition(position)) {
        return std::unexpected("position query requires a committed state and finite coordinates");
    }
    PointReading result;
    result.fields = view->fields;
    result.positionMeters = position;
    result.towardDirection = direction;
    const auto& fields = *view->fields;
    for (const auto point : closedCandidates(*view, {position, position})) {
        const auto& extent = fields.extents[point];
        const bool selected =
            direction ? selectsTrace(extent, position, *direction) : containsPosition(extent, position);
        if (!selected) {
            continue;
        }
        result.material = pointProperties(fields, point);
        auto sample = sampleMaterialField(fields, point, position);
        if (!sample) {
            result.quality = QueryNumericalQuality::unresolved;
            result.reason = std::move(sample.error());
            break;
        }
        result.sample = std::move(*sample);
        if (pointFieldGradients(fields, point).empty()) {
            result.quality = QueryNumericalQuality::estimated;
        }
        break;
    }
    return result;
}
} // namespace

std::expected<PointReading, std::string> readPosition(const MatterView& view, Vector3Double positionMeters) {
    return readTrace(view, positionMeters, std::nullopt);
}

std::expected<PointReading, std::string> readPosition(const MatterView& view, Vector3Double positionMeters,
                                                      Vector3Double towardDirection) {
    if (!finitePosition(towardDirection) || towardDirection == Vector3Double{}) {
        return std::unexpected("one-sided position query requires a finite nonzero direction");
    }
    return readTrace(view, positionMeters, towardDirection);
}
} // namespace derivean::world
