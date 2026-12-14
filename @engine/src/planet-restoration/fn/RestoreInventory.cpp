#include "planet-restoration/fn/RestoreInventory.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include <algorithm>

namespace derivean::engine::planetRestoration {
world::SpatialLayout restoreLayout(std::span<const world::MaterialVolume> extents) {
    double widthMeters = 0;
    double radiusMeters = 0;
    for (const auto& extent : extents) {
        const auto bounds = world::volumeBounds(extent);
        const auto width = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
        widthMeters = std::max({widthMeters, width.coordinateX, width.coordinateY, width.coordinateZ});
        for (const auto& corner : extent.cornersMeters) {
            radiusMeters = std::max(radiusMeters, computeVectorLength(corner));
        }
    }

    // The S09 index has zero empty margin and at most three references per axis per original support.
    const world::SpaceBox coverage{{-radiusMeters, -radiusMeters, -radiusMeters},
                                   {radiusMeters, radiusMeters, radiusMeters}};
    return {coverage, widthMeters, 27 * extents.size()};
}

std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields,
                                                               world::SpatialLayout layout) {
    std::vector<world::MaterialPointInput> points;
    points.reserve(fields.extents.size());
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        const auto gradients = world::pointFieldGradients(fields, point);
        points.push_back({fields.extents[point],
                          {components.begin(), components.end()},
                          fields.internalEnergyJoules[point],
                          fields.momentumKilogramMetersPerSecond[point],
                          {gradients.begin(), gradients.end()}});
    }
    // An archive has not passed the committed inventory's overlap check. makeMatterView checks all volumes together.
    return world::makeMatterView(points, fields.revision, layout);
}
} // namespace derivean::engine::planetRestoration
