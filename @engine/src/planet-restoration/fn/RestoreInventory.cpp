#include "planet-restoration/fn/RestoreInventory.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include <algorithm>
#include <format>

namespace derivean::engine::planetRestoration {
std::expected<void, std::string> checkLayerReferences(std::size_t pointCount, std::span<const std::size_t> layers) {
    // Layer numbers name the original S09 composition groups. Refinement inherits the parent label.
    constexpr std::size_t layerCount = 4;
    if (pointCount == 0 || layers.size() != pointCount) {
        return std::unexpected("Incomplete S01 points or layer references");
    }
    for (std::size_t point = 0; point < layers.size(); ++point) {
        if (layers[point] >= layerCount) {
            return std::unexpected(std::format("Invalid S09 layer {} reference at point {}", layers[point], point));
        }
    }
    return {};
}

std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields) {
    const auto pointCount = fields.extents.size();
    std::vector<world::MaterialPointInput> points;
    points.reserve(pointCount);
    double widthMeters = 0;
    double radiusMeters = 0;
    for (std::size_t point = 0; point < pointCount; ++point) {
        const auto& extent = fields.extents[point];
        const auto bounds = world::volumeBounds(extent);
        const auto width = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
        widthMeters = std::max({widthMeters, width.coordinateX, width.coordinateY, width.coordinateZ});
        for (const auto& corner : extent.cornersMeters) {
            radiusMeters = std::max(radiusMeters, computeVectorLength(corner));
        }
        const auto components = world::pointComponents(fields, point);
        const auto gradients = world::pointFieldGradients(fields, static_cast<std::uint32_t>(point));
        points.push_back({extent,
                          {components.begin(), components.end()},
                          fields.internalEnergyJoules[point],
                          fields.momentumKilogramMetersPerSecond[point],
                          {gradients.begin(), gradients.end()}});
    }

    // The S09 index has zero empty margin and at most three references per axis per point.
    const world::SpaceBox coverage{{-radiusMeters, -radiusMeters, -radiusMeters},
                                   {radiusMeters, radiusMeters, radiusMeters}};
    const world::SpatialLayout layout{coverage, widthMeters, 27 * pointCount};
    // An archive has not passed the committed inventory's overlap check. makeMatterView checks all volumes together.
    return world::makeMatterView(points, fields.revision, layout);
}
} // namespace derivean::engine::planetRestoration
