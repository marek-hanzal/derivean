#include "planet-restoration/fn/RestoreInventory.hpp"
#include "matter-field/fn/MaterialField.hpp"

namespace derivean::engine::planetRestoration {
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
