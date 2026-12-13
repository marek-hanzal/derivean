#include "relief-map/fn/PackReliefMap.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "plate-map/fn/PackPlateMap.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::render::world {

double maximumBasalOffsetMeters(const ::derivean::world::MaterialInventory& inventory) noexcept {
    double largest = 0.;
    for (double offset : inventory.basalDisplacementsMeters) {
        largest = std::max(largest, std::abs(offset));
    }
    return largest;
}

std::vector<glm::vec4> packReliefMap(const PlanetSurfaceMap& map) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (!hasRelief(map) || map.grid->panelWidth > ::derivean::world::planetPanelWidth) {
        return {};
    }
    const auto& height = map.surfaceHeight;
    const auto& base = map.inventory->basalDisplacementsMeters;
    const auto surfaceLimit = surfaceMapScaleBounds(Mode::Relief, height.minimum, height.maximum).second;
    const auto baseLimit = maximumBasalOffsetMeters(*map.inventory);
    const auto color = [](double meters, double limit) {
        return surfaceMapColor(limit > 0. ? 0.5 + 0.5 * (meters / limit) : 0.5, Mode::Relief);
    };
    // Same first two planes as Plates. Only the surface height moves the ray intersection.
    // The third holds the base color. Hide the dot on an undisplaced interface.
    const std::size_t count = map.grid->totalCellCount;
    std::vector<glm::vec4> records(3 * count, glm::vec4(0.f));
    for (std::size_t cell = 0; cell < count; ++cell) {
        const double surface = height.values[cell];
        const double displacement = base.empty() ? 0. : base[cell];
        if (!std::isfinite(surface) || !std::isfinite(displacement)) {
            return {};
        }
        records[cell] = glm::vec4(color(surface, surfaceLimit), static_cast<float>(surface));
        if (displacement != 0.) {
            records[2 * count + cell] = glm::vec4(color(displacement, baseLimit), 1.f);
        }
    }
    if (hasPlateSurvey(map) &&
        !packPlateMotion(*map.mantleFlow->plateSurvey, std::span(records).subspan(count, count))) {
        return {};
    }
    return records;
}

} // namespace derivean::render::world
