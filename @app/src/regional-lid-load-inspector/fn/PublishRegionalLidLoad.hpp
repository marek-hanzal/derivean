#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/schema/RegionalLidLoad.hpp"

#include <optional>

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishRegionalLidLoadLegend(Rml::ElementDocument& document, const render::world::PlanetSurfaceMapLayer& layer,
                                  std::size_t localRegion, bool interpolated = false);

void publishRegionalLidLoad(Rml::ElementDocument& document, bool visible, std::size_t localRegion,
                            const std::optional<render::world::RegionalLidLoad>& load);

} // namespace derivean::application::ui
