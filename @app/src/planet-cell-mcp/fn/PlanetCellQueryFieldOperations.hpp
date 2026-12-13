#pragma once

#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-cell-mcp/schema/PlanetCellMcpContext.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryOrder.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"

#include <optional>
#include <string_view>

namespace derivean::application {

[[nodiscard]] inline std::optional<PlanetCellQueryField> parsePlanetCellQueryField(std::string_view name) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.name == name) {
            return descriptor.field;
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline const render::world::PlanetSurfaceMapLayer* confirmedDepthLayer(
    const PlanetCellMcpContext& context, engine::camera::OrbitalDiagnosticOverlayMode mode) {
    const auto* map = context.surfaceMap;
    if (!map || map->materials != context.planet.materials || map->grid != context.planet.grid ||
        map->snapshotRevision != context.snapshotRevision || map->worldRunIdentifier != context.worldRunIdentifier ||
        map->volumeDepthMeters != context.depthMeters) {
        return nullptr;
    }
    return render::world::selectPlanetSurfaceMapLayer(*map, mode);
}

[[nodiscard]] inline std::optional<PlanetCellQueryOrder> parsePlanetCellQueryOrder(std::string_view name) noexcept {
    if (name == "descending") {
        return PlanetCellQueryOrder::Descending;
    }
    if (name == "ascending") {
        return PlanetCellQueryOrder::Ascending;
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string_view planetCellQueryOrderName(PlanetCellQueryOrder order) noexcept {
    return order == PlanetCellQueryOrder::Ascending ? "ascending" : "descending";
}

} // namespace derivean::application
