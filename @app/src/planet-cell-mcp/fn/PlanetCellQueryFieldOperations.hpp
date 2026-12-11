#pragma once

#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryOrder.hpp"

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

[[nodiscard]] inline std::string_view planetCellQueryFieldName(PlanetCellQueryField field) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.field == field) {
            return descriptor.name;
        }
    }
    return {};
}

[[nodiscard]] inline std::string_view planetCellQueryFieldUnit(PlanetCellQueryField field) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.field == field) {
            return descriptor.unit;
        }
    }
    return {};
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
