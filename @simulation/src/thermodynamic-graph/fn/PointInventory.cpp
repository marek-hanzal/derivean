#include "thermodynamic-graph/fn/PointInventory.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <format>

namespace derivean::simulation::thermal {
PointStocks pointStocks(std::span<const world::MaterialPointInput> points) {
    PointStocks stocks;
    stocks.value.reserve(points.size());
    for (const auto& point : points) {
        stocks.value.push_back({stocks.value.size(),
                                {point.components, point.internalEnergyJoules, point.momentumKilogramMetersPerSecond}});
    }
    return stocks;
}

OccupiedVolumes occupiedVolumes(std::span<const world::MaterialPointInput> points) {
    OccupiedVolumes volumes;
    volumes.value.reserve(points.size());
    for (const auto& point : points) {
        volumes.value.push_back(world::materialVolumeCubicMeters(point.extent));
    }
    return volumes;
}

std::expected<void, std::string> projectSettlement(const PointSettlement& settlement,
                                                   std::span<world::MaterialPointInput> candidate) {
    const auto& stocks = settlement.value.stocks;
    if (stocks.size() != candidate.size()) {
        return std::unexpected("settlement does not cover the fixed set of material points");
    }
    for (std::size_t point = 0; point < stocks.size(); ++point) {
        if (stocks[point].area != point) {
            return std::unexpected(
                std::format("settlement area {} does not match point {}", stocks[point].area, point));
        }
        if (!(world::componentMassKilograms(stocks[point].amount.components) > 0)) {
            return std::unexpected(std::format("point {} lost all material and requires a geometry change", point));
        }
    }
    for (const auto& stock : stocks) {
        auto& point = candidate[stock.area];
        point.components = stock.amount.components;
        point.internalEnergyJoules = stock.amount.internalEnergyJoules;
        point.momentumKilogramMetersPerSecond = stock.amount.momentumKilogramMetersPerSecond;
    }
    return {};
}
} // namespace derivean::simulation::thermal
