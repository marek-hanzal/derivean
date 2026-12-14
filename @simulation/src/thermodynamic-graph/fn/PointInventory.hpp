#pragma once
#include "calculation-graph/schema/Field.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include <expected>
#include <span>

namespace derivean::simulation::thermal {
using PointStocks =
    graph::Field<"pointStocks", graph::Quantity::transferStocks, graph::Scope::region, graph::Origin::committed>;
using OccupiedVolumes =
    graph::Field<"occupiedVolumes", graph::Quantity::occupiedVolumes, graph::Scope::region, graph::Origin::committed>;
using PointSettlement = graph::Field<"pointSettlement", graph::Quantity::settlement, graph::Scope::region>;

// Within this fixed set of volumes a transfer area is exactly one S01 point index.
[[nodiscard]] PointStocks pointStocks(std::span<const world::MaterialPointInput> points);
[[nodiscard]] OccupiedVolumes occupiedVolumes(std::span<const world::MaterialPointInput> points);
[[nodiscard]] std::expected<void, std::string> projectSettlement(const PointSettlement& settlement,
                                                                 std::span<world::MaterialPointInput> candidate);
} // namespace derivean::simulation::thermal
