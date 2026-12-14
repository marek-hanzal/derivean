#pragma once
#include "calculation-graph/schema/Balance.hpp"
#include "calculation-graph/schema/Request.hpp"
#include "thermodynamic-graph/fn/PointThermodynamics.hpp"

namespace derivean::simulation::thermal {
using PointTransfers = graph::Request<"pointTransfers", PointStocks>;

// Mass stays in kilograms. The bound is extensive and uses the same signed reference as the parcel.
[[nodiscard]] std::expected<double, std::string> minimumEnergyJoules(const PointLaws& laws,
                                                                     std::span<const world::ComponentMass> remaining);

[[nodiscard]] std::tuple<PointSettlement, Decision<"transferValidity">> settlePointTransfers(
    const PointLaws& laws, const OccupiedVolumes& volumes, const PointStocks& initial, const PointTransfers& transfers);

using BalanceNode = graph::Balance<"pointBalance", "thermodynamics", settlePointTransfers, PointStocks>;
} // namespace derivean::simulation::thermal
