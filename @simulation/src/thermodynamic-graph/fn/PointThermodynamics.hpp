#pragma once
#include "calculation-graph/schema/Node.hpp"
#include "thermodynamic-graph/fn/PointInventory.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <tuple>

namespace derivean::simulation::thermal {
using PointLaws =
    graph::Field<"componentLaws", graph::Quantity::componentLaws, graph::Scope::region, graph::Origin::committed>;
using BeforeTransfer = graph::Field<"beforeTransfer", graph::Quantity::thermodynamicStates, graph::Scope::region>;
using AfterTransfer = graph::Field<"afterTransfer", graph::Quantity::thermodynamicStates, graph::Scope::region>;
template <graph::Name name> using Decision = graph::Field<name, graph::Quantity::decision, graph::Scope::interval>;

[[nodiscard]] std::tuple<BeforeTransfer, Decision<"initialValidity">> evaluateBeforeTransfer(
    const PointLaws& laws, const OccupiedVolumes& volumes, const PointStocks& initial);
[[nodiscard]] std::tuple<AfterTransfer, Decision<"settledValidity">> evaluateAfterTransfer(
    const PointLaws& laws, const OccupiedVolumes& volumes, const PointSettlement& settlement);

using InitialNode = graph::Node<"initialThermodynamics", "thermodynamics", evaluateBeforeTransfer>;
using SettledNode = graph::Node<"settledThermodynamics", "thermodynamics", evaluateAfterTransfer>;

[[nodiscard]] std::expected<void, std::string> validatePointStocks(const PointLaws& laws,
                                                                   const OccupiedVolumes& volumes,
                                                                   std::span<const transfer::TransferStock> stocks);

// The combined candidate can include changes projected after a node's own settlement.
[[nodiscard]] std::expected<void, std::string> validateCandidate(const PointLaws& laws,
                                                                 std::span<const world::MaterialPointInput> candidate);

[[nodiscard]] std::string describePoint(std::uint64_t point, std::span<const world::ComponentMass> components,
                                        double volumeCubicMeters, double internalEnergyJoules);
} // namespace derivean::simulation::thermal
