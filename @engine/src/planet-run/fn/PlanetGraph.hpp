#pragma once
#include "refinement-graph/fn/RefinementGraph.hpp"

namespace derivean::engine::planetRun {
namespace physical = simulation::refinement;
namespace graph = simulation::graph;

using PlanetSourceInput =
    graph::Field<"planetSource", graph::Quantity::matterView, graph::Scope::region, graph::Origin::committed>;
using PlanetLayerInput = graph::Field<"planetLayerByPoint", graph::Quantity::layerAssignment, graph::Scope::region,
                                      graph::Origin::committed>;
using PlanetBindingEnergyInput = graph::Field<"planetBindingEnergy", graph::Quantity::gravitationalEnergy,
                                              graph::Scope::region, graph::Origin::committed>;
using PlanetCancellationInput =
    graph::Field<"planetCancellation", graph::Quantity::cancellation, graph::Scope::interval, graph::Origin::committed>;

using PlanetMaterial = graph::Field<"planetMaterial", graph::Quantity::thermodynamicStates, graph::Scope::region>;
using PlanetGravity = graph::Field<"planetGravity", graph::Quantity::gravityMechanics, graph::Scope::region>;

template <graph::Name name>
using PlanetValidity = graph::Field<name, graph::Quantity::decision, graph::Scope::interval>;

[[nodiscard]] std::tuple<PlanetMaterial, PlanetValidity<"planetMaterialValidity">> recoverPlanetMaterial(
    const physical::SettlementOutput& settled, const PlanetSourceInput& source, const PlanetLayerInput& layers,
    const PlanetCancellationInput& cancellation);
[[nodiscard]] std::tuple<PlanetGravity, PlanetValidity<"planetGravityValidity">> integratePlanetGravity(
    const physical::SettlementOutput& settled, const PlanetSourceInput& source,
    const PlanetBindingEnergyInput& bindingEnergy, const PlanetCancellationInput& cancellation);

using PlanetGraph =
    physical::RefinementGraphWith<graph::Source<PlanetSourceInput>, graph::Source<PlanetLayerInput>,
                                  graph::Source<PlanetBindingEnergyInput>, graph::Source<PlanetCancellationInput>,
                                  graph::Node<"recoverPlanetMaterial", "localRefinement", recoverPlanetMaterial>,
                                  graph::Node<"integratePlanetGravity", "localRefinement", integratePlanetGravity>>;
} // namespace derivean::engine::planetRun
