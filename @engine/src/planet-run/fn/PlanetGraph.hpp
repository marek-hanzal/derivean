#pragma once
#include "refinement-graph/fn/RefinementGraph.hpp"

namespace derivean::engine::planetRun {
namespace physical = simulation::refinement;
namespace graph = simulation::graph;

using PlanetMaterial = graph::Field<"planetMaterial", graph::Quantity::thermodynamicStates, graph::Scope::region>;
using PlanetGravity = graph::Field<"planetGravity", graph::Quantity::gravityMechanics, graph::Scope::region>;

template <graph::Name name>
using PlanetValidity = graph::Field<name, graph::Quantity::decision, graph::Scope::interval>;

[[nodiscard]] std::tuple<PlanetMaterial, PlanetValidity<"planetMaterialValidity">> recoverPlanetMaterial(
    const physical::SettlementOutput& settled, const physical::ParametersInput& parameters);
[[nodiscard]] std::tuple<PlanetGravity, PlanetValidity<"planetGravityValidity">> integratePlanetGravity(
    const physical::SettlementOutput& settled, const physical::ParametersInput& parameters);

using PlanetGraph =
    physical::RefinementGraphWith<graph::Node<"recoverPlanetMaterial", "localRefinement", recoverPlanetMaterial>,
                                  graph::Node<"integratePlanetGravity", "localRefinement", integratePlanetGravity>>;
} // namespace derivean::engine::planetRun
