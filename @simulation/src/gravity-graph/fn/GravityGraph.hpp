#pragma once
#include "calculation-graph/schema/Field.hpp"
#include "calculation-graph/schema/Node.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include <span>
#include <tuple>

namespace derivean::simulation::gravity::binding {
// The owner of a change supplies one immutable candidate per pass, including every remote source.
using Sources = graph::Field<"gravitySources", graph::Quantity::materialFields, graph::Scope::region>;
using WorkingField = graph::Field<"workingGravity", graph::Quantity::gravityField, graph::Scope::region>;
using ProbePosition =
    graph::Field<"gravityPosition", graph::Quantity::spatialPosition, graph::Scope::point, graph::Origin::committed>;
using Reading = graph::Field<"gravityReading", graph::Quantity::gravitySample, graph::Scope::point>;
using Mechanics = graph::Field<"volumeGravity", graph::Quantity::gravityMechanics, graph::Scope::region>;
template <graph::Name name> using Decision = graph::Field<name, graph::Quantity::decision, graph::Scope::interval>;

[[nodiscard]] std::tuple<WorkingField, Decision<"gravitySourceValidity">> assemble(const Sources& sources);
[[nodiscard]] std::tuple<Reading, Decision<"gravityReadingValidity">> sample(const Sources& sources,
                                                                             const WorkingField& field,
                                                                             const ProbePosition& position);
[[nodiscard]] std::tuple<Mechanics, Decision<"gravityMechanicsValidity">> integrate(const Sources& sources,
                                                                                    const WorkingField& field);

using AssemblyNode = graph::Node<"assembleGravity", "gravity", assemble>;
using ProbeNode = graph::Node<"sampleGravity", "gravity", sample>;
using MechanicsNode = graph::Node<"integrateGravity", "gravity", integrate>;

// Check the final projection in S01 point and component order before accepting the interval.
[[nodiscard]] std::expected<void, std::string> validateProjection(const GravityView& field,
                                                                  std::span<const world::MaterialPointInput> candidate);
} // namespace derivean::simulation::gravity::binding
