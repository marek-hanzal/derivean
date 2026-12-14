#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "gravity-spheres/GravitySpheres.hpp"
#include "interval/fn/Intervals.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include <limits>

namespace derivean::engine::test::gravityControl {
namespace binding = simulation::gravity::binding;
namespace spheres = simulation::test::gravitySpheres;
namespace clock = simulation::time;
namespace interval = simulation::interval;
using namespace simulation::graph;

using Initial = Field<"initialMatter", Quantity::materialFields, Scope::region, Origin::committed>;
using Turn = Field<"prescribedTurn", Quantity::change, Scope::region, Origin::committed>;
using Notification = Field<"remoteChange", Quantity::change, Scope::region>;
using Observed = Field<"observedGravity", Quantity::gravitySample, Scope::point>;
using ReceivedForce = Field<"receivedForce", Quantity::force, Scope::region>;
using Instruction = Field<"passInstruction", Quantity::decision, Scope::interval, Origin::committed>;

// A test-only quarter turn about +Z. The selection starts at the first point of the affected sphere.
inline auto turn(const Initial& initial, const Turn& request) {
    auto moved = std::make_shared<world::MaterialFields>(*initial.value);
    const auto first = request.value.area;
    if (first >= moved->extents.size() || (first != 0 && first != moved->extents.size() / 2)) {
        throw std::runtime_error("invalid starting point for the prescribed turn");
    }
    if (moved->revision == std::numeric_limits<std::uint64_t>::max()) {
        throw std::runtime_error("prescribed turn exhausted matter revision");
    }
    ++moved->revision;
    for (std::size_t point = first; point < moved->extents.size(); ++point) {
        for (auto& corner : moved->extents[point].cornersMeters) {
            corner = {-corner.coordinateY, corner.coordinateX, corner.coordinateZ};
        }
    }
    return std::tuple{binding::Sources{std::move(moved)}, Notification{{0, request.value.position}}};
}

inline world::Vector3Double negativeSphereForce(const simulation::gravity::GravityMechanics& mechanics) {
    std::array<world::CompensatedSum, 3> components{};
    for (std::size_t point = 0; point < mechanics.volumes.size() / 2; ++point) {
        const auto& force = mechanics.volumes[point].forceNewtons;
        world::accumulate(components[0], force.coordinateX);
        world::accumulate(components[1], force.coordinateY);
        world::accumulate(components[2], force.coordinateZ);
    }
    return {combined(components[0]), combined(components[1]), combined(components[2])};
}

// A dormant consumer receives the same point and volume calculations even when only the other sphere moves.
inline auto receive(const binding::Reading& reading, const binding::Mechanics& mechanics,
                    const Instruction& instruction) {
    if (!reading.value || !mechanics.value || mechanics.value->volumes.empty()) {
        throw std::runtime_error("incomplete gravity at the remote receiver");
    }
    return std::tuple{Observed{reading.value}, ReceivedForce{negativeSphereForce(*mechanics.value)},
                      binding::Decision<"remoteValidity">{instruction.value}};
}

using Control = Graph<Source<Initial>, Source<Turn>, Source<Instruction>, Source<binding::ProbePosition>,
                      Node<"turn", "external", turn>, Publish<binding::Sources>, Publish<Notification>,
                      Wake<Notification, "remote">, binding::AssemblyNode, binding::ProbeNode, binding::MechanicsNode,
                      Publish<binding::Reading>, Publish<binding::Mechanics>, Node<"receive", "remote", receive>>;
} // namespace derivean::engine::test::gravityControl
