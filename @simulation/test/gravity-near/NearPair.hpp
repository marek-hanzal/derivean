#pragma once
#include "SimulationTestSupport.hpp"
#include "gravity-interaction/fn/BodyInteraction.hpp"
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-near/fn/RepeatedInteraction.hpp"
#include <bit>
#include <cstdint>
#include <stdexcept>

namespace derivean::simulation::test::gravityNear {
using gravity::GravityBody;
using gravity::GravityInteraction;
using gravity::RepeatedGeometry;
using world::MaterialVolume;
using world::Vector3Double;

inline MaterialVolume translated(MaterialVolume volume, Vector3Double shift) {
    for (auto& vertex : volume.cornersMeters) {
        vertex = addVectors(vertex, shift);
    }
    return volume;
}

inline GravityBody source(const MaterialVolume& volume, double kilograms) {
    const auto center = volumeCentroid(volume);
    const auto local = translated(volume, scaleVector(center, -1));
    const auto farthest = std::ranges::max(local.cornersMeters, {}, world::computeVectorLengthSquared);
    return {local, center, computeVectorLength(farthest), kilograms};
}

inline bool identical(const GravityInteraction& first, const GravityInteraction& second) {
    using Components = std::array<std::uint64_t, 10>;
    return std::bit_cast<Components>(first) == std::bit_cast<Components>(second);
}

inline GravityInteraction evaluate(RepeatedGeometry& geometry, const MaterialVolume& first,
                                   const MaterialVolume& second, double firstKilograms = 3,
                                   double secondKilograms = 7) {
    const auto result =
        repeatedInteraction(geometry, source(first, firstKilograms), source(second, secondKilograms), first, second);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return *result;
}

void checkNearIdentity(int& failures);
} // namespace derivean::simulation::test::gravityNear
