#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "hydrostatic-balance/schema/OccupiedShell.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-reference/Profile.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::engine::test::planetReference {
namespace spherical = simulation::test::initialReference;
using simulation::gravity::GravityMechanics;
using simulation::hydrostatic::balance::OccupiedShell;
using simulation::initialPlanet::Parameters;
using simulation::thermodynamics::ThermodynamicState;
using world::Vector3Double;

inline constexpr Parameters parameters{};
inline constexpr std::size_t shellCount = 4;
inline constexpr std::uint64_t deepTimeSeconds = 144'155'116'800'000'000;

template <class Value> Value checked(std::expected<Value, std::string> value) {
    if (!value) {
        throw std::runtime_error(std::move(value.error()));
    }
    return std::move(*value);
}

[[nodiscard]] spherical::Profile convergedSphere();
void describeGeometry(const simulation::hydrostatic::RadialSolution& radial, std::span<const OccupiedShell> shells,
                      const spherical::Profile& sphere);
[[nodiscard]] std::vector<Vector3Double> probePositions(std::span<const OccupiedShell> shells,
                                                        const spherical::Profile& sphere);
[[nodiscard]] std::vector<Vector3Double> measureField(const GravityMechanics& mechanics,
                                                      std::span<const OccupiedShell> shells,
                                                      const spherical::Profile& sphere);
} // namespace derivean::engine::test::planetReference
