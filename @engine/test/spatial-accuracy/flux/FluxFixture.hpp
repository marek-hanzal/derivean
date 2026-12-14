#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::flux {
inline constexpr std::uint32_t coarsePoint = 0;
inline constexpr std::array<std::uint32_t, 3> finePoints{1, 2, 3};
inline constexpr std::uint32_t firstComponent = 11;
inline constexpr std::uint32_t secondComponent = 29;
inline constexpr double firstStockKilograms = 256;
inline constexpr double secondStockKilograms = 128;
inline constexpr double internalStockJoules = 2048;
inline constexpr world::Vector3Double transportVelocityMetersPerSecond{0, 0, 2};
inline constexpr world::Vector3Double angularOriginMeters{-3, 5, 1};
inline constexpr world::SpaceBox wholeFixture{{0, -3, -3}, {8, 5, 3}};
inline constexpr double gapMeters = 0.03125;

world::MatterView makeFluxFixture(double positiveGapMeters, world::Vector3Double translationMeters = {});
void checkFluxContacts(const world::MatterView& view, double positiveGapMeters,
                       world::Vector3Double translationMeters = {});

std::vector<simulation::transfer::RefinementFlux> prescribedFluxes(const simulation::interval::Interval& root,
                                                                   double direction);
void reverseFluxRepresentation(simulation::transfer::RefinementFlux& proposal);
} // namespace derivean::engine::test::spatialAccuracy::flux
