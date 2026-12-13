#pragma once

#include "world-frame/schema/MaterialFrame.hpp"
#include "world-lava/schema/LavaRelief.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace derivean::world {

struct WorldGrid;

// Sector zero follows the transverse axis. Positive angles turn towards strike.
[[nodiscard]] Vector3Double lavaStationDirection(const MaterialFrame& frame, double referenceRadiusMeters,
                                                 std::size_t station) noexcept;
[[nodiscard]] LavaLobe lavaLobe(const MaterialFrame& frame, std::size_t station, double volumeCubicMeters) noexcept;

[[nodiscard]] bool indexLava(LavaRelief& relief, const WorldGrid& grid, std::span<double> volumesCubicMeters);

[[nodiscard]] double lavaThicknessMeters(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                                         double referenceRadiusMeters) noexcept;

[[nodiscard]] Vector3Double lavaGradient(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                                         double referenceRadiusMeters, double radiusMeters) noexcept;

// Sum upper bounds for lobes whose support can start or end inside the cube.
// angularReach is the half diagonal divided by the minimum possible radius.
[[nodiscard]] double lavaBoundaryHeightMeters(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                                              double referenceRadiusMeters, double angularReach,
                                              const std::array<Vector3Double, 3>& axes) noexcept;

[[nodiscard]] bool excludesLava(const LavaRelief& relief, std::uint32_t cell, double referenceRadiusMeters,
                                const std::array<Vector3Double, 4>& corners) noexcept;

} // namespace derivean::world
