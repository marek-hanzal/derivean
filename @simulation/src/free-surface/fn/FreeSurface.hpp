#pragma once

#include "mantle-flow/schema/MantleEdge.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Additional requests in the outermost rock layer, positive from first to second.
// All four layers supply buoyancy in layer-major order. Only use the output on success.
// The caller settles these and the closed circulation against the same starting stocks.
[[nodiscard]] bool freeSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                       std::span<const MantleResponse> responses, std::span<const double> heightMeters,
                                       double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared,
                                       double seconds, std::span<double> signedMassKilograms);

// Net change since assembly in a sector of fixed solid angle. Positive is outward.
[[nodiscard]] std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                                        double densityKilogramsPerCubicMeter,
                                                        double massChangeKilograms);

} // namespace derivean::simulation::planet
