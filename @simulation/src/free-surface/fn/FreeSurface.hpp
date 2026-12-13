#pragma once

#include "free-surface/schema/SurfaceExchange.hpp"
#include "layered-relaxation/schema/LayeredMode.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Four layers in layer-major order. Supply disjoint storage for two edges per column
// and one SurfaceExchange per column. Use outputs only on success, in both passes.
// Positive mass goes from first to second. Mobility in kg s/m² is the change in
// requested kg/s per J/kg of normal potential drop, including at zero duration.
[[nodiscard]] bool requestSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                          std::span<const MantleResponse> responses,
                                          std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                                          double gravityMetersPerSecondSquared, double seconds,
                                          std::span<double> signedMassKilograms, std::span<double> mobility,
                                          std::span<SurfaceExchange> columns);

// Project a pressure head on the same validated grid, edge geometry and
// normal mode. Supply the basal and upper layers in that order. The mobility output can be omitted.
[[nodiscard]] bool requestNormalTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                         std::span<const MantleResponse> layers, NormalStock stock,
                                         double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared,
                                         double seconds, std::span<const SurfaceExchange> columns,
                                         std::span<double> signedMassKilograms, std::span<double> mobility);

// Keep the opening heads from requestSurfaceTransfer. Recount both directions after
// any signed correction, then settle the bounded masses together with circulation.
[[nodiscard]] bool limitSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                        std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                                        std::span<SurfaceExchange> columns, std::span<double> signedMassKilograms);

// Net change since assembly in a sector of fixed solid angle. Positive is outward.
[[nodiscard]] std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                                        double densityKilogramsPerCubicMeter,
                                                        double massChangeKilograms);

} // namespace derivean::simulation::planet
