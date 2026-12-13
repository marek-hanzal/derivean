#pragma once

#include "free-surface/schema/SurfaceExchange.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Keep the opening heads from requestReliefTransfer. Recount both directions after
// any signed correction, then settle the bounded masses together with circulation.
[[nodiscard]] bool limitSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                        std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                                        std::span<SurfaceExchange> columns, std::span<double> signedMassKilograms,
                                        std::span<double> basalMassKilograms);

// Net change since assembly in a sector of fixed solid angle. Positive is outward.
[[nodiscard]] std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                                        double densityKilogramsPerCubicMeter,
                                                        double massChangeKilograms);

} // namespace derivean::simulation::planet
