#pragma once

#include "free-surface/schema/SurfaceExchange.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "plate-transport/schema/PlateSection.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Reuse the opening heads, sections and signed wall responses from requestReliefTransfer.
// Empty sections mean two mobile interfaces. A zero shear modulus leaves one common mode.
[[nodiscard]] bool limitSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                        std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                                        std::span<const PlateSection> sections, std::span<const double> mobility,
                                        std::span<const double> basalMobility, std::span<SurfaceExchange> columns,
                                        std::span<double> signedMassKilograms, std::span<double> basalMassKilograms);

// Net change since assembly in a sector of fixed solid angle. Positive is outward.
[[nodiscard]] std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                                        double densityKilogramsPerCubicMeter,
                                                        double massChangeKilograms);

} // namespace derivean::simulation::planet
