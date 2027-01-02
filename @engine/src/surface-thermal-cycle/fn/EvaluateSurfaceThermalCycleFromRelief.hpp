#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleState.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <optional>

namespace derivean::engine::surfaceThermalCycle {

// Computes the resolution-independent distance-weighted area fraction of ice-free deep liquid surface fluid within the
// atmospheric maritime advection length scale around nearestColumnIndex (pure Voronoi neighbor BFS, zero mutations).
[[nodiscard]] double evaluateRegionalSurfaceFluidAreaFraction(
    const surfaceExplorer::PlanetarySurfaceRelief& planetaryRelief, std::uint32_t nearestColumnIndex) noexcept;

// Evaluates the authoritative Day-Time seasonal and diurnal temperature cycle at any planetary surface direction on
// a committed SurfaceRelief, optionally using an already-sampled annual-mean temperature, fluid depth, ice fraction,
// and silicate melt fraction at the exact local elevation.
[[nodiscard]] SurfaceThermalCycleState evaluateSurfaceThermalCycleFromRelief(
    const surfaceExplorer::SurfaceRelief& relief, const core::Vector3Double& surfaceDirectionUnit,
    const SurfaceThermalCycleContext& context, std::optional<double> sampledAnnualMeanTemperatureKelvin = std::nullopt,
    std::optional<double> sampledSurfaceFluidDepthMeters = std::nullopt,
    std::optional<double> sampledSurfaceIceFraction = std::nullopt,
    std::optional<double> sampledSurfaceSilicateMeltFraction = std::nullopt) noexcept;

} // namespace derivean::engine::surfaceThermalCycle
