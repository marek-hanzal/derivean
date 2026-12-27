#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Evaluates the surface-accessible crustal melt fraction using simulation's canonical lid-accessibility gate
// (surfaceTemperatureKelvin > 800 K or lithosphereThicknessMeters < 5 km) so deep lower-crustal partial melt
// insulated beneath a cool solid lithosphere never suppresses surface landforms, optics, or HUD readings.
[[nodiscard]] inline double evaluateEffectiveSurfaceLiquidFraction(double surfaceTemperatureKelvin,
                                                                   double lithosphereThicknessMeters,
                                                                   double rawSurfaceLiquidFraction) noexcept {
    if (!std::isfinite(rawSurfaceLiquidFraction) || !(rawSurfaceLiquidFraction > 0.0) ||
        !std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(lithosphereThicknessMeters)) {
        return 0.0;
    }
    if (!simulation::planetColumns::isCrustMeltSurfaceAccessible(surfaceTemperatureKelvin,
                                                                 lithosphereThicknessMeters)) {
        return 0.0;
    }
    return std::clamp(rawSurfaceLiquidFraction, 0.0, 1.0);
}

// Evaluates the surface-accessible melt fraction for a specific Voronoi column given an explicit raw melt fraction
// (defaulting missing lithosphere arrays in minimal synthetic fixtures to the thin-lid floor).
[[nodiscard]] inline double evaluateColumnEffectiveSurfaceLiquidFraction(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double rawSurfaceLiquidFraction) noexcept {
    const double surfaceTemperatureKelvin =
        columnIndex < columns.surfaceTemperatureKelvin.size() ? columns.surfaceTemperatureKelvin[columnIndex] : 0.0;
    const double lithosphereThicknessMeters = columnIndex < columns.lithosphereThicknessMeters.size()
                                                  ? columns.lithosphereThicknessMeters[columnIndex]
                                                  : simulation::planetColumns::minimumLithosphereThicknessMeters;
    return evaluateEffectiveSurfaceLiquidFraction(surfaceTemperatureKelvin, lithosphereThicknessMeters,
                                                  rawSurfaceLiquidFraction);
}

// Reads columns.surfaceLiquidFraction[columnIndex] through the canonical surface-accessibility gate.
[[nodiscard]] inline double readColumnEffectiveSurfaceLiquidFraction(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    if (columnIndex >= columns.surfaceLiquidFraction.size()) {
        return 0.0;
    }
    return evaluateColumnEffectiveSurfaceLiquidFraction(columns, columnIndex,
                                                        columns.surfaceLiquidFraction[columnIndex]);
}

} // namespace derivean::engine::surfaceExplorer
