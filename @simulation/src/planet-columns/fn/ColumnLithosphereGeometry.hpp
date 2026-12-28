#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Effective chemically depleted sub-Moho cratonic keel depth strictly bounded inside [H_crust, H_L] so thermal
// conduction, isostatic elevation, lithospheric GPE, slab buoyancy, flexure, spreading, damage, and decompression
// melting share an identical Jordan (1978) sub-Moho keel geometry.
[[nodiscard]] inline double computeEffectiveSubMohoKeelDepthMeters(double cratonicKeelThicknessMeters,
                                                                   double lithosphereThicknessMeters,
                                                                   double crustThicknessMeters) noexcept {
    const double clampedLithosphereMeters =
        std::clamp(lithosphereThicknessMeters, 0.0, maximumLithosphereThicknessMeters);
    const double subMohoAvailableMeters = std::max(0.0, clampedLithosphereMeters - std::max(0.0, crustThicknessMeters));
    return std::clamp(cratonicKeelThicknessMeters, 0.0, subMohoAvailableMeters);
}

[[nodiscard]] inline double computeColumnSurfaceIronThicknessMeters(const PlanetColumns& columns,
                                                                    std::uint32_t columnIndex) noexcept {
    const double surfaceIronMassKilograms = columns.surfaceIronMassKilograms[columnIndex];
    if (!(surfaceIronMassKilograms > 0.0) || !columns.grid) {
        return 0.0;
    }
    const double cellAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    return surfaceIronMassKilograms / (referenceIronDensityKilogramsPerCubicMeter * cellAreaSquareMeters);
}

[[nodiscard]] inline ColumnLithosphereGeometry computeColumnLithosphereGeometryForCrustThickness(
    const PlanetColumns& columns, std::uint32_t columnIndex, double totalCrustThicknessMeters) noexcept {
    const double clampedCrustMeters = std::max(0.0, totalCrustThicknessMeters);
    const double thermalLithosphereMeters =
        std::clamp(columns.lithosphereThicknessMeters[columnIndex], 0.0, maximumLithosphereThicknessMeters);
    const double subMohoMantleLidMeters = std::max(0.0, thermalLithosphereMeters - clampedCrustMeters);
    const double effectiveSubMohoKeelMeters =
        std::clamp(columns.cratonicKeelThicknessMeters[columnIndex], 0.0, subMohoMantleLidMeters);
    return ColumnLithosphereGeometry{
        .totalCrustThicknessMeters = clampedCrustMeters,
        .thermalLithosphereThicknessMeters = thermalLithosphereMeters,
        .subMohoMantleLidThicknessMeters = subMohoMantleLidMeters,
        .effectiveSubMohoKeelThicknessMeters = effectiveSubMohoKeelMeters,
    };
}

// Enforces the Jordan (1978) sub-Moho cratonic keel invariant H_crust + H_keel <= H_L across all lithosphere and keel
// mutation writers so thermal conduction, Airy/Pratt isostasy, lithospheric GPE, and flexure share one exact geometry.
inline void enforceColumnLithosphereKeelInvariant(double& lithosphereThicknessMeters,
                                                  double& cratonicKeelThicknessMeters,
                                                  double totalCrustThicknessMeters) noexcept {
    lithosphereThicknessMeters =
        std::clamp(lithosphereThicknessMeters, minimumLithosphereThicknessMeters, maximumLithosphereThicknessMeters);
    const double availableSubMohoDepthMeters =
        std::max(0.0, lithosphereThicknessMeters - std::max(0.0, totalCrustThicknessMeters));
    cratonicKeelThicknessMeters = std::clamp(cratonicKeelThicknessMeters, 0.0, availableSubMohoDepthMeters);
}

[[nodiscard]] inline ColumnLithosphereGeometry computeColumnLithosphereGeometry(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    const double totalCrustThicknessMeters = (columnIndex < columns.crustalTotalThicknessMeters.size() &&
                                              columns.crustalTotalThicknessMeters[columnIndex] > 0.0)
                                                 ? columns.crustalTotalThicknessMeters[columnIndex]
                                                 : (std::max(0.0, columns.basaltThicknessMeters[columnIndex]) +
                                                    std::max(0.0, columns.felsicThicknessMeters[columnIndex]) +
                                                    computeColumnSurfaceIronThicknessMeters(columns, columnIndex));
    return computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
}

// True when crustal melt is accessible at the planetary surface (hot skin > 800 K or thin lid < 5 km) rather than
// insulated deep beneath a cool thick solid lithosphere.
[[nodiscard]] inline bool isCrustMeltSurfaceAccessible(double surfaceTemperatureKelvin,
                                                       double lithosphereThicknessMeters) noexcept {
    return surfaceTemperatureKelvin > surfaceAccessibleFluidLidTemperatureKelvin ||
           lithosphereThicknessMeters < surfaceAccessibleFluidLidThicknessMeters;
}

// Canonical shared predicate for an active surface-accessible molten lid (used uniformly by thermal substep
// scheduling, planetary cooling-regime subwindowing, impact crust competence, and differentiation surface clearing).
[[nodiscard]] inline bool hasSurfaceAccessibleFluidLidMelt(double surfaceTemperatureKelvin,
                                                           double surfaceLiquidFraction,
                                                           double lithosphereThicknessMeters) noexcept {
    if (surfaceTemperatureKelvin > basaltSolidusTemperatureKelvin) {
        return true;
    }
    if (!isCrustMeltSurfaceAccessible(surfaceTemperatureKelvin, lithosphereThicknessMeters)) {
        return false;
    }
    return rheology::smoothMeltMobilityFactor(surfaceLiquidFraction, crustMeltPercolationThreshold,
                                              rheology::defaultRheologicalTransitionWidth) >
           activeFluidLidMeltMobilityThreshold;
}

// True when percolating crust melt (phi > crustMeltPercolationThreshold) is exposed through a surface-accessible lid.
[[nodiscard]] inline bool hasSurfaceAccessiblePercolatingMelt(double surfaceTemperatureKelvin,
                                                              double surfaceLiquidFraction,
                                                              double lithosphereThicknessMeters) noexcept {
    return surfaceLiquidFraction > crustMeltPercolationThreshold &&
           isCrustMeltSurfaceAccessible(surfaceTemperatureKelvin, lithosphereThicknessMeters);
}

// Surface-accessible crustal melt fraction in [0, 1]: equals clamped surfaceLiquidFraction when melt is exposed at a
// hot surface (> 800 K) or thin lid (< 5 km), and 0.0 when insulated deep beneath a cool thick solid lithosphere.
[[nodiscard]] inline double computeSurfaceAccessibleCrustMeltFraction(double surfaceTemperatureKelvin,
                                                                      double surfaceLiquidFraction,
                                                                      double lithosphereThicknessMeters) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(surfaceLiquidFraction) ||
        !std::isfinite(lithosphereThicknessMeters) ||
        !isCrustMeltSurfaceAccessible(surfaceTemperatureKelvin, lithosphereThicknessMeters)) {
        return 0.0;
    }
    return std::clamp(surfaceLiquidFraction, 0.0, 1.0);
}

} // namespace derivean::simulation::planetColumns
