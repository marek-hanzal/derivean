#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Authoritative unified thermal-mechanical lithospheric column geometry (Jordan 1978; Jaupart & Mareschal 2003;
// Burov & Diament 1995; docs/credits.md):
//  - lithosphereThicknessMeters (H_L) is the single total thermal and mechanical lithospheric lid thickness from the
//    surface to the lithosphere-asthenosphere boundary, bounded to [0, maximumLithosphereThicknessMeters]. No module
//    stacks H_L + H_keel.
//  - cratonicKeelThicknessMeters (H_keel) is the chemically depleted sub-Moho lithospheric mantle root lying strictly
//    inside [H_crust, H_L], so effectiveSubMohoKeelThicknessMeters = clamp(H_keel, 0, max(0, H_L - H_crust)).
struct ColumnLithosphereGeometry {
    double totalCrustThicknessMeters = 0.0;
    double thermalLithosphereThicknessMeters = 0.0;
    double subMohoMantleLidThicknessMeters = 0.0;
    double effectiveSubMohoKeelThicknessMeters = 0.0;
};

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

[[nodiscard]] inline ColumnLithosphereGeometry computeColumnLithosphereGeometry(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    const double totalCrustThicknessMeters = std::max(0.0, columns.basaltThicknessMeters[columnIndex]) +
                                             std::max(0.0, columns.felsicThicknessMeters[columnIndex]) +
                                             computeColumnSurfaceIronThicknessMeters(columns, columnIndex);
    return computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
}

} // namespace derivean::simulation::planetColumns
