#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes::detail {

// Purely data-driven activation of prismatic columnar cooling joints from conserved column lithology, extrusive
// cooling-body thickness, sediment burial depth, and solidification state (Aydin & DeGraff 1988; Goehring & Morris
// 2008; docs/credits.md). Quantizes derived parameters to discrete steps to keep GPU recipe interning compact.
inline void applyDataDrivenColumnarCoolingModulation(const WorldArchetypeContext& worldContext,
                                                     GeologicalStackRecipe& recipeInOut) noexcept {
    const double maficShare = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double felsicShare = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double extrusiveEdificeMeters = sanitizeNonNegativeDouble(worldContext.extrusiveEdificeThicknessMeters);
    const double sedimentCoverMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext.evaporiteThicknessMeters);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
    const double surfaceTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);

    const double exposedBedrockFactor = 1.0 - evaluateHermiteSmoothStep(4.0, 28.0, sedimentCoverMeters);
    const double solidifiedFactor = (1.0 - evaluateHermiteSmoothStep(0.05, 0.25, liquidFraction)) *
                                    (1.0 - evaluateHermiteSmoothStep(750.0, 1'050.0, surfaceTemperatureKelvin));
    const double extrusiveCoolingSignal = evaluateHermiteSmoothStep(0.50, 0.76, maficShare) *
                                          evaluateHermiteSmoothStep(18.0, 150.0, extrusiveEdificeMeters);
    const double exposedDenseMaficSignal = 0.55 * evaluateHermiteSmoothStep(0.74, 0.92, maficShare) *
                                           (1.0 - evaluateHermiteSmoothStep(0.20, 0.55, felsicShare));

    const double rawColumnarWeight = std::clamp(
        std::max(extrusiveCoolingSignal, exposedDenseMaficSignal) * exposedBedrockFactor * solidifiedFactor, 0.0, 1.0);
    const double quantizedColumnarWeight = std::round(rawColumnarWeight * 16.0) / 16.0;
    if (!(quantizedColumnarWeight > 0.0)) {
        return;
    }

    recipeInOut.columnarCoolingJointWeight = std::max(recipeInOut.columnarCoolingJointWeight, quantizedColumnarWeight);
    // Thicker extrusive cooling bodies lose heat more slowly and form wider polygonal prisms (Goehring & Morris 2008).
    const double coolingBodyScaleFraction =
        std::round(std::clamp(extrusiveEdificeMeters / 600.0, 0.0, 1.0) * 8.0) / 8.0;
    recipeInOut.columnarCoolingCellRadiusMeters = 0.30 + 0.22 * coolingBodyScaleFraction;
    recipeInOut.columnarCoolingFanTiltStrength = 0.36 + 0.22 * quantizedColumnarWeight;
    recipeInOut.columnarStepFractureSpacingMeters = 0.85 + 0.45 * coolingBodyScaleFraction;
    // Keep freshly fractured polygonal cooling joints razor-sharp unless a mechanical-weathering layer increases bevel.
    recipeInOut.sharpEdgeBevelMeters = std::min(recipeInOut.sharpEdgeBevelMeters, 0.04);
    // Reduce smooth scree mantle thickening on columnar crowns so stepped polygonal column tops stay crisply exposed.
    recipeInOut.talusDepositThicknessMeters *= (1.0 - 0.80 * quantizedColumnarWeight);
    // Columnar cooling outcrops scatter collapsed hexagonal prism segments instead of generic erratic rock boulders.
    recipeInOut.embeddedMegablockWeight *= (1.0 - quantizedColumnarWeight);
}

} // namespace derivean::engine::terrainArchetypes::detail
