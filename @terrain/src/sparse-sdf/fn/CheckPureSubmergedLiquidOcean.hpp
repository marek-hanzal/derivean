#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::terrain::sparseSdf::detail {

// Returns true when authoritative planetary column state resolves analytically to LiquidWaterOcean=1.0 with zero
// terrestrial affinities, zero molten affinity, zero recipe override, and zero preserved impact basin delta.
[[nodiscard]] inline bool isPureSubmergedLiquidOceanContext(
    const engine::terrainArchetypes::WorldArchetypeContext& context) noexcept {
    using namespace engine::terrainArchetypes;
    const double sanitizedWaterDepthMeters =
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(context.waterDepthMeters);
    const double sanitizedTemperatureKelvin = engine::terrainArchetypes::detail::sanitizeFiniteDouble(
        context.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double sanitizedBaseElevationMeters =
        engine::terrainArchetypes::detail::sanitizeFiniteDouble(context.elevationMeters, 0.0);
    const double sanitizedSeaLevelMeters =
        engine::terrainArchetypes::detail::sanitizeFiniteDouble(context.seaLevelReferenceMeters, 0.0);
    return sanitizedWaterDepthMeters >= liquidWaterFullDepthMeters &&
           sanitizedTemperatureKelvin < minimumMoltenSurfaceTemperatureKelvin &&
           sanitizedTemperatureKelvin <
               (liquidWaterSupercriticalCutoffKelvin - liquidWaterSupercriticalTransitionSpanKelvin) &&
           !context.hasGeologicalStackRecipeOverride &&
           (sanitizedWaterDepthMeters >= 5.0 || sanitizedBaseElevationMeters <= sanitizedSeaLevelMeters);
}

} // namespace derivean::terrain::sparseSdf::detail
