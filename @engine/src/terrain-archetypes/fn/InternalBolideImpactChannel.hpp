#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactMatter.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateBolideImpactFieldArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const BolideImpactMacroSample macroSample =
        evaluateBolideImpactMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.point.reliefMeters;
    const BolideImpactMatterResult surfaceMatter =
        evaluateBolideImpactSurfaceMatter(queryPositionMeters, sculptedElevationMeters,
                                          macroSample.macroUpwardNormalCosine, macroSample.point, worldContext);
    const double threeDimensionalNyquist =
        evaluateWavelengthNyquistWeight(14.5, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double scarpGate =
        std::max({evaluateHermiteSmoothStep(0.24, 0.72, macroSample.point.rimScarpMask),
                  evaluateHermiteSmoothStep(0.22, 0.68, macroSample.point.centralUpliftMask),
                  0.65 * evaluateHermiteSmoothStep(0.45, 0.85, macroSample.point.radialRidgeCrestMask)}) *
        (1.0 - 0.85 * macroSample.point.craterFloorMask);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = surfaceMatter.snowIceCoverFraction,
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(1.85 * threeDimensionalNyquist * scarpGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
