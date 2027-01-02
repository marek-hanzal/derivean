#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::engine::test::detail {

[[nodiscard]] inline core::Vector3Double makeRadialQueryPosition(
    const terrainArchetypes::WorldArchetypeContext& context, double elevationOffsetMeters) noexcept {
    return core::scaleVector(context.unitDirection,
                             context.planetRadiusMeters + context.elevationMeters + elevationOffsetMeters);
}

[[nodiscard]] inline bool verifyRawFallbackAndLiveSurficialModifiers() {
    using namespace terrainArchetypes;

    WorldArchetypeContext dryContinent{};
    dryContinent.unitDirection = core::Vector3Double{0.0, 1.0, 0.0};
    dryContinent.planetRadiusMeters = defaultPlanetRadiusMeters;
    dryContinent.elevationMeters =
        -1'200.0; // Negative elevation with zero water MUST stay Fallback (zero global ocean).
    dryContinent.worldPositionMeters = makeRadialQueryPosition(dryContinent, 0.0);
    dryContinent.surfaceTemperatureKelvin = 290.0;
    dryContinent.basaltFraction = 0.65;
    dryContinent.felsicFraction = 0.35;
    dryContinent.planetSeed = 42U;
    dryContinent.columnIndex = 7U;

    const RegionalArchetypeWeights fallbackWeights = evaluateRegionalArchetype(dryContinent);
    const bool rawFallbackValid =
        fallbackWeights.primaryIdentifier == ArchetypeIdentifier::Fallback && fallbackWeights.isFallback;
    if (!rawFallbackValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: raw grey Fallback contract failed\n");
        return false;
    }

    const auto makeFallbackVolume = [](const WorldArchetypeContext& context) noexcept {
        return ArchetypeVolumeSample{
            .signedDistanceMeters = 0.0,
            .linearAlbedoRgb = fallbackLinearAlbedoRgb,
            .roughness = fallbackSurfaceRoughness,
            .temperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin),
            .isFallbackGrey = true,
        };
    };

    // Orthogonal live snowfall: raises 3D SDF, brightens albedo, sheds on steep cliffs, preserves structuralSignature.
    WorldArchetypeContext coldLand = dryContinent;
    coldLand.surfaceTemperatureKelvin = 260.0;
    const ArchetypeTileRevisionSignature coldSignature = computeArchetypeTileRevisionSignature(coldLand);

    LiveArchetypeEvents snowfallEvents{};
    snowfallEvents.liveSnowMassDeltaKilogramsPerSquareMeter = 160.0;
    const WorldArchetypeContext flatSnowContext = applyLiveArchetypeEvents(coldLand, snowfallEvents);
    const RegionalArchetypeWeights flatSnowWeights = evaluateRegionalArchetype(flatSnowContext);
    ArchetypeVolumeSample flatSnowVolume = makeFallbackVolume(flatSnowContext);
    applyLiveSurficialArchetypeModifiers(flatSnowContext, flatSnowWeights, ArchetypeFluidSample{.isFallback = true},
                                         flatSnowVolume);

    WorldArchetypeContext steepColdCliff = coldLand;
    steepColdCliff.localSlopeGradient = 1.5;
    const WorldArchetypeContext steepSnowContext = applyLiveArchetypeEvents(steepColdCliff, snowfallEvents);
    const RegionalArchetypeWeights steepSnowWeights = evaluateRegionalArchetype(steepSnowContext);
    ArchetypeVolumeSample steepCliffSnowVolume = makeFallbackVolume(steepSnowContext);
    applyLiveSurficialArchetypeModifiers(steepSnowContext, steepSnowWeights, ArchetypeFluidSample{.isFallback = true},
                                         steepCliffSnowVolume);

    const bool snowValid =
        flatSnowWeights.revisionSignature.structuralSignature == coldSignature.structuralSignature &&
        flatSnowWeights.revisionSignature.surficialStateSignature != coldSignature.surficialStateSignature &&
        flatSnowVolume.snowCapThicknessMeters > 0.3f && flatSnowVolume.signedDistanceMeters < -0.3 &&
        flatSnowVolume.linearAlbedoRgb.r > 0.70f && steepCliffSnowVolume.snowCapThicknessMeters == 0.0f;
    if (!snowValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: live snow cap modifier failed\n");
        return false;
    }

    // Orthogonal live rain wetness: darkens albedo via Lekner-Dorf and reduces roughness without touching structure
    // hash.
    LiveArchetypeEvents rainfallEvents{};
    rainfallEvents.livePrecipitationRateMetersPerSecond = 3.0e-6;
    rainfallEvents.liveMoistureDeltaFraction = 0.75;
    const ArchetypeTileRevisionSignature drySignature = computeArchetypeTileRevisionSignature(dryContinent);
    const WorldArchetypeContext wetContext = applyLiveArchetypeEvents(dryContinent, rainfallEvents);
    const RegionalArchetypeWeights wetWeights = evaluateRegionalArchetype(wetContext);
    ArchetypeVolumeSample wetVolume = makeFallbackVolume(wetContext);
    applyLiveSurficialArchetypeModifiers(wetContext, wetWeights, ArchetypeFluidSample{.isFallback = true}, wetVolume);
    const bool wetnessValid =
        wetWeights.revisionSignature.structuralSignature == drySignature.structuralSignature &&
        wetWeights.revisionSignature.surficialStateSignature != drySignature.surficialStateSignature &&
        wetVolume.wetnessFraction > 0.7f && wetVolume.linearAlbedoRgb.r < fallbackLinearAlbedoRgb.r &&
        wetVolume.roughness < fallbackSurfaceRoughness;
    if (!wetnessValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: live rainfall wetness modifier failed\n");
        return false;
    }

    // Orthogonal live deposited material: raises 3D SDF and overrides optical composition cleanly.
    LiveArchetypeEvents depositionEvents{};
    depositionEvents.liveDepositedThicknessMeters = 0.40;
    depositionEvents.hasLiveDepositedMaterialOverride = true;
    depositionEvents.liveDepositedLinearAlbedoRgb = glm::vec3{0.18f, 0.14f, 0.10f};
    depositionEvents.liveDepositedRoughness = 0.91f;
    const WorldArchetypeContext depositedContext = applyLiveArchetypeEvents(dryContinent, depositionEvents);
    const RegionalArchetypeWeights depositedWeights = evaluateRegionalArchetype(depositedContext);
    ArchetypeVolumeSample depositedVolume = makeFallbackVolume(depositedContext);
    applyLiveSurficialArchetypeModifiers(depositedContext, depositedWeights, ArchetypeFluidSample{.isFallback = true},
                                         depositedVolume);

    WorldArchetypeContext upliftedContinent = dryContinent;
    upliftedContinent.elevationMeters += 120.0;
    const ArchetypeTileRevisionSignature upliftedSignature = computeArchetypeTileRevisionSignature(upliftedContinent);

    const bool depositionValid =
        depositedWeights.revisionSignature.structuralSignature == drySignature.structuralSignature &&
        depositedWeights.revisionSignature.surficialStateSignature != drySignature.surficialStateSignature &&
        upliftedSignature.structuralSignature != drySignature.structuralSignature &&
        std::abs(depositedVolume.signedDistanceMeters - (-0.40)) < 1.0e-5 &&
        std::abs(depositedVolume.linearAlbedoRgb.r - 0.18f) < 1.0e-3f &&
        std::abs(depositedVolume.roughness - 0.91f) < 1.0e-3f;
    if (!depositionValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: live deposited material modifier failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
