#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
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

    const core::Vector3Double aboveSurface = makeRadialQueryPosition(dryContinent, 12.5);
    const core::Vector3Double belowSurface = makeRadialQueryPosition(dryContinent, -4.0);
    const ArchetypeCompositeSample fallbackAbove = evaluateArchetypeHierarchy(aboveSurface, dryContinent);
    const ArchetypeCompositeSample fallbackBelow = evaluateArchetypeHierarchy(belowSurface, dryContinent);

    const bool rawFallbackValid = fallbackAbove.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback &&
                                  fallbackAbove.regionalWeights.isFallback && fallbackAbove.volume.isFallbackGrey &&
                                  !fallbackAbove.fluid.hasFluid && fallbackAbove.fluid.isFallback &&
                                  fallbackAbove.instances.empty() &&
                                  std::abs(fallbackAbove.volume.signedDistanceMeters - 12.5) < 1.0e-6 &&
                                  std::abs(fallbackBelow.volume.signedDistanceMeters - (-4.0)) < 1.0e-6 &&
                                  fallbackAbove.volume.linearAlbedoRgb == fallbackLinearAlbedoRgb &&
                                  std::abs(fallbackAbove.volume.roughness - fallbackSurfaceRoughness) < 1.0e-6f;
    if (!rawFallbackValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: raw grey Fallback contract failed\n");
        return false;
    }

    // Orthogonal live snowfall: raises 3D SDF, brightens albedo, sheds on steep cliffs, preserves structuralSignature.
    WorldArchetypeContext coldLand = dryContinent;
    coldLand.surfaceTemperatureKelvin = 260.0;
    const ArchetypeTileRevisionSignature coldSignature = computeArchetypeTileRevisionSignature(coldLand);

    LiveArchetypeEvents snowfallEvents{};
    snowfallEvents.liveSnowMassDeltaKilogramsPerSquareMeter = 160.0;
    const ArchetypeCompositeSample flatSnowSample =
        evaluateArchetypeHierarchy(makeRadialQueryPosition(coldLand, 0.0), coldLand, snowfallEvents);

    WorldArchetypeContext steepColdCliff = coldLand;
    steepColdCliff.localSlopeGradient = 1.5;
    const ArchetypeCompositeSample steepCliffSnowSample =
        evaluateArchetypeHierarchy(makeRadialQueryPosition(steepColdCliff, 0.0), steepColdCliff, snowfallEvents);

    const bool snowValid =
        flatSnowSample.regionalWeights.revisionSignature.structuralSignature == coldSignature.structuralSignature &&
        flatSnowSample.regionalWeights.revisionSignature.surficialStateSignature !=
            coldSignature.surficialStateSignature &&
        flatSnowSample.volume.snowCapThicknessMeters > 0.3f && flatSnowSample.volume.signedDistanceMeters < -0.3 &&
        flatSnowSample.volume.linearAlbedoRgb.r > 0.70f && steepCliffSnowSample.volume.snowCapThicknessMeters == 0.0f;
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
    const ArchetypeCompositeSample wetSample =
        evaluateArchetypeHierarchy(makeRadialQueryPosition(dryContinent, 0.0), dryContinent, rainfallEvents);
    const bool wetnessValid =
        wetSample.regionalWeights.revisionSignature.structuralSignature == drySignature.structuralSignature &&
        wetSample.regionalWeights.revisionSignature.surficialStateSignature != drySignature.surficialStateSignature &&
        wetSample.volume.wetnessFraction > 0.7f && wetSample.volume.linearAlbedoRgb.r < fallbackLinearAlbedoRgb.r &&
        wetSample.volume.roughness < fallbackSurfaceRoughness;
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
    const ArchetypeCompositeSample depositedSample =
        evaluateArchetypeHierarchy(makeRadialQueryPosition(dryContinent, 0.0), dryContinent, depositionEvents);

    WorldArchetypeContext upliftedContinent = dryContinent;
    upliftedContinent.elevationMeters += 120.0;
    const ArchetypeTileRevisionSignature upliftedSignature = computeArchetypeTileRevisionSignature(upliftedContinent);

    const bool depositionValid =
        depositedSample.regionalWeights.revisionSignature.structuralSignature == drySignature.structuralSignature &&
        depositedSample.regionalWeights.revisionSignature.surficialStateSignature !=
            drySignature.surficialStateSignature &&
        upliftedSignature.structuralSignature != drySignature.structuralSignature &&
        std::abs(depositedSample.volume.signedDistanceMeters - (-0.40)) < 1.0e-5 &&
        std::abs(depositedSample.volume.linearAlbedoRgb.r - 0.18f) < 1.0e-3f &&
        std::abs(depositedSample.volume.roughness - 0.91f) < 1.0e-3f;
    if (!depositionValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: live deposited material modifier failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
