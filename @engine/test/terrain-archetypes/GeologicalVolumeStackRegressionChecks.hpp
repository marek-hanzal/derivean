#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "terrain-archetypes/FlagshipVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/GeologicalVolumeStackTestHelpers.hpp"
#include "terrain-archetypes/RemainingVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateStratigraphicHorizons3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalBandBProjection.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>

namespace derivean::engine::test::detail {

// Targeted regression checks verifying P0.2 (envelope bitwise parity & continuity), P0.3 (45-deg constant axis argmax
// & descending sort), P0.4 (1-2 unit Sandbox cyclic multi-horizon stratigraphy), P0.7 (Band B cryosphere crevasse
// variation), P0.8 (55/45 land-to-land activeWeight == 1.0 + real Band B azimuth), and P0.9 (upper contact sharpness
// & revision signature coverage).
[[nodiscard]] inline bool verifyGeologicalVolumeStackP0Regressions() noexcept {
    using namespace terrainArchetypes;

    // P0.2: Exact bitwise SDF parity between scalar-only and full-optics across [-40, +40] m + continuity across all
    // 7 archetype recipes (zero step jumps across envelope boundaries).
    const std::array<ArchetypeIdentifier, 7U> landArchetypes{{
        ArchetypeIdentifier::OrogenicFoldBelt,
        ArchetypeIdentifier::StratifiedFluvialIncision,
        ArchetypeIdentifier::JointedArenitePillarField,
        ArchetypeIdentifier::GlacialCryosphereTrough,
        ArchetypeIdentifier::CarbonateCascadeTerrace,
        ArchetypeIdentifier::HumusCanopyFloor,
        ArchetypeIdentifier::BolideImpactField,
    }};
    const ArchetypeLodContext fineLod{0U, 16.0, 0.0, 0.25, 0.04};
    for (const ArchetypeIdentifier identifier : landArchetypes) {
        const WorldArchetypeContext context = (identifier == ArchetypeIdentifier::OrogenicFoldBelt ||
                                               identifier == ArchetypeIdentifier::StratifiedFluvialIncision ||
                                               identifier == ArchetypeIdentifier::JointedArenitePillarField)
                                                  ? makeFlagshipWorldContext(identifier)
                                                  : makeRemainingMigratedContext(identifier);
        const ResolvedGeologicalStackRecipe resolved =
            resolveArchetypeGeologicalStackRecipe(identifier, context, makeSingleArchetypeWeight(identifier));
        const OwnedGeologicalColumnStack column = prepareGeologicalColumnStack(context);
        const terrainArchetypes::detail::PreparedGeologicalRecipeConstants constants =
            terrainArchetypes::detail::prepareGeologicalRecipeConstants(resolved.recipe, fineLod);
        const core::Vector3Double cliffNormal =
            core::normalizeVector(core::addVectors(core::scaleVector(column.columnStack.radialUpUnit, 0.60),
                                                   core::scaleVector(column.columnStack.dipAxisUnit, 0.80)));
        for (int stepIndex = -160; stepIndex <= 160; ++stepIndex) {
            const double baseDistanceMeters = static_cast<double>(stepIndex) * 0.25;
            const core::Vector3Double probePosition =
                makeColumnLocalWorldPosition(column, 2.5, baseDistanceMeters, 1.5);
            const double scalarDistance = evaluateGeologicalVolumeStackSignedDistanceMeters(
                probePosition, baseDistanceMeters, cliffNormal, column, resolved.recipe, fineLod);
            const GeologicalFieldSample fullSample = evaluateGeologicalVolumeStack3D(
                probePosition, baseDistanceMeters, cliffNormal, column, resolved.recipe, fineLod);
            if (std::bit_cast<std::uint64_t>(scalarDistance) !=
                std::bit_cast<std::uint64_t>(fullSample.signedDistanceMeters)) {
                std::fprintf(stderr,
                             "[FAIL] P0.2 envelope parity mismatch (archetype=%u base=%.2f scalar=%.6f full=%.6f)\n",
                             static_cast<unsigned>(identifier), baseDistanceMeters, scalarDistance,
                             fullSample.signedDistanceMeters);
                return false;
            }
        }
        // Verify smooth C0 continuity across both +maximumAddEnvelopeMeters and -maximumCarveEnvelopeMeters skip
        // boundaries at fine 0.02 m steps (eliminating the pre-fix +3..+10.29 m Pass 4 smoothMax jump).
        const std::array<double, 2U> boundaryCentersMeters{
            -constants.maximumCarveEnvelopeMeters,
            constants.maximumAddEnvelopeMeters,
        };
        for (const double boundaryCenter : boundaryCentersMeters) {
            double previousBoundaryDistance = 0.0;
            for (int offsetIndex = -25; offsetIndex <= 25; ++offsetIndex) {
                const double baseDistanceMeters = boundaryCenter + static_cast<double>(offsetIndex) * 0.02;
                const core::Vector3Double probePosition =
                    makeColumnLocalWorldPosition(column, 2.5, baseDistanceMeters, 1.5);
                const double distanceMeters = evaluateGeologicalVolumeStackSignedDistanceMeters(
                    probePosition, baseDistanceMeters, cliffNormal, column, resolved.recipe, fineLod);
                if (offsetIndex > -25 && std::abs(distanceMeters - previousBoundaryDistance) > 0.15) {
                    std::fprintf(stderr, "[FAIL] P0.2 envelope boundary step=%.3f m at base=%.2f (archetype=%u)\n",
                                 std::abs(distanceMeters - previousBoundaryDistance), baseDistanceMeters,
                                 static_cast<unsigned>(identifier));
                    return false;
                }
                previousBoundaryDistance = distanceMeters;
            }
        }
    }

    // P0.3: Constant planetary axes must be sorted descending so argmax is slot 0 and 4->3 truncation drops min weight.
    const core::Vector3Double obliqueDip = core::normalizeVector({0.42, 0.58, 0.70});
    const auto axisSelection = terrainArchetypes::detail::selectConstantPlanetaryAxes(obliqueDip);
    for (std::size_t slot = 1U; slot < axisSelection.count; ++slot) {
        if (axisSelection.bindings[slot].weight > axisSelection.bindings[slot - 1U].weight + 1.0e-12) {
            std::fprintf(stderr, "[FAIL] P0.3 constant planetary axes not sorted descending\n");
            return false;
        }
    }

    // P0.4: 1-2 unit homogenized stratigraphy defers to conserved cyclic multi-horizon bedding (8-layer canyon).
    const WorldArchetypeContext canyonContext =
        makeFlagshipWorldContext(ArchetypeIdentifier::StratifiedFluvialIncision);
    simulation::columnStratigraphy::ColumnStratigraphyState twoUnitStratigraphy{};
    simulation::columnStratigraphy::initializeColumnStratigraphyState(twoUnitStratigraphy, 1U, 2U);
    simulation::columnStratigraphy::StratigraphicHorizonUnit homogenizedUnit{};
    homogenizedUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.0e5;
    homogenizedUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.0e5;
    homogenizedUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.0e5;
    homogenizedUnit.fineClasticMassPerAreaKilogramsPerSquareMeter = 1.0e5;
    homogenizedUnit.porosityFraction = 0.10f;
    homogenizedUnit.cementationFraction = 0.85f;
    homogenizedUnit.brittleDamageFraction = 0.10f;
    homogenizedUnit.basalUnconformitySharpness = 0.50f;
    simulation::columnStratigraphy::writeStratigraphicHorizonUnit(twoUnitStratigraphy, 0U, 0U, homogenizedUnit);
    simulation::columnStratigraphy::writeStratigraphicHorizonUnit(twoUnitStratigraphy, 0U, 1U, homogenizedUnit);
    twoUnitStratigraphy.activeUnitCount[0U] = 2U;
    const OwnedGeologicalColumnStack cyclicCanyon = prepareGeologicalColumnStack(canyonContext, &twoUnitStratigraphy);
    if (cyclicCanyon.horizonProfile.horizonCount < 6U) {
        std::fprintf(stderr, "[FAIL] P0.4 two-unit column collapsed cyclic horizons (%u < 6)\n",
                     static_cast<unsigned>(cyclicCanyon.horizonProfile.horizonCount));
        return false;
    }

    // P0.7: Band B cryosphere crevasses vary spatially (non-zero crevasse proximity variation across glacier surface).
    const WorldArchetypeContext glacierContext =
        makeRemainingMigratedContext(ArchetypeIdentifier::GlacialCryosphereTrough);
    OwnedGeologicalColumnStack glacierColumn = prepareGeologicalColumnStack(glacierContext);
    glacierColumn.columnStack.localCryosphereIceMask = 1.0f;
    glacierColumn.columnStack.localCryosphereCrevasseStrain = 0.60f;
    const ResolvedGeologicalStackRecipe glacierResolved =
        resolveArchetypeGeologicalStackRecipe(ArchetypeIdentifier::GlacialCryosphereTrough, glacierContext,
                                              makeSingleArchetypeWeight(ArchetypeIdentifier::GlacialCryosphereTrough));
    float minimumCrevasseRoughness = 1.0f;
    float maximumCrevasseRoughness = 0.0f;
    for (int stepIndex = 0; stepIndex < 80; ++stepIndex) {
        const core::Vector3Double position = makeColumnLocalWorldPosition(
            glacierColumn, static_cast<double>(stepIndex) * 0.45, 0.0, static_cast<double>(stepIndex) * 0.35);
        const GeologicalFieldSample bandBSample = evaluateGeologicalSurfaceProjection(
            position, glacierColumn.columnStack.radialUpUnit, glacierColumn, glacierResolved.recipe, fineLod);
        minimumCrevasseRoughness = std::min(minimumCrevasseRoughness, bandBSample.roughness);
        maximumCrevasseRoughness = std::max(maximumCrevasseRoughness, bandBSample.roughness);
    }
    if (!(maximumCrevasseRoughness - minimumCrevasseRoughness > 0.05f)) {
        std::fprintf(stderr, "[FAIL] P0.7 Band B cryosphere crevasses cancelled out (roughnessRange=%.4f)\n",
                     maximumCrevasseRoughness - minimumCrevasseRoughness);
        return false;
    }

    // P0.8: 55/45 land-to-land transition maintains activeWeight == 1.0 and blends recipes continuously.
    RegionalArchetypeWeights landBlendWeights{};
    landBlendWeights.primaryIdentifier = ArchetypeIdentifier::StratifiedFluvialIncision;
    landBlendWeights.isFallback = false;
    landBlendWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] = 0.55f;
    landBlendWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)] = 0.45f;
    const ResolvedGeologicalStackRecipe blendedLandRecipe =
        resolveArchetypeGeologicalStackRecipe(landBlendWeights.primaryIdentifier, canyonContext, landBlendWeights);
    if (!blendedLandRecipe.active || std::abs(blendedLandRecipe.activeWeight - 1.0f) > 1.0e-5f ||
        !(blendedLandRecipe.recipe.beddingTiltDegrees > 15.0 && blendedLandRecipe.recipe.beddingTiltDegrees < 35.0)) {
        std::fprintf(stderr, "[FAIL] P0.8 55/45 land blend dropped activeWeight=%.3f or failed recipe blend\n",
                     blendedLandRecipe.activeWeight);
        return false;
    }

    // P0.8b: Band B world normal reconstruction preserves opposite horizontal slope azimuths.
    const core::Vector3Double radialUp = core::normalizeVector({0.3, 0.8, 0.5});
    const core::Vector3Double eastFacing =
        terrainArchetypes::detail::reconstructBandBWorldNormalUnit(glm::vec3{0.6f, 0.8f, 0.0f}, radialUp);
    const core::Vector3Double westFacing =
        terrainArchetypes::detail::reconstructBandBWorldNormalUnit(glm::vec3{-0.6f, 0.8f, 0.0f}, radialUp);
    if (core::computeVectorLength(core::subtractVectors(eastFacing, westFacing)) < 1.0) {
        std::fprintf(stderr, "[FAIL] P0.8 Band B normal reconstruction collapsed horizontal azimuth\n");
        return false;
    }

    // P0.9: Revision signature reflects wind, fabric, override, and ocean wave fields; upper contact uses upper
    // sharpness.
    WorldArchetypeContext baseSignatureContext = canyonContext;
    const ArchetypeTileRevisionSignature baseSignature = computeArchetypeTileRevisionSignature(baseSignatureContext);
    WorldArchetypeContext windChangedContext = baseSignatureContext;
    windChangedContext.prevailingWindWorldVectorMetersPerSecond.coordinateX += 5.0;
    WorldArchetypeContext fabricChangedContext = baseSignatureContext;
    fabricChangedContext.lithosphereFabricStrength = 0.15;
    WorldArchetypeContext overrideChangedContext = baseSignatureContext;
    overrideChangedContext.hasGeologicalStackRecipeOverride = true;
    overrideChangedContext.geologicalStackRecipeOverride = &foldedThrustBedrockRecipe;
    if (computeArchetypeTileRevisionSignature(windChangedContext) == baseSignature ||
        computeArchetypeTileRevisionSignature(fabricChangedContext) == baseSignature ||
        computeArchetypeTileRevisionSignature(overrideChangedContext) == baseSignature) {
        std::fprintf(stderr, "[FAIL] P0.9 computeArchetypeTileRevisionSignature missed wind/fabric/override fields\n");
        return false;
    }

    OwnedGeologicalColumnStack thinBedColumn = makeStratifiedOverhangColumnFixture();
    thinBedColumn.horizonProfile.horizons[0U].thicknessMeters = 2.0;
    thinBedColumn.horizonProfile.horizons[0U].basalUnconformitySharpness = 0.0f;
    thinBedColumn.horizonProfile.horizons[1U].horizonTopDepthMeters = 2.0;
    thinBedColumn.horizonProfile.horizons[1U].thicknessMeters = 0.25;
    thinBedColumn.horizonProfile.horizons[1U].basalUnconformitySharpness = 1.0f;
    thinBedColumn.horizonProfile.horizons[2U].horizonTopDepthMeters = 2.25;
    GeologicalStackRecipe flatHorizonRecipe{};
    flatHorizonRecipe.subStrataThicknessVariance = 0.0;
    const double baseElevation = thinBedColumn.columnStack.baseMacroElevationMeters;
    const StratigraphicHorizonSample justBelowUpperContact =
        evaluateStratigraphicHorizons3D(StratigraphicWarpSample{.stratigraphicHeightMeters = baseElevation - 2.02},
                                        thinBedColumn, flatHorizonRecipe, false);
    const StratigraphicHorizonSample midThinBed =
        evaluateStratigraphicHorizons3D(StratigraphicWarpSample{.stratigraphicHeightMeters = baseElevation - 2.18},
                                        thinBedColumn, flatHorizonRecipe, false);
    if (!(justBelowUpperContact.layerHardness > midThinBed.layerHardness + 0.08f)) {
        std::fprintf(stderr, "[FAIL] P0.9 upper horizon contact sharpness failed on thin bed (%.3f vs %.3f)\n",
                     justBelowUpperContact.layerHardness, midThinBed.layerHardness);
        return false;
    }

    std::fprintf(stdout, "[INFO] GeologicalVolumeStack P0 regressions passed (P0.2/P0.3/P0.4/P0.7/P0.8/P0.9)\n");
    return true;
}

} // namespace derivean::engine::test::detail
