#pragma once

#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeComposition.hpp"

#include <array>

namespace derivean::engine::terrainArchetypes {

// Single declarative table mapping every ArchetypeIdentifier to its Layer 3 VolumeStack preset and Band A/B budgets.
// Indexed strictly by archetypeIdentifierIndex(identifier).
inline constexpr std::array<RegionalArchetypeComposition, archetypeIdentifierCount> regionalArchetypeCompositionTable{{
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::Fallback,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::MoltenSilicateOcean,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::LiquidWaterOcean,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::OrogenicFoldBelt,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &foldedThrustBedrockRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 720.0,
        .scaleReferenceTopOffsetByVigor = false,
        .threeDimensionalMacroAmplitudeMeters = 3.6,
        .threeDimensionalCachedClampMeters = 3.6,
        .threeDimensionalSurfaceWindowInnerMeters = 1.5,
        .threeDimensionalSurfaceWindowOuterMeters = 6.0,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::StratifiedFluvialIncision,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &stratifiedEscarpmentRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 535.0,
        .scaleReferenceTopOffsetByVigor = true,
        .threeDimensionalNyquistWavelengthMeters = 14.0,
        .threeDimensionalSecondaryNyquistWavelengthMeters = 9.5,
        .threeDimensionalMacroAmplitudeMeters = 3.0,
        .threeDimensionalCachedClampMeters = 2.0,
        .threeDimensionalSurfaceWindowInnerMeters = 3.5,
        .threeDimensionalSurfaceWindowOuterMeters = 11.5,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::GlacialCryosphereTrough,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &cryosphereScouredBedrockRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 680.0,
        .scaleReferenceTopOffsetByVigor = true,
        .threeDimensionalNyquistWavelengthMeters = 12.0,
        .threeDimensionalMacroAmplitudeMeters = 2.4,
        .threeDimensionalCachedClampMeters = 1.7,
        .threeDimensionalSurfaceWindowInnerMeters = 2.5,
        .threeDimensionalSurfaceWindowOuterMeters = 9.5,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::JointedArenitePillarField,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &jointedBlockyBedrockRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 80.0,
        .scaleReferenceTopOffsetByVigor = true,
        .basalArchApertureHeightMeters = 24.0,
        .basalArchSpanWidthMeters = 18.0,
        .basalArchCellSpacingMeters = 58.0,
        .basalArchFloorClearanceMeters = 12.0,
        .threeDimensionalNyquistWavelengthMeters = 26.0,
        .threeDimensionalMacroAmplitudeMeters = 2.4,
        .threeDimensionalCachedClampMeters = 2.1,
        .threeDimensionalSurfaceWindowInnerMeters = 5.5,
        .threeDimensionalSurfaceWindowOuterMeters = 15.0,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::CarbonateCascadeTerrace,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &precipitatedCarbonateTerraceRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 180.0,
        .scaleReferenceTopOffsetByVigor = true,
        .threeDimensionalNyquistWavelengthMeters = 12.5,
        .threeDimensionalMacroAmplitudeMeters = 2.0,
        .threeDimensionalCachedClampMeters = 1.35,
        .threeDimensionalSurfaceWindowInnerMeters = 3.0,
        .threeDimensionalSurfaceWindowOuterMeters = 9.5,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::HumusCanopyFloor,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &mantledHillslopeRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 90.0,
        .scaleReferenceTopOffsetByVigor = true,
        .threeDimensionalNyquistWavelengthMeters = 12.5,
        .threeDimensionalMacroAmplitudeMeters = 1.55,
        .threeDimensionalCachedClampMeters = 1.25,
        .threeDimensionalSurfaceWindowInnerMeters = 2.5,
        .threeDimensionalSurfaceWindowOuterMeters = 8.5,
    },
    RegionalArchetypeComposition{
        .identifier = ArchetypeIdentifier::BolideImpactField,
        .isLandVolumeStackArchetype = true,
        .hasSelfManagedSurficialOptics = true,
        .baseGeologicalStackRecipe = &impactFracturedBedrockRecipe,
        .stratigraphicReferenceTopOffsetBaseMeters = 280.0,
        .scaleReferenceTopOffsetByVigor = true,
        .threeDimensionalNyquistWavelengthMeters = 14.5,
        .threeDimensionalMacroAmplitudeMeters = 1.85,
        .threeDimensionalCachedClampMeters = 1.85,
        .threeDimensionalSurfaceWindowInnerMeters = 2.5,
        .threeDimensionalSurfaceWindowOuterMeters = 8.5,
    },
}};

[[nodiscard]] inline const RegionalArchetypeComposition& lookupRegionalArchetypeComposition(
    ArchetypeIdentifier identifier) noexcept {
    return regionalArchetypeCompositionTable[archetypeIdentifierIndex(identifier)];
}

} // namespace derivean::engine::terrainArchetypes
