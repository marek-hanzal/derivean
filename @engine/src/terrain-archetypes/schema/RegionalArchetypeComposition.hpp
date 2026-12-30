#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

namespace derivean::engine::terrainArchetypes {

// Declarative composition record binding each regional archetype to its 3D VolumeStack recipe, Band A detail window,
// basal arch parameters, and surficial optics ownership without procedural archetype switch duplication.
struct RegionalArchetypeComposition {
    ArchetypeIdentifier identifier = ArchetypeIdentifier::Fallback;
    bool isLandVolumeStackArchetype = false;
    bool hasSelfManagedSurficialOptics = false;
    const GeologicalStackRecipe* baseGeologicalStackRecipe = nullptr;
    double stratigraphicReferenceTopOffsetBaseMeters = 0.0;
    bool scaleReferenceTopOffsetByVigor = false;
    double basalArchApertureHeightMeters = 0.0;
    double basalArchSpanWidthMeters = 0.0;
    double basalArchCellSpacingMeters = 0.0;
    double basalArchFloorClearanceMeters = 0.0;
    double threeDimensionalNyquistWavelengthMeters = 0.0;
    double threeDimensionalSecondaryNyquistWavelengthMeters = 0.0;
    double threeDimensionalMacroAmplitudeMeters = 0.0;
    double threeDimensionalCachedClampMeters = 0.0;
    double threeDimensionalSurfaceWindowInnerMeters = 0.0;
    double threeDimensionalSurfaceWindowOuterMeters = 0.0;
};

} // namespace derivean::engine::terrainArchetypes
