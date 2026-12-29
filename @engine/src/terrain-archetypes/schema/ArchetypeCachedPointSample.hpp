#pragma once

#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/GeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

#include <variant>

namespace derivean::engine::terrainArchetypes {

// Compact single-vertex cache of the dominant land archetype's evaluated PointSample so CDLOD vertex packing and
// companion fluid sampling reuse Pass-1 field work without re-evaluating heavy geomorphology fields 2-3x per vertex.
struct ArchetypeCachedPointSample {
    using PayloadVariant = std::variant<std::monostate, detail::OrogenicReliefPointSample,
                                        detail::StratifiedIncisionPointSample, detail::GlacialCryospherePointSample,
                                        detail::JointedArenitePointSample, detail::CarbonateCascadePointSample,
                                        detail::HumusCanopyFloorPointSample, detail::BolideImpactPointSample>;

    ArchetypeIdentifier cachedIdentifier = ArchetypeIdentifier::Fallback;
    double horizontalFilterWidthMeters = 0.0;
    bool valid = false;
    PayloadVariant payload{};
    bool hasGeologicalFieldSample = false;
    float geologicalStackWeight = 0.0f;
    double geologicalStackCachedUpwardCosine = 1.0;
    GeologicalStackRecipe geologicalStackRecipe{};
    GeologicalColumnMacroCoupling geologicalColumnMacroCoupling{};
    GeologicalFieldSample geologicalFieldSample{};
};

} // namespace derivean::engine::terrainArchetypes
