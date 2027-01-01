#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/schema/GeochemicalMaterialClassificationInput.hpp"
#include "terrain-archetypes/schema/GeochemicalMaterialClassificationResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Deterministically projects conserved mineralogical shares, burial pressure/heat proxy, strain/damage, oxidation,
// and stratigraphic depth into the 28-row material inventory without per-material physics branches.
[[nodiscard]] GeochemicalMaterialClassificationResult classifyStratigraphicHorizonMaterial(
    const GeochemicalMaterialClassificationInput& input) noexcept;

// Deterministically projects planetary column chemistry + #661 multiscale geometric fields (Regional, Meso, Site)
// into surficial cover classes (peat humus, river cobble/gravel, desiccated clay crust, ferruginous laterite,
// chalk/travertine precipitate, volcanic tuff/scoria) while preserving baseline classes outside those regimes.
[[nodiscard]] GeochemicalMaterialClassificationResult classifySurficialCoverMaterial(
    const WorldArchetypeContext& worldContext, const multiscaleField::MultiscaleFieldContext& multiscaleContext,
    std::uint8_t baselineMatterClass) noexcept;

} // namespace derivean::engine::terrainArchetypes
