#pragma once

#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"
#include "meso-evolution/schema/PlanetaryTilePhysicalSummary.hpp"

namespace derivean::terrain::meso_evolution {

// Pure deterministic 100% data-driven compiler mapping continuous physical observables across a planetary tile into
// the 11 uniform physical operator parameter structs of MesoEvolutionRecipe.
// Inactive processes receive weight == 0.0F and iterationCount == 0U (zero GPU passes).
// Keeps the macro tectonic elevation silhouette strictly preserving relative to the planetary external seed so
// distant mountains never rise or sink when entering the live 20 km x 20 km Meso surface window.
[[nodiscard]] MesoEvolutionRecipe compilePlanetaryMesoTileRecipe(const PlanetaryTilePhysicalSummary& summary,
                                                                 const PlanetaryMesoTileKey& tileKey) noexcept;

} // namespace derivean::terrain::meso_evolution
