#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "meso-evolution/schema/PlanetaryMesoSeedGrid.hpp"
#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::terrain::meso_evolution {

// Evaluates a deterministic 128x128 world-locked haloed planetary seed grid on core::WorkQueue (bitwise 1T == NT).
// Consumes authoritative planetary elevation, #661 Regional/Meso multiscale fields, #687 prevailing wind and preserved
// impact basin fields, and matches ColumnContextClipmap macro elevation so inside/outside the 20x20 km Meso window has
// zero DC horizon step.
[[nodiscard]] PlanetaryMesoSeedGrid samplePlanetaryMesoSeedGrid(
    const PlanetaryMesoTileKey& tileKey, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::terrain::meso_evolution
