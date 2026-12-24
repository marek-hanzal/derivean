#pragma once

#include "column-tectonics/schema/ColumnDeformationFieldSnapshot.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::columnTectonics {

// Evaluates continuous Killing-invariant horizontal deformation invariants, orthographic topographic gradients,
// spatially coherent unit principal strike directions, signed cross-strike scarp polarity, incident edge damage,
// and crustal thickness/composition scalars purely from immutable PlanetColumns state in deterministic O(N) time.
[[nodiscard]] ColumnDeformationFieldSnapshot evaluateColumnDeformationField(
    const planetColumns::PlanetColumns& columns);

} // namespace derivean::simulation::columnTectonics
