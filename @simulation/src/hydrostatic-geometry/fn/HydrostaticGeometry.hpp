#pragma once
#include "hydrostatic-geometry/schema/GeometryError.hpp"
#include "hydrostatic-geometry/schema/GeometryLayer.hpp"
#include "hydrostatic-geometry/schema/HydrostaticGeometry.hpp"
#include <expected>

namespace derivean::simulation::hydrostatic {
// Center outward. Each of 20 * 4^surfaceRefinements faces owns a central tetrahedron
// and three per subsequent layer. Order is layer, face, then inner to outer tetrahedron.
// The empty margin changes only S01 index coverage.
[[nodiscard]] std::expected<HydrostaticGeometry, GeometryError> buildHydrostaticGeometry(
    std::span<const GeometryLayer> layers, unsigned surfaceRefinements, double emptyMarginMeters);
} // namespace derivean::simulation::hydrostatic
