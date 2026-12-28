#pragma once

#include "brittle-discontinuity/schema/ContinuumFoldField.hpp"
#include "brittle-discontinuity/schema/PreparedShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/StructuralFieldEvaluation.hpp"
#include "brittle-discontinuity/schema/StructuralShellSite.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "brittle-discontinuity/schema/TileStructuralShellCache.hpp"

#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::brittleDiscontinuity {

// Synthesizes a deterministic planet-anchored ShearDiscontinuityPlane at a shell-lattice site from local continuum
// strain regime (compressional thrust, extensional normal, or transcurrent strike-slip).
[[nodiscard]] ShearDiscontinuityPlane synthesizeShellDiscontinuityPlane(
    const StructuralShellSite& shellSite, const TectonicStrainRegimeInput& siteRegimeInput,
    bool isMacroScaleTier) noexcept;

// Evaluates an explicit set of planet-anchored ShearDiscontinuityPlanes together with Biot (1961) continuum folding
// and cross-cutting intrusions, producing the inverse Lagrangian stratigraphic mapping x -> x - Delta_u(x).
[[nodiscard]] StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithPlanes(
    const TectonicStrainRegimeInput& queryInput,
    std::span<const ShearDiscontinuityPlane> explicitDiscontinuityPlanes) noexcept;

// Evaluates tile-hoisted PreparedShearDiscontinuityPlanes together with optional precomputed elevation-invariant
// ContinuumFoldField and tile-scoped intrusion shell cache (0-ULP bitwise identical to full evaluation).
[[nodiscard]] StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithPreparedPlanes(
    const TectonicStrainRegimeInput& queryInput, std::span<const PreparedShearDiscontinuityPlane> preparedPlanes,
    const ContinuumFoldField* precomputedFoldField, const TileStructuralShellCache* intrusionShellCache) noexcept;

// Evaluates only the summed vertical Okada shear offset across tile-hoisted PreparedShearDiscontinuityPlanes, skipping
// continuum fold and cross-cutting intrusion queries when only vertical scarp elevation offset is needed.
[[nodiscard]] double evaluatePreparedShearVerticalOffsetOnly(
    const glm::dvec3& queryOriginDirection, double queryElevationMeters, double planetRadiusMeters,
    std::span<const PreparedShearDiscontinuityPlane> preparedPlanes) noexcept;

// Evaluates the full seamless 3x3x3 shell-lattice structural field (macro + meso Okada discontinuities, Biot folding,
// and cross-cutting intrusions) anchored to crustMaterialOriginDirection with zero tile-boundary seams.
[[nodiscard]] StructuralFieldEvaluation evaluateBrittleDiscontinuityField(
    const TectonicStrainRegimeInput& queryInput) noexcept;

// Evaluates the full seamless 3x3x3 shell-lattice structural field using tile-scoped shell caches and optional
// precomputed elevation-invariant fold evaluation (0-ULP bitwise identical).
[[nodiscard]] StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithCaches(
    const TectonicStrainRegimeInput& queryInput, const TileStructuralShellCache* macroShearShellCache,
    const TileStructuralShellCache* mesoShearShellCache, const ContinuumFoldField* precomputedFoldField,
    const TileStructuralShellCache* intrusionShellCache) noexcept;

} // namespace derivean::engine::brittleDiscontinuity
