#pragma once

#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/StructuralFieldEvaluation.hpp"
#include "brittle-discontinuity/schema/StructuralShellSite.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"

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

// Evaluates the full seamless 3x3x3 shell-lattice structural field (macro + meso Okada discontinuities, Biot folding,
// and cross-cutting intrusions) anchored to crustMaterialOriginDirection with zero tile-boundary seams.
[[nodiscard]] StructuralFieldEvaluation evaluateBrittleDiscontinuityField(
    const TectonicStrainRegimeInput& queryInput) noexcept;

} // namespace derivean::engine::brittleDiscontinuity
