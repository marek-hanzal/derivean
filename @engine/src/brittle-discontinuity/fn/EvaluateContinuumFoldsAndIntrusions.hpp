#pragma once

#include "brittle-discontinuity/schema/ContinuumFoldField.hpp"
#include "brittle-discontinuity/schema/CrossCuttingIntrusionBody.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"

namespace derivean::engine::brittleDiscontinuity {

// Computes Biot (1961) dominant viscous buckle-fold wavelength lambda_d = 2 * pi * h * (eta_layer / (6 *
// eta_medium))^(1/3) clamped to supported continuum mesoscale bounds (Biot 1961, GSA Bulletin 72(11):1595-1620;
// docs/credits.md).
[[nodiscard]] double evaluateBiotDominantFoldWavelengthMeters(double competentLayerThicknessMeters,
                                                              double effectiveLayerViscosityContrast) noexcept;

// Evaluates seamless 3x3x3 shell-lattice compressional fold warping anchored to crustMaterialOriginDirection.
[[nodiscard]] ContinuumFoldField evaluateContinuumFoldField(const TectonicStrainRegimeInput& regimeInput) noexcept;

// Evaluates seamless 3x3x3 shell-lattice cross-cutting intrusive sheet dikes and cylindrical conduits with
// host-rock contact-cementation aureoles gated on meltIntrusionPotentialFraction.
[[nodiscard]] CrossCuttingIntrusionBody evaluateCrossCuttingIntrusionField(
    const TectonicStrainRegimeInput& regimeInput) noexcept;

} // namespace derivean::engine::brittleDiscontinuity
