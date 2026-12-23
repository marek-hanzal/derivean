#pragma once

#include "column-hydrosphere/schema/DispersiveOceanWaveEvaluation.hpp"

namespace derivean::simulation::columnHydrosphere {

// Evaluates world-anchored spherical dispersive gravity waves (JONSWAP spectrum, Fenton & McKee dispersion, Airy
// shoaling, Stokes 2nd-order crest sharpening with exact zero mean, and McCowan/Miche wave breaking) on CPU.
[[nodiscard]] DispersiveOceanWaveSample evaluateDispersiveOceanWaveSurface(
    const DispersiveOceanWaveQuery& query) noexcept;

} // namespace derivean::simulation::columnHydrosphere
