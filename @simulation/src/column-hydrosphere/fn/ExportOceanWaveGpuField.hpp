#pragma once

#include "column-hydrosphere/schema/DispersiveOceanWaveEvaluation.hpp"
#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"

namespace derivean::simulation::columnHydrosphere {

// Exports the authoritative 64x64 two-scale directional JONSWAP analytic wave grids (normalized elevation, Hilbert
// conjugate, and periodic 4th-order horizontal/vertical derivatives) packed as IEEE-754 binary16 RGBA tiles along with
// the dominant stereographic cube-face frame and physical slope/capillary statistics for GPU shading and displacement.
[[nodiscard]] OceanWaveGpuFieldSnapshot exportOceanWaveGpuFieldSnapshot(const DispersiveOceanWaveQuery& query) noexcept;

} // namespace derivean::simulation::columnHydrosphere
