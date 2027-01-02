#pragma once

namespace derivean::engine::regionalLandscape {

// Coarse surface-query filter width threshold [m] above which sub-100 m crater and surface micro-detail synthesis
// is skipped (retained as a shared filter-width constant for @render surface probes).
inline constexpr double mesoscaleFilterWidthEndMeters = 96.0;

} // namespace derivean::engine::regionalLandscape
