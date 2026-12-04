#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/type/OceanState.hpp"
#include "tsunami/type/Tsunami.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::grid { struct IcoGrid; }

namespace derivean::tsunami {

inline constexpr double TsunamiHistorySeconds = 48.0 * 3600.0;
inline constexpr double TsunamiCatalogueStepSeconds = 60.0;

inline bool tsunamiCatalogueDue(const TsunamiState& state, double calendarSeconds, bool bathymetryChanged = false) {
    return bathymetryChanged || !state.initialized || calendarSeconds >= state.nextCatalogueCheck;
}

TsunamiRoute routeTsunami(const grid::IcoGrid* grid, const ocean::OceanState& ocean,
                          std::span<const float> elevation, int32_t source);

void updateTsunamis(TsunamiState& state, const grid::IcoGrid* grid, const ocean::OceanState& ocean,
                    std::span<const float> elevation, double calendarSeconds,
                    std::span<const TsunamiEvent> events, bool bathymetryChanged = false);

// Samples a wet position or the water immediately offshore of a coastal triangle.
// The caller owns sub-grid hydraulic connectivity and actual local water depth.
std::vector<TsunamiSignal> tsunamiSignals(const TsunamiState& state, const grid::IcoGrid* grid,
                                          const ocean::OceanState& ocean, std::span<const float> elevation,
                                          geometry::Vec3 unitDir, double calendarSeconds, double marginMeters = 0.0);

TsunamiSample sampleTsunami(const TsunamiState& state, const grid::IcoGrid* grid,
                            const ocean::OceanState& ocean, std::span<const float> elevation,
                            geometry::Vec3 unitDir, double depth, double calendarSeconds);

} // namespace derivean::tsunami
