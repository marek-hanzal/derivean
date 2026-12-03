#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::volcanism {

// Source and developing cloud dimensions of an explosive volcanic eruption.
struct PlinianColumn {
    double heightM{};         // column top height above vent (m)
    double umbrellaRadiusM{}; // spreading umbrella anvil radius (m)
    double ventRadiusM{};     // gas-thrust stem radius at vent base (m)
    double neutralHeightM{};  // umbrella plane relative to the vent
    double umbrellaThicknessM{};
    double umbrellaOpticalDepth{};
    double ashAloftKg{};      // mass retained in the young umbrella before it is sheared away
    double heatWatts{};
    double ventTemperatureK{};
    geometry::Vec3 wind;           // ECEF tangent air velocity at the umbrella height (m/s)
    geometry::Vec3 umbrellaCentre; // unit direction; wind bends the rising column toward it
    double feedFraction{};    // transient optical weight of the remaining column after cutoff
    double riseBaseM{};       // bottom of the detached stem above the stopped vent
};

} // namespace derivean::volcanism
