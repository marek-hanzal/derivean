#pragma once

#include "core/type/Vec.hpp"

namespace derivean::petrology {

// Proximal or wind-stretched tephra fallout distribution around a vent.
struct Fall {
    core::Vec2 vent;          // m, local horizontal position
    double volume{};    // m³ of deposit
    double length{};    // m, e-folding distance of its thickness
    double hole{};      // m, e-folding width of the jet over the vent where nothing falls; 0 for none
    core::Vec2 stretch;       // downwind, shorter than one: elliptical contours with the vent at a focus
};

// Precomputed normalisation terms for evaluating a Fall at many points.
struct FallLaw {
    double peak{};    // 1/m², thickness per unit volume at the vent before the central hollow
    double whole{};   // m², spread remaining after subtracting the hollow over the vent
};

FallLaw fallLaw(const Fall& fall);
double fallThickness(const Fall& fall, const FallLaw& law, core::Vec2 at);
double fallThickness(const Fall& fall, core::Vec2 at);

// Proximal tephra fallout belonging to a deposit of `volume` m³.
Fall coneFall(core::Vec2 vent, double volume);

} // namespace derivean::petrology
