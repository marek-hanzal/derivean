#include "petrology/fn/TephraFall.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/VolcanicRheology.hpp"

namespace derivean::petrology {
namespace {

constexpr double Pi = 3.14159265358979323846;

} // namespace

FallLaw fallLaw(const Fall& fall) {
    const double lean = dot(fall.stretch, fall.stretch);
    const double outerScale = core::exact::pow(1.0 - lean, -1.5);
    FallLaw law;
    law.peak = 1.0 / (2.0 * Pi * fall.length * fall.length * outerScale);
    if (fall.hole > 0) {
        const double inner = fall.length * fall.hole / (fall.length + fall.hole);
        const double innerRatio = inner / fall.length;
        const double innerScale = core::exact::pow(1.0 - lean * innerRatio * innerRatio, -1.5);
        // Exact 2D polar integral of exp(-(r - s·x)/L) * (1 - exp(-r/h)) normalized by outerScale.
        law.whole = fall.length * fall.length - (inner * inner) * (innerScale / outerScale);
    }
    return law;
}

double fallThickness(const Fall& fall, const FallLaw& law, core::Vec2 at) {
    const core::Vec2 offset = at - fall.vent;
    const double distance = length(offset);
    // An ellipse of equal thickness has the vent at one focus; without wind it is a circle.
    const double blanket = law.peak * core::exact::exp(-(distance - dot(fall.stretch, offset)) / fall.length);
    if (fall.hole <= 0) return fall.volume * blanket;
    // Around the jet the same law with a hollow over the vent, normalised to the same volume.
    return fall.volume * blanket * (1.0 - core::exact::exp(-distance / fall.hole)) * fall.length * fall.length / law.whole;
}

double fallThickness(const Fall& fall, core::Vec2 at) { return fallThickness(fall, fallLaw(fall), at); }

Fall coneFall(core::Vec2 vent, double volume) {
    Fall fall;
    fall.vent = vent;
    fall.volume = volume;
    fall.length = ConeLength * core::exact::cbrt(volume);
    fall.hole = VentShare * fall.length;
    return fall;
}

} // namespace derivean::petrology
