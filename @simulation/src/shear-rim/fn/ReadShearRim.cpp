#include "shear-rim/fn/ReadShearRim.hpp"

#include <algorithm>

namespace derivean::simulation::shearFracture {

ShearRimReading readShearRim(const CoupledShearReading& shear) noexcept {
    ShearRimReading result{};
    double lastFractureAge = 0.0;
    for (const auto& contact : shear.contacts) {
        if (contact.loading.strikeLengthMeters == 0.0) {
            continue;
        }
        ++result.contactCount;
        const auto shallowAge = contact.bands.front().fractureAgeSeconds;
        const auto deepAge = contact.bands.back().fractureAgeSeconds;
        if (!shallowAge || !deepAge || contact.loading.sharedSolidDepthMeters == 0.0) {
            continue;
        }
        ++result.throughCutContactCount;
        lastFractureAge = std::max({lastFractureAge, *shallowAge, *deepAge});
    }
    if (result.contactCount >= 3 && result.throughCutContactCount == result.contactCount) {
        result.throughCutAgeSeconds = lastFractureAge;
    }
    return result;
}

} // namespace derivean::simulation::shearFracture
