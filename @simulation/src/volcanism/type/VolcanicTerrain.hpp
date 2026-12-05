#pragma once

#include "seismology/type/GeoEvents.hpp"

namespace derivean::volcanism {

struct VolcanicVent {
    seismology::GeoSite site;
    bool operator==(const VolcanicVent&) const = default;
};

} // namespace derivean::volcanism
