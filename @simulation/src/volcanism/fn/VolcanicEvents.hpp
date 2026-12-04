#pragma once

#include "seismology/type/GeoEvents.hpp"
#include "volcanism/type/VolcanicContext.hpp"

#include <span>
#include <vector>

namespace derivean::volcanism {

// Extracts well-spaced volcanic arc and mafic vents (or reuses cached planet vents).
std::vector<seismology::GeoSite> extractVolcanicSites(const VolcanicSiteInput& input);

// Evaluates all deterministically active chamber-fed volcanic eruptions at calendarSeconds.
std::vector<seismology::GeoEvent> activeVolcanicEruptions(std::span<const seismology::GeoSite> sites,
                                                          double calendarSeconds);

} // namespace derivean::volcanism
