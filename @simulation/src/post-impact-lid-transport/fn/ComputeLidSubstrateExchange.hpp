#pragma once

#include "post-impact-lid-transport/schema/LidSubstrateExchange.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] inline double communicatingLidAreaSquareMeters(double centralArea, double surroundingArea) noexcept {
    return centralArea * (surroundingArea / (centralArea + surroundingArea));
}

// Use the fixed-volume frame of the central bank and its surrounding mantle reservoir.
[[nodiscard]] inline LidSubstrateExchange computeLidSubstrateExchange(double centralArea, double surroundingArea,
                                                                      double relativeDisplacementMeters) noexcept {
    const double transferredVolume =
        communicatingLidAreaSquareMeters(centralArea, surroundingArea) * relativeDisplacementMeters;
    return {transferredVolume / centralArea, -transferredVolume / surroundingArea};
}

} // namespace derivean::simulation::postImpact
