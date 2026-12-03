#pragma once

#include <array>
#include <cstddef>
#include <numeric>

namespace derivean::radiation {

inline constexpr std::size_t CloudLatitudeBands = 4;

struct GeologicalCloud {
    // Each latitude band's contribution per square metre of the whole globe.
    std::array<double, CloudLatitudeBands> liquidKgM2{}, iceKgM2{};
    double enthalpyJm2{}; // sensible heat at the cloud's temperature relative to the liquid datum, including ice fusion
    double shortwaveAbsorptionDelta{}; // change in the fraction of incident sunlight absorbed
    double longwaveWm2{}; // net cloud correction to the clear outgoing flux in the accepted solve

    double massKgM2() const {
        return std::accumulate(liquidKgM2.begin(), liquidKgM2.end(), 0.0) +
               std::accumulate(iceKgM2.begin(), iceKgM2.end(), 0.0);
    }
    bool operator==(const GeologicalCloud&) const = default;
};

} // namespace derivean::radiation
