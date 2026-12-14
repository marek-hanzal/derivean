#pragma once
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::simulation::refinement {
// Apply directed enclosure to the exact value without changing the thread's rounding mode.
[[nodiscard]] inline std::optional<double> finiteOutwardBound(const boost::multiprecision::cpp_rational& exact,
                                                              bool upper) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const double rounded = world::roundRationalToBinary64(exact);
    const double direction = upper ? infinity : -infinity;
    if (!std::isfinite(rounded)) {
        return rounded == direction ? std::nullopt : std::optional(std::nextafter(rounded, direction));
    }
    const auto exactRounded = world::rationalCoordinate(rounded);
    const double outward =
        (upper ? exactRounded < exact : exactRounded > exact) ? std::nextafter(rounded, direction) : rounded;
    return std::isfinite(outward) ? std::optional(outward) : std::nullopt;
}
} // namespace derivean::simulation::refinement
