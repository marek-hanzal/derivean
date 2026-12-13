#pragma once

#include "world-terrain/fn/RiftSection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::world::rift {

// Opposite strict signs bracket one crossing. Most planetary arcs are
// locally straight. Try a secant estimate, a correction and a neighbour
// before falling back to bisection (Temme, DLMF §3.8(iii), Eq. 3.8.6).
inline double crossing(double start, double finish, double first, double last, const auto& value) noexcept {
    for (unsigned iteration = 0;; ++iteration) {
        double position = std::midpoint(start, finish);
        if (position == start || position == finish) {
            return std::abs(first) <= std::abs(last) ? start : finish;
        }
        if (iteration < 3) {
            // Interpolate from the closer end to preserve a short distance.
            if (std::abs(first) > std::abs(last)) {
                std::swap(start, finish);
                std::swap(first, last);
            }
            position = start + (finish - start) * (first / (first - last));
            if (position == start) {
                position = std::nextafter(start, finish);
            }
        }
        const double residual = value(position);
        if (residual == 0.) {
            return position;
        }
        if ((residual > 0.) == (first > 0.)) {
            start = position;
            first = residual;
        } else {
            finish = position;
            last = residual;
        }
    }
}

// On a great circle x/R = g/sqrt(1+g²), g = A sin(y/R) + B cos(y/R).
// Thus x'' has the opposite sign to x. Between zeros of x and bends of
// the linear scale k, |x| - distance*k is concave in y. Even when both
// endpoints are inside a lip, the arc may leave and then re-enter it.
inline void forEachTipInterval(const TerrainRift& profile, double lower, double upper, const auto& transverse,
                               const auto& scale, const auto& derivative, const auto& integrate) noexcept {
    // At most two roots for each of the three absolute distances.
    std::array<double, 8> cuts{lower, upper};
    auto end = cuts.begin() + 2;
    const double width = riftHalfWidthMeters(profile);
    const double lowerDistance = std::abs(transverse(lower));
    const double upperDistance = std::abs(transverse(upper));
    const double lowerScale = scale(lower);
    const double upperScale = scale(upper);
    for (double distance : {width, profile.halfBaseMeters, profile.halfMouthMeters}) {
        if (distance == 0.) {
            continue;
        }
        const auto residual = [&](double parameter) {
            return std::abs(transverse(parameter)) - distance * scale(parameter);
        };
        const double first = lowerDistance - distance * lowerScale;
        const double last = upperDistance - distance * upperScale;
        if ((first < 0. && last > 0.) || (first > 0. && last < 0.)) {
            *end++ = crossing(lower, upper, first, last, residual);
            continue;
        }
        if (first > 0. || last > 0.) {
            continue;
        }
        const auto slope = [&](double parameter) {
            return derivative(parameter, distance);
        };
        const double firstSlope = slope(lower);
        const double lastSlope = slope(upper);
        if (firstSlope <= 0. || lastSlope >= 0.) {
            continue;
        }
        const double peak = crossing(lower, upper, firstSlope, lastSlope, slope);
        const double maximum = residual(peak);
        if (maximum > 0. && first < 0.) {
            *end++ = crossing(lower, peak, first, maximum, residual);
        }
        if (maximum > 0. && last < 0.) {
            *end++ = crossing(peak, upper, maximum, last, residual);
        }
    }
    std::sort(cuts.begin(), end);
    for (auto cut = cuts.begin() + 1; cut != end; ++cut) {
        const double start = *(cut - 1);
        const double middle = std::midpoint(start, *cut);
        if (*cut > start && std::abs(transverse(middle)) < width * scale(middle)) {
            integrate(start, *cut);
        }
    }
}

} // namespace derivean::world::rift
