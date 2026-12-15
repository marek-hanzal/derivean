#pragma once
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/schema/AxisProjection.hpp"
#include "moving-contact/schema/ContactInstant.hpp"
#include <algorithm>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace derivean::world::moving {
namespace contactGeometry {
inline ExactPosition advance(ExactPosition origin, const ExactPosition& displacement,
                             const boost::multiprecision::cpp_rational& fraction) {
    for (std::size_t coordinate = 0; coordinate < origin.size(); ++coordinate) {
        origin[coordinate] += fraction * displacement[coordinate];
    }
    return origin;
}

inline ExactPosition position(const DirectedSegment& path, const boost::multiprecision::cpp_rational& time) {
    const auto start = exactPlanePosition(path.front());
    return advance(start, faceDifference(exactPlanePosition(path.back()), start), time);
}

inline int signChanges(std::span<const Integer> coefficients) {
    int previous = 0, count = 0;
    for (const auto& coefficient : coefficients) {
        const int sign = coefficient.sign();
        if (sign != 0) {
            count += previous == -sign;
            previous = sign;
        }
    }
    return count;
}

// On the prefix t = u/(1-u) maps the interior to t > 0. One sign change gives a unique positive root.
// Compare that root with the competitor's root without rounding either one (docs/motion-crossing.md).
inline bool keepsSignAfterRoot(const Cubic& crossing, const Cubic& values) {
    const int changes = signChanges(values);
    if (changes != 1) {
        return changes == 0;
    }
    Cubic first{crossing[0], 3 * crossing[1], 3 * crossing[2], crossing[3]};
    Cubic second{values[0], 3 * values[1], 3 * values[2], values[3]};
    std::span<Integer> root{first}, test{second};
    int wanted = values.back().sign();
    for (;;) {
        // Positive scaling and subtraction of a multiple of the divisor preserve the sign at its root.
        while (test.size() >= root.size()) {
            const Integer scale = abs(root.back());
            const Integer multiple = root.back().sign() * test.back();
            const auto shift = test.size() - root.size();
            for (std::size_t index = 0; index < test.size(); ++index) {
                test[index] *= scale;
                if (index >= shift) {
                    test[index] -= multiple * root[index - shift];
                }
            }
            while (!test.empty() && test.back() == 0) {
                test = test.first(test.size() - 1);
            }
        }
        if (test.empty()) {
            return true; // Common root. The competitor has its final sign immediately afterward.
        }
        const int reversals = signChanges(test);
        if (reversals != 1) {
            return reversals == 0 && test.back().sign() == wanted;
        }
        // Swap the two single-root polynomials. Exactly one is past its root unless the roots coincide.
        wanted *= -root.back().sign() * test.back().sign();
        std::swap(test, root);
    }
}

inline bool excludesSeparation(const AxisProjection& axis, const Cubic& crossing, bool strict) {
    bool active = false;
    int sign = 0;
    for (const auto& [edge, values] : axis.distances) {
        if (values == Cubic{}) {
            if (strict) {
                return true;
            }
            continue;
        }
        active = true;
        const int next = values.back().sign();
        if (next != 0 && next != sign && keepsSignAfterRoot(crossing, values)) {
            if (sign != 0) {
                return true;
            }
            sign = next;
        }
    }
    return !active;
}

inline bool certifiedCrossing(std::span<const AxisProjection> prefix, std::size_t selected, int direction, bool strict,
                              Edge witness) {
    const auto& distances = prefix[selected].distances;
    const auto found = std::ranges::find_if(distances, [&](const auto& entry) {
        return entry.first == witness;
    });
    if (found == distances.end() || found->second.back().sign() != -direction || signChanges(found->second) != 1) {
        return false;
    }
    const auto& crossing = found->second;
    // At every other loss of this separator the witness must have crossed already or simultaneously.
    for (const auto& [edge, other] : distances) {
        if (edge == witness || std::ranges::none_of(other, [&](const Integer& value) {
                return value.sign() == -direction;
            })) {
            continue;
        }
        if (other.back().sign() != -direction || signChanges(other) != 1 || !keepsSignAfterRoot(other, crossing)) {
            return false;
        }
    }
    for (const auto& axis : prefix) {
        if (&axis != &prefix[selected] && !excludesSeparation(axis, crossing, strict)) {
            return false;
        }
    }
    return true;
}
} // namespace contactGeometry

// Return the proposed site and the generating corner pair so the sweep can prove their priority together.
[[nodiscard]] std::optional<std::pair<ContactInstant, Edge>> contactLocation(
    const CornerPaths& paths, const AxisProjection& projection, int direction, double lower,
    const boost::multiprecision::cpp_rational& upper);

// Pairs of surface sites along the event normal at sampleFraction. These are geometric candidates only.
// The impulse solver must check closure and spatial resolution separately for each pair.
[[nodiscard]] std::vector<std::pair<ExactPosition, ExactPosition>> projectedContactSites(const CornerPaths& paths,
                                                                                         const ContactInstant& instant);
} // namespace derivean::world::moving
