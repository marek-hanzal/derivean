#include "moving-contact/fn/Projection.hpp"
#include "moving-contact/constant/ContactAxes.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::world::moving {
namespace {
DirectedSegment segment(const CornerPaths& paths, Edge edge, std::size_t time) {
    return {paths[edge[0]][time], paths[edge[1]][time]};
}

// Each coefficient is a positive combination of endpoint triple products.
// A sign disagreement just sends the axis to the exact polynomial test.
bool consistent(const CornerPaths& paths, ContactAxis axis, Edge offset, bool allowBoundary, int& direction) {
    bool zeroAtEnd = false;
    for (unsigned choice : {7, 0, 1, 2, 3, 4, 5, 6}) {
        const int sign =
            orientationSign(segment(paths, axis.first, choice & 1U), segment(paths, axis.second, (choice >> 1U) & 1U),
                            segment(paths, offset, choice >> 2U));
        if (sign == 0) {
            if (choice == 7) {
                if (!allowBoundary) {
                    return false;
                }
                zeroAtEnd = true;
            }
        } else if (zeroAtEnd || direction == -sign) {
            return false;
        } else {
            direction = sign;
        }
    }
    return true;
}

bool separates(const CornerPaths& paths, ContactAxis axis, bool knownTouch) {
    int direction = 0;
    for (std::size_t from = 0; from < 4; ++from) {
        if (representative(axis, from) != from) {
            continue;
        }
        for (std::size_t to = 4; to < 8; ++to) {
            if (representative(axis, to) != to) {
                continue;
            }
            if (knownTouch && paths[from] == paths[to]) {
                continue;
            }
            if (!consistent(paths, axis, {from, to}, knownTouch, direction)) {
                return false;
            }
        }
    }
    return direction != 0;
}

bool regular(const Cubic& values, int sign, unsigned depth) {
    if (values.front().sign() != sign || values.back().sign() != sign) {
        return false;
    }
    if (values[1].sign() != -sign && values[2].sign() != -sign) {
        return true;
    }
    return depth > 0 && regular(halfInterval(values, false), sign, depth - 1) &&
           regular(halfInterval(values, true), sign, depth - 1);
}
} // namespace

Cubic projectedDistance(const CornerPaths& paths, ContactAxis axis, Edge offset) {
    int exponent = std::numeric_limits<int>::max();
    for (auto edge : {axis.first, axis.second, offset}) {
        for (auto index : edge) {
            exponent = std::min(exponent, commonExponent({paths[index][0], paths[index][1]}));
        }
    }
    const auto difference = [&](Edge edge, std::size_t time) {
        return relativePosition(paths[edge[1]][time], paths[edge[0]][time], exponent);
    };
    const auto first = difference(axis.first, 0), second = difference(axis.second, 0);
    const auto lastFirst = difference(axis.first, 1), lastSecond = difference(axis.second, 1);
    const auto start = difference(offset, 0), end = difference(offset, 1);
    const auto initial = exactNormal(first, second), final = exactNormal(lastFirst, lastSecond);
    auto mixed = exactNormal(first, lastSecond);
    const auto other = exactNormal(lastFirst, second);
    for (std::size_t coordinate = 0; coordinate < mixed.size(); ++coordinate) {
        mixed[coordinate] += other[coordinate];
    }
    return {3 * projection(initial, start), projection(initial, end) + projection(mixed, start),
            projection(final, start) + projection(mixed, end), 3 * projection(final, end)};
}

std::optional<boost::multiprecision::cpp_rational> grazingFraction(const Cubic& values) {
    using Fraction = boost::multiprecision::cpp_rational;
    const auto& start = values.front();
    const auto& end = values.back();
    if (start.sign() == -end.sign() && start != 0) {
        return Fraction{abs(start), abs(start - end)};
    }
    if (start == 0 || (values[1].sign() != -start.sign() && values[2].sign() != -start.sign())) {
        return std::nullopt;
    }
    // Eliminate the cubic and quadratic terms between a polynomial and its derivative.
    // The candidate still needs a zero ordinate and an exact separation certificate.
    const Integer cubic = end - 3 * values[2] + 3 * values[1] - start;
    const Integer quadratic = 3 * (values[2] - 2 * values[1] + start);
    const Integer linear = 3 * (values[1] - start);
    const Integer divisor = quadratic * quadratic - 3 * cubic * linear;
    if (divisor != 0) {
        return Fraction(9 * cubic * start - quadratic * linear) / (2 * divisor);
    }
    if (cubic != 0) {
        return Fraction(-quadratic) / (3 * cubic);
    }
    return std::nullopt;
}

Cubic prefixInterval(const Cubic& values, const boost::multiprecision::cpp_rational& end) {
    const Integer scale = denominator(end);
    const Integer right = numerator(end);
    const Integer left = scale - right;
    // de Casteljau on [0,end], clearing the common denominator cubed.
    Cubic result = values;
    for (std::size_t level = 1; level < result.size(); ++level) {
        for (std::size_t index = result.size() - 1; index >= level; --index) {
            result[index] = left * result[index - 1] + right * result[index];
        }
        for (std::size_t index = 0; index < level; ++index) {
            result[index] *= scale;
        }
    }
    return result;
}

Cubic halfInterval(const Cubic& values, bool right) {
    const auto& first = values[right ? 3 : 0];
    const auto& second = values[right ? 2 : 1];
    const auto& third = values[right ? 1 : 2];
    const auto& fourth = values[right ? 0 : 3];
    // Exact de Casteljau at one half, scaled by eight.
    Cubic result{8 * first, 4 * (first + second), 2 * (first + 2 * second + third),
                 first + 3 * (second + third) + fourth};
    if (right) {
        std::ranges::reverse(result);
    }
    return result;
}

bool preservesOrientation(const MaterialVolume& start, const MaterialVolume& end) {
    CornerPaths paths{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner] = {start.cornersMeters[corner], end.cornersMeters[corner]};
    }
    constexpr Edge offset{0, 3};
    constexpr auto axis = contactAxes.front();
    const int sign =
        orientationSign(segment(paths, axis.first, 0), segment(paths, axis.second, 0), segment(paths, offset, 0));
    int direction = sign;
    return sign != 0 && (consistent(paths, axis, offset, false, direction) ||
                         regular(projectedDistance(paths, axis, offset), sign, std::numeric_limits<double>::digits));
}

bool separatedThroughout(const CornerPaths& paths, bool knownTouch) {
    return std::ranges::any_of(contactAxes, [&](ContactAxis axis) {
        return separates(paths, axis, knownTouch);
    });
}
} // namespace derivean::world::moving
