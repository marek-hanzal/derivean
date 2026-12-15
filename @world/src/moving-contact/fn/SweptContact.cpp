#include "moving-contact/fn/SweptContact.hpp"
#include "moving-contact/constant/ContactAxes.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SubdivideProjections.hpp"
#include <algorithm>
#include <numeric>
#include <tuple>
#include <vector>

namespace derivean::world::moving {
namespace {
using Projections = std::vector<AxisProjection>;
using SearchResult = std::expected<std::optional<ContactInstant>, std::string>;

Projections distances(const CornerPaths& paths) {
    Projections result;
    result.reserve(contactAxes.size());
    for (auto axis : contactAxes) {
        auto& current = result.emplace_back(axis, decltype(AxisProjection::distances){});
        current.distances.reserve(9);
        for (std::size_t from = 0; from < 4; ++from) {
            for (std::size_t to = 4; to < 8; ++to) {
                if (representative(axis, from) == from && representative(axis, to) == to) {
                    const Edge offset{from, to};
                    current.distances.emplace_back(offset, projectedDistance(paths, axis, offset));
                }
            }
        }
    }
    return result;
}

enum class Portion { start, afterStart, end, afterEnd, throughout };

int separation(const AxisProjection& projection, Portion portion, bool strict) {
    int direction = 0;
    for (const auto& entry : projection.distances) {
        const auto& values = entry.second;
        int sign = (portion == Portion::end ? values.back() : values.front()).sign();
        if (portion == Portion::afterEnd) {
            // At 1 + h the first nonzero term has the sign of the last nonzero ordinate
            // multiplied by (−1) to the power of its distance from the end.
            sign = 0;
            for (std::size_t order = 0; order < values.size() && sign == 0; ++order) {
                sign = values[3 - order].sign() * (order % 2 == 0 ? 1 : -1);
            }
        } else if (portion == Portion::afterStart || portion == Portion::throughout) {
            for (const auto& value : values) {
                if (sign == 0) {
                    sign = value.sign();
                }
                if (portion == Portion::afterStart && sign != 0) {
                    break;
                }
                if (sign != 0 && value.sign() == -sign) {
                    return 0;
                }
            }
            if (portion == Portion::throughout && strict && values.back() == 0) {
                return 0;
            }
        }
        if ((strict && sign == 0) || direction * sign < 0) {
            return 0;
        }
        if (sign != 0) {
            direction = sign;
        }
    }
    return direction;
}

bool separated(const Projections& projections, Portion portion, bool strict) {
    return std::ranges::any_of(projections, [&](const AxisProjection& projection) {
        return separation(projection, portion, strict) != 0;
    });
}

SearchResult locate(const CornerPaths& paths, const Projections& projections, double time) {
    for (const auto& projection : projections) {
        const int direction = separation(projection, Portion::start, false);
        if (direction != 0) {
            if (auto hit = contactLocation(paths, projection, direction, time, rationalCoordinate(time))) {
                return std::move(hit->first);
            }
        }
    }
    return std::unexpected("could not resolve a common contact feature");
}

Projections restrictTo(Projections prefix, const boost::multiprecision::cpp_rational& end) {
    for (auto& projection : prefix) {
        for (auto& distance : projection.distances) {
            distance.second = prefixInterval(distance.second, end);
        }
    }
    return prefix;
}

SearchResult bracketedContact(const CornerPaths& paths, const Projections& projections, double lower, double upper,
                              bool strict) {
    const bool separatedAtEnd = separated(projections, Portion::end, strict);
    const auto start = rationalCoordinate(lower), finish = rationalCoordinate(upper);
    for (std::size_t index = 0; index < projections.size(); ++index) {
        const auto& axis = projections[index];
        const int direction = separation(axis, Portion::afterStart, strict);
        if (direction == 0) {
            continue;
        }
        auto candidate = contactLocation(paths, axis, direction, lower, finish);
        // Restrict once to an unproved estimate. An exact endpoint can be factored out of a cubic.
        for (bool refined = false; candidate; refined = true) {
            const auto& [hit, witness] = *candidate;
            auto prefix = restrictTo(projections, (hit.sampleFraction - start) / (finish - start));
            if (hit.secondOffsetMeters == ExactPosition{}) {
                if (separation(prefix[index], Portion::throughout, false) != 0 &&
                    (strict || !separated(prefix, Portion::afterEnd, false))) {
                    return std::move(candidate->first);
                }
            } else if (!separatedAtEnd && !separated(prefix, Portion::afterEnd, strict) &&
                       contactGeometry::certifiedCrossing(prefix, index, direction, strict, witness)) {
                return std::move(candidate->first);
            }
            if (refined || hit.sampleFraction == finish) {
                break;
            }
            candidate = contactLocation(paths, prefix[index], direction, lower, hit.sampleFraction);
        }
        if (!separatedAtEnd) {
            continue;
        }
        for (const auto& entry : axis.distances) {
            const auto local = grazingFraction(entry.second);
            if (!local || *local <= 0 || *local >= 1 || prefixInterval(entry.second, *local).back() != 0) {
                continue;
            }
            const auto prefix = restrictTo(projections, *local);
            if (separation(prefix[index], Portion::throughout, false) == 0) {
                continue;
            }
            if (!strict) {
                // An existing contact may persist through a double root. Certify the same nonzero
                // axis on the split and on each side. Reverse the cubic for the suffix.
                auto suffix = axis;
                for (auto& distance : suffix.distances) {
                    std::ranges::reverse(distance.second);
                    distance.second = prefixInterval(distance.second, 1 - *local);
                }
                if (separation(prefix[index], Portion::end, false) != 0 &&
                    separation(suffix, Portion::throughout, false) != 0) {
                    return std::nullopt;
                }
            } else if (!separated(prefix, Portion::end, true)) {
                auto event = contactLocation(paths, prefix[index], direction, lower, start + (finish - start) * *local);
                if (event && event->first.secondOffsetMeters == ExactPosition{}) {
                    return std::move(event->first);
                }
            }
        }
    }
    return std::unexpected("contact chronology unresolved within one binary64 spacing");
}

SearchResult search(const CornerPaths& paths, Projections root, bool strict) {
    // Visit earlier intervals first without nesting calls across binary64 exponents (docs/motion-boost.md).
    std::vector<std::tuple<double, double, Projections>> pending;
    pending.emplace_back(0, 1, std::move(root));
    while (!pending.empty()) {
        auto [lower, upper, projections] = std::move(pending.back());
        pending.pop_back();
        if (separated(projections, Portion::throughout, strict)) {
            continue;
        }
        if (!separated(projections, Portion::afterStart, false)) {
            return locate(paths, projections, lower);
        }
        const double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) {
            auto result = bracketedContact(paths, projections, lower, upper, strict);
            if (result && !*result) {
                continue;
            }
            if (result && (*result)->timeFraction == 0 && (*result)->sampleFraction > 0) {
                return std::unexpected("positive contact fraction below binary64 range");
            }
            return result;
        }
        // An impact by the midpoint excludes the later half from the first-contact query.
        auto left = subdivideProjections(projections, false);
        if (separated(left, Portion::end, strict)) {
            pending.emplace_back(middle, upper, subdivideProjections(projections, true));
        }
        pending.emplace_back(lower, middle, std::move(left));
    }
    return std::nullopt;
}
} // namespace

std::expected<std::optional<ContactInstant>, std::string> sweptContact(const CornerPaths& paths, bool commonComponent) {
    bool knownTouch = false;
    if (commonComponent) {
        for (std::size_t index = 0; index < 4; ++index) {
            knownTouch |= std::find(paths.begin() + 4, paths.end(), paths[index]) != paths.end();
        }
    }
    if (separatedThroughout(paths, knownTouch)) {
        return std::nullopt;
    }
    auto projections = distances(paths);
    const bool strict = separated(projections, Portion::afterStart, true);
    const bool closesAtEnd = !strict && !separated(projections, Portion::afterEnd, false);
    auto result = search(paths, std::move(projections), strict);
    if (!result || *result || !closesAtEnd) {
        return result;
    }
    // A persistent edge or vertex can close into a face precisely at the end of the drift.
    auto endpoint = paths;
    for (auto& path : endpoint) {
        path.front() = path.back();
    }
    return locate(endpoint, distances(endpoint), 1);
}

bool closesImmediately(const MaterialVolume& first, const MaterialVolume& second,
                       const std::array<Vector3Double, 4>& firstRates,
                       const std::array<Vector3Double, 4>& secondRates) {
    // (1-s)x + s v is a positive common scaling of x + t v with t=s/(1-s).
    // Only the right-hand sign at zero matters. No rounded x + epsilon * v is needed.
    CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner] = {first.cornersMeters[corner], firstRates[corner]};
        paths[corner + 4] = {second.cornersMeters[corner], secondRates[corner]};
    }
    return !separated(distances(paths), Portion::afterStart, false);
}

std::optional<ContactInstant> touchingFeature(const MaterialVolume& first, const MaterialVolume& second) {
    CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner].fill(first.cornersMeters[corner]);
        paths[corner + 4].fill(second.cornersMeters[corner]);
    }
    const auto projections = distances(paths);
    if (separated(projections, Portion::start, true)) {
        return std::nullopt;
    }
    auto result = locate(paths, projections, 0);
    return result ? std::move(*result) : std::nullopt;
}
} // namespace derivean::world::moving
