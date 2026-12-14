#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "initial-mixing-exchange/schema/PointSettlement.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <new>
#include <stdexcept>
#include <tuple>

namespace derivean::simulation::initialMixing {
namespace {
using detail::Claims;
using detail::Integer;
using detail::PointSettlement;
using Precision = std::numeric_limits<double>;
constexpr int scale = Precision::digits - Precision::min_exponent;

// Express each finite binary64 value in units of its smallest subnormal. Products have twice the scale.
Integer units(double value) {
    int exponent = 0;
    const double fraction = std::frexp(value, &exponent);
    if (exponent < Precision::min_exponent) {
        return static_cast<std::int64_t>(std::ldexp(value, scale));
    }
    const auto significand = static_cast<std::int64_t>(std::ldexp(fraction, Precision::digits));
    return world::powerOfTwo(exponent - Precision::min_exponent) * significand;
}

// Round once to nearest, ties to even. For energy the low bits may be below binary64's subnormal range.
double rounded(const Integer& value, int fractionalBits) {
    if (value == 0) {
        return 0;
    }
    const Integer magnitude = abs(value);
    const int bits = static_cast<int>(boost::multiprecision::msb(magnitude)) + 1;
    const int shift = std::max(bits - Precision::digits, fractionalBits - scale);
    auto leading = (magnitude >> shift).convert_to<std::uint64_t>();
    if (shift > 0 && boost::multiprecision::bit_test(magnitude, shift - 1) &&
        (leading % 2 != 0 || static_cast<int>(boost::multiprecision::lsb(magnitude)) < shift - 1)) {
        ++leading;
    }
    return value.sign() * std::ldexp(static_cast<double>(leading), shift - fractionalBits);
}

// Consecutive shares of an oversubscribed stock tile its entire mass. No arrivals enter either quota.
Integer share(Claims& claims, double kilograms, const Integer& requested) {
    const auto stock = units(kilograms);
    if (stock >= claims.requested) {
        return requested;
    }
    const Integer start = claims.prefix * stock / claims.requested;
    claims.prefix += requested;
    return claims.prefix * stock / claims.requested - start;
}

std::expected<void, std::string> distribute(std::span<const Inventory> inventories, std::span<const Request> requests,
                                            std::span<PointSettlement> settlements) {
    std::vector<Request> ordered;
    ordered.reserve(requests.size());
    for (const auto& request : requests) {
        const auto [iron, silicate, kilograms] = request;
        if (iron >= inventories.size() || silicate >= inventories.size() || iron == silicate ||
            !std::isfinite(kilograms) || kilograms < 0) {
            return std::unexpected(std::format("Invalid exchange of {} kg between Fe point {} and silicate point {} "
                                               "among {} points",
                                               kilograms, iron, silicate, inventories.size()));
        }
        if (kilograms == 0 || inventories[iron].ironKilograms == 0 || inventories[silicate].silicateKilograms == 0) {
            continue;
        }
        ordered.push_back(request);
        const auto amount = units(kilograms);
        settlements[iron].iron.requested += amount;
        settlements[silicate].silicate.requested += amount;
    }
    std::ranges::sort(ordered, {}, [](const Request& request) {
        return std::tie(request.ironSource, request.silicateSource, request.kilograms);
    });
    for (const auto& [iron, silicate, kilograms] : ordered) {
        auto& first = settlements[iron];
        auto& second = settlements[silicate];
        const auto requested = units(kilograms);
        const auto accepted = std::min(share(first.iron, inventories[iron].ironKilograms, requested),
                                       share(second.silicate, inventories[silicate].silicateKilograms, requested));
        if (accepted == 0) {
            return std::unexpected(std::format("Unrepresentable share of {} kg at Fe point {} and silicate point {}",
                                               kilograms, iron, silicate));
        }
        // S04 additive component energies (Benjelloun, equation 23, docs/credits.md), in the source states.
        const Integer energy = accepted * (units(inventories[silicate].silicateJoulesPerKilogram) -
                                           units(inventories[iron].ironJoulesPerKilogram));
        first.ironChange -= accepted;
        second.ironChange += accepted;
        first.energyChange += energy;
        second.energyChange -= energy;
    }
    return {};
}

// Retain the smaller component's precision. At a halfway tie the adjacent smaller-component value
// toward the target selects the required S01 sum without losing a trace component by subtraction.
void preserveMass(double total, double& smaller, double& larger) {
    larger = total - smaller;
    const double sum = smaller + larger;
    if (sum != total) {
        smaller = std::nextafter(smaller, sum < total ? total : 0.0);
    }
}

std::expected<Allocation, std::string> project(const Inventory& source, const PointSettlement& settlement,
                                               std::size_t point) {
    Allocation result{source.ironKilograms, source.silicateKilograms, source.internalEnergyJoules};
    auto& [iron, silicate, energy] = result;
    if (settlement.ironChange != 0) {
        const double total = iron + silicate;
        iron = rounded(units(iron) + settlement.ironChange, scale);
        silicate = rounded(units(silicate) - settlement.ironChange, scale);
        // Fixing the sum must neither manufacture a lost transfer nor reverse either component.
        const auto represented = [&] {
            return settlement.ironChange > 0 ? iron > source.ironKilograms && silicate < source.silicateKilograms
                                             : iron < source.ironKilograms && silicate > source.silicateKilograms;
        };
        if (represented() && iron + silicate != total) {
            if (iron < silicate) {
                preserveMass(total, iron, silicate);
            } else {
                preserveMass(total, silicate, iron);
            }
        }
        if (!represented() || iron < 0 || silicate < 0 || iron + silicate != total) {
            return std::unexpected(std::format("Point {} cannot represent Fe change {} kg from {} kg Fe, {} kg "
                                               "silicate at fixed {} kg",
                                               point, rounded(settlement.ironChange, scale), source.ironKilograms,
                                               source.silicateKilograms, total));
        }
    }
    if (settlement.energyChange != 0) {
        const Integer finalEnergy = (units(energy) << scale) + settlement.energyChange;
        energy = rounded(finalEnergy, 2 * scale);
        if (!std::isfinite(energy) || energy == source.internalEnergyJoules || (energy == 0 && finalEnergy != 0)) {
            return std::unexpected(std::format("Point {} cannot represent energy change {} J from {} J", point,
                                               rounded(settlement.energyChange, 2 * scale),
                                               source.internalEnergyJoules));
        }
    }
    return result;
}
} // namespace

std::expected<std::vector<Allocation>, std::string> exchange(std::span<const Inventory> inventories,
                                                             std::span<const Request> requests) try {
    for (std::size_t point = 0; point < inventories.size(); ++point) {
        const auto [iron, silicate, energy, ironSpecificEnergy, silicateSpecificEnergy] = inventories[point];
        if (iron < 0 || silicate < 0 || !(iron + silicate > 0) || !std::isfinite(iron + silicate) ||
            !std::isfinite(energy) || !std::isfinite(ironSpecificEnergy) || !std::isfinite(silicateSpecificEnergy)) {
            return std::unexpected(std::format("Invalid point {} with {} kg Fe, {} kg silicate, {} J, specific "
                                               "energies {} and {} J/kg",
                                               point, iron, silicate, energy, ironSpecificEnergy,
                                               silicateSpecificEnergy));
        }
    }
    std::vector<PointSettlement> settlements(inventories.size());
    if (const auto status = distribute(inventories, requests, settlements); !status) {
        return std::unexpected(status.error());
    }
    std::vector<Allocation> allocations;
    allocations.reserve(inventories.size());
    for (std::size_t point = 0; point < inventories.size(); ++point) {
        const auto result = project(inventories[point], settlements[point], point);
        if (!result) {
            return std::unexpected(result.error());
        }
        allocations.push_back(*result);
    }
    return allocations;
} catch (const std::bad_alloc&) {
    return std::unexpected("Insufficient memory for initial exchange");
} catch (const std::length_error&) {
    return std::unexpected("Initial exchange exceeds storage capacity");
}
} // namespace derivean::simulation::initialMixing
