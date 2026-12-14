#include "refinement-flux/fn/EncloseReciprocalDensity.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-flux/fn/FluxEnclosureOperations.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstddef>

namespace derivean::simulation::transfer::detail {
namespace {
using world::ExactMaterialFieldNumber;
using world::Integer;

FluxEnclosure logarithmOfNormalizedDensity(const ExactMaterialFieldNumber& value, unsigned precisionBits) {
    const Integer scale = world::powerOfTwo(precisionBits);
    const Integer top = numerator(value), bottom = denominator(value);
    const Integer argument = scale * (top - bottom) / (top + bottom);
    const Integer argumentSquared = argument * argument;
    Integer power = argument;
    Integer sum = 0;
    const unsigned terms = precisionBits / 3 + 2;
    // NIST DLMF 4.6.4, with (value - 1) / (value + 1) in [0, 1/3].
    // Each fixed-point term loses < 5 units, argument rounding < 3 and the tail < 1.
    for (unsigned term = 0; term < terms; ++term) {
        sum += 2 * power / (2 * term + 1);
        power = (power * argumentSquared) >> (2 * precisionBits);
    }
    return {{sum, scale}, {sum + 5 * terms + 4, scale}};
}

FluxEnclosure encloseLogarithm(const ExactMaterialFieldNumber& value, unsigned precisionBits,
                               const FluxEnclosure& logarithmOfTwo) {
    if (value == 1) {
        return {};
    }
    const Integer top = numerator(value), bottom = denominator(value);
    int power =
        static_cast<int>(boost::multiprecision::msb(top)) - static_cast<int>(boost::multiprecision::msb(bottom));
    ExactMaterialFieldNumber normalized{top * world::powerOfTwo(std::max(-power, 0)),
                                        bottom * world::powerOfTwo(std::max(power, 0))};
    if (normalized < 1) {
        normalized *= 2;
        --power;
    }
    return addEnclosures(logarithmOfNormalizedDensity(normalized, precisionBits),
                         scaleEnclosure(logarithmOfTwo, power));
}

FluxEnclosure repeatedNode(const ExactMaterialFieldNumber& value, const FluxEnclosure& logarithm, std::size_t order) {
    if (value == 0) {
        // At most three zero nodes. A velocity numerator at a vacuum vertex vanishes.
        return {};
    }
    if (order == 5) {
        const ExactMaterialFieldNumber derivative = 1 / (120 * value);
        return {derivative, derivative};
    }
    constexpr std::array binomial{1, 4, 6, 4, 1};
    ExactMaterialFieldNumber scale{binomial[order], 24};
    ExactMaterialFieldNumber offset = 0;
    for (std::size_t degree = 0; degree < 4; ++degree) {
        if (degree < 4 - order) {
            scale *= value;
        } else {
            offset += ExactMaterialFieldNumber{1, degree + 1};
        }
    }
    return scaleEnclosure(addEnclosures(logarithm, {offset, offset}), scale);
}
} // namespace

FluxEnclosure encloseReciprocalDensity(const std::array<ExactMaterialFieldNumber, 4>& densities, std::size_t first,
                                       std::size_t second, unsigned precisionBits) {
    std::array nodes{densities[0], densities[1], densities[2], densities[3], densities[first], densities[second]};
    std::ranges::sort(nodes);
    const auto logarithmOfTwo = logarithmOfNormalizedDensity(2, precisionBits);
    std::array<FluxEnclosure, nodes.size()> logarithms{}, differences{};
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        if (index > 0 && nodes[index] == nodes[index - 1]) {
            logarithms[index] = logarithms[index - 1];
        } else if (nodes[index] != 0) {
            logarithms[index] = encloseLogarithm(nodes[index], precisionBits, logarithmOfTwo);
        }
        differences[index] = repeatedNode(nodes[index], logarithms[index], 0);
    }
    // de Boor, Divided Differences, Eq. 52, with f(x) = x^4 ln(x) / 24 and f'''''(x) = 1 / x.
    for (std::size_t order = 1; order < nodes.size(); ++order) {
        for (std::size_t index = 0; index < nodes.size() - order; ++index) {
            const ExactMaterialFieldNumber width = nodes[index + order] - nodes[index];
            if (width == 0) {
                differences[index] = repeatedNode(nodes[index], logarithms[index], order);
            } else {
                const auto& left = differences[index];
                const auto& right = differences[index + 1];
                differences[index] = {(right.lower - left.upper) / width, (right.upper - left.lower) / width};
            }
        }
    }
    return differences.front();
}
} // namespace derivean::simulation::transfer::detail
