#pragma once
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-slender/fn/FilamentInteraction.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <vector>

namespace derivean::simulation::gravity::slender {
// Reflect Boost.Math’s nonnegative Gauss–Legendre nodes on [-1,1] and map once to [0,1].
template <unsigned order> void unitInterval(const auto& visit) {
    using Rule = boost::math::quadrature::gauss<double, order>;
    const auto& nodes = Rule::abscissa();
    const auto& weights = Rule::weights();
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        visit(0.5 * (1 - nodes[index]), 0.5 * weights[index]);
        if (nodes[index] != 0) {
            visit(0.5 * (1 + nodes[index]), 0.5 * weights[index]);
        }
    }
}

template <unsigned lengthOrder, unsigned shareOrder>
std::vector<Filament> filaments(const SlenderAxis& axis, const SlenderAxis& other, world::Vector3Double separation,
                                world::Vector3Double outward, const Crossing& frame) {
    std::vector<Filament> result;
    result.reserve(lengthOrder * shareOrder);
    const auto oppositeMidpoint = addVectors(separation, other.midpointMeters);
    const double center = computeDotProduct(subtractVectors(axis.midpointMeters, oppositeMidpoint), outward);
    const double reach = frame.sine * axis.halfLengthMeters;
    const double height = std::abs(computeDotProduct(frame.separationMeters, frame.normal));
    const auto offset = [&](world::Vector3Double corner) {
        return computeDotProduct(subtractVectors(corner, oppositeMidpoint), outward);
    };
    const double lower = offset(axis.oppositeEdgeMeters[0]);
    const double upper = offset(axis.oppositeEdgeMeters[1]);
    // A projected endpoint sweeps past the other axis. Split there when it is farther
    // from the zero-length end than the separation scale. Each side resolves that scale
    // with a hyperbolic change of variable, including the complete Jacobian.
    const bool crossesInterior = std::max(std::abs(lower), std::abs(upper)) > height;
    const auto panel = [&](double start, double span) {
        unitInterval<shareOrder>([&](double shareRoot, double shareWeight) {
            const double share = start + shareRoot * span;
            const auto base = addVectors(scaleVector(axis.oppositeEdgeMeters[0], 1 - share),
                                         scaleVector(axis.oppositeEdgeMeters[1], share));
            const double shift = offset(base);
            const double limit = center - std::copysign(reach, shift);
            const double split = crossesInterior ? shift / (shift - limit) : 0;
            const auto side = [&](double extent) {
                if (extent == 0) {
                    return;
                }
                const double scale = height / reach;
                const double end = std::asinh(std::abs(extent) / scale);
                // The cross term in squared separation couples long intervals as the axes
                // align. Temper the outer growth of sinh towards a quartic map (gravity-slender.md).
                const double coupling = frame.cosine * frame.cosine / 4;
                const double stretch = std::expm1(coupling * end);
                unitInterval<lengthOrder>([&](double root, double lengthWeight) {
                    const double parameter = stretch == 0 ? end * root : std::log1p(stretch * root) / coupling;
                    const double rate = stretch == 0 ? end : stretch / coupling / (1 + stretch * root);
                    const double derivative = scale * rate * std::cosh(parameter);
                    const double fraction = split + std::copysign(scale * std::sinh(parameter), extent);
                    const auto middle =
                        addVectors(scaleVector(base, 1 - fraction), scaleVector(axis.midpointMeters, fraction));
                    result.push_back({middle, fraction * axis.halfLengthMeters,
                                      span * std::abs(derivative) * (1 - fraction) * lengthWeight * shareWeight});
                });
            };
            side(-split);
            side(1 - split);
        });
    };
    // Give each change of side its own panel only when both sides extend beyond the separation scale.
    if (lower * upper < 0 && std::min(std::abs(lower), std::abs(upper)) > height) {
        const double change = lower / (lower - upper);
        panel(0, change);
        panel(change, 1 - change);
    } else {
        panel(0, 1);
    }
    return result;
}

template <unsigned lengthOrder, unsigned shareOrder>
GravityInteraction quadrature(const Crossing& frame, double scale) {
    const auto left = filaments<lengthOrder, shareOrder>(frame.first, frame.second, frame.separationMeters,
                                                         frame.firstOutward, frame);
    const auto right = filaments<lengthOrder, shareOrder>(
        frame.second, frame.first, scaleVector(frame.separationMeters, -1), frame.secondOutward, frame);
    world::CompensatedSum energy;
    using Components = std::array<world::CompensatedSum, 3>;
    Components force{}, firstTorque{}, secondTorque{};
    for (const auto& first : left) {
        for (const auto& second : right) {
            const auto value = filamentInteraction(frame, first, second);
            const double weight = first.weight * second.weight;
            const auto add = [&](Components& total, world::Vector3Double term) {
                accumulate(total[0], weight * term.coordinateX);
                accumulate(total[1], weight * term.coordinateY);
                accumulate(total[2], weight * term.coordinateZ);
            };
            accumulate(energy, weight * value.potentialMeters);
            add(force, value.forceIntegral);
            add(firstTorque, value.firstMomentMeters);
            add(secondTorque, value.secondMomentMeters);
        }
    }
    const auto scaled = [scale](const Components& total) {
        return world::Vector3Double{scale * combined(total[0]), scale * combined(total[1]), scale * combined(total[2])};
    };
    return {scale * combined(energy), scaled(force), scaled(firstTorque), scaled(secondTorque)};
}
} // namespace derivean::simulation::gravity::slender
