#pragma once
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-slender/fn/FilamentInteraction.hpp"
#include "gravity-slender/schema/LengthNode.hpp"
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

template <unsigned order>
void visitBases(const SlenderAxis& axis, world::Vector3Double oppositeMidpoint, world::Vector3Double outward,
                double height, const auto& visit) {
    const auto offset = [&](world::Vector3Double corner) {
        return computeDotProduct(subtractVectors(corner, oppositeMidpoint), outward);
    };
    const double lower = offset(axis.oppositeEdgeMeters[0]);
    const double upper = offset(axis.oppositeEdgeMeters[1]);
    const auto panel = [&](double start, double span) {
        unitInterval<order>([&](double root, double weight) {
            const double share = start + root * span;
            const auto base = addVectors(scaleVector(axis.oppositeEdgeMeters[0], 1 - share),
                                         scaleVector(axis.oppositeEdgeMeters[1], share));
            visit(base, span * weight);
        });
    };
    if (lower * upper < 0 && std::min(std::abs(lower), std::abs(upper)) > height) {
        const double change = lower / (lower - upper);
        panel(0, change);
        panel(change, 1 - change);
    } else {
        panel(0, 1);
    }
}

// Where the projected filament endpoint crosses the other line, at both ends of its length range.
template <unsigned order>
std::vector<LengthNode> lengthNodes(const SlenderAxis& axis, world::Vector3Double base, world::Vector3Double otherBase,
                                    world::Vector3Double otherMidpoint, world::Vector3Double outward,
                                    const Crossing& frame, double height) {
    const double reach = frame.sine * axis.halfLengthMeters;
    const double center = computeDotProduct(subtractVectors(axis.midpointMeters, base), outward);
    const double lower = computeDotProduct(subtractVectors(base, otherBase), outward);
    const double upper = computeDotProduct(subtractVectors(base, otherMidpoint), outward);
    const auto split = [&](double shift) {
        return shift / (std::copysign(reach, shift) - center);
    };
    const bool interior = std::max(std::abs(lower), std::abs(upper)) > height;
    const double start = interior ? split(lower) : 0;
    const double finish = interior ? split(upper) : 0;
    const double slope = finish - start;
    std::vector<LengthNode> nodes;
    nodes.reserve(interior ? 2 * order : order);
    const auto side = [&](double edge) {
        const double extent = std::max(std::abs(edge - start), std::abs(edge - finish));
        if (extent == 0) {
            return;
        }
        const double scale = height / (reach * extent);
        const double end = std::asinh(1 / scale);
        // Keep the length map common to both ends of the moving split.
        const double coupling = frame.cosine * frame.cosine / 4;
        const double stretch = std::expm1(coupling * end);
        unitInterval<order>([&](double root, double weight) {
            const double parameter = stretch == 0 ? end * root : std::log1p(stretch * root) / coupling;
            const double rate = stretch == 0 ? end : stretch / coupling / (1 + stretch * root);
            const double derivative = scale * rate * std::cosh(parameter);
            const double fraction = scale * std::sinh(parameter);
            const double factor = weight * derivative;
            nodes.push_back({start + (edge - start) * fraction, slope * (1 - fraction), factor * std::abs(edge - start),
                             factor * (edge == 0 ? slope : -slope)});
        });
    };
    side(0);
    side(1);
    return nodes;
}

inline Filament filament(const SlenderAxis& axis, world::Vector3Double base, double fraction) {
    return {addVectors(scaleVector(base, 1 - fraction), scaleVector(axis.midpointMeters, fraction)),
            fraction * axis.halfLengthMeters};
}

template <unsigned lengthOrder, unsigned shareOrder> void visitFilaments(const Crossing& frame, const auto& visit) {
    const auto secondMidpoint = addVectors(frame.separationMeters, frame.second.midpointMeters);
    const auto firstMidpoint = subtractVectors(frame.first.midpointMeters, frame.separationMeters);
    const double height = std::abs(computeDotProduct(frame.separationMeters, frame.normal));
    visitBases<shareOrder>(
        frame.first, secondMidpoint, frame.firstOutward, height, [&](auto firstBase, double firstWeight) {
            visitBases<shareOrder>(
                frame.second, firstMidpoint, frame.secondOutward, height, [&](auto secondBase, double secondWeight) {
                    const auto left =
                        lengthNodes<lengthOrder>(frame.first, firstBase, addVectors(frame.separationMeters, secondBase),
                                                 secondMidpoint, frame.firstOutward, frame, height);
                    const auto right = lengthNodes<lengthOrder>(frame.second, secondBase,
                                                                subtractVectors(firstBase, frame.separationMeters),
                                                                firstMidpoint, frame.secondOutward, frame, height);
                    // Solve both affine maps together. Their determinant also divides the area weight.
                    for (const auto& first : left) {
                        for (const auto& second : right) {
                            const double determinant = 1 - first.slope * second.slope;
                            const double alongFirst = (first.fraction + first.slope * second.fraction) / determinant;
                            const double alongSecond = (second.fraction + second.slope * first.fraction) / determinant;
                            const double weightFirst =
                                firstWeight * (first.weight + first.weightSlope * alongSecond) * (1 - alongFirst);
                            const double weightSecond =
                                secondWeight * (second.weight + second.weightSlope * alongFirst) * (1 - alongSecond);
                            visit(filament(frame.first, firstBase, alongFirst),
                                  filament(frame.second, secondBase, alongSecond),
                                  weightFirst * weightSecond / determinant);
                        }
                    }
                });
        });
}

template <unsigned lengthOrder, unsigned shareOrder>
GravityInteraction quadrature(const Crossing& frame, double scale) {
    world::CompensatedSum energy;
    using Components = std::array<world::CompensatedSum, 3>;
    Components force{}, firstTorque{}, secondTorque{};
    visitFilaments<lengthOrder, shareOrder>(frame, [&](const Filament& first, const Filament& second, double weight) {
        const auto value = filamentInteraction(frame, first, second);
        const auto add = [&](Components& total, world::Vector3Double term) {
            accumulate(total[0], weight * term.coordinateX);
            accumulate(total[1], weight * term.coordinateY);
            accumulate(total[2], weight * term.coordinateZ);
        };
        accumulate(energy, weight * value.potentialMeters);
        add(force, value.forceIntegral);
        add(firstTorque, value.firstMomentMeters);
        add(secondTorque, value.secondMomentMeters);
    });
    const auto scaled = [scale](const Components& total) {
        return world::Vector3Double{scale * combined(total[0]), scale * combined(total[1]), scale * combined(total[2])};
    };
    return {scale * combined(energy), scaled(force), scaled(firstTorque), scaled(secondTorque)};
}
} // namespace derivean::simulation::gravity::slender
