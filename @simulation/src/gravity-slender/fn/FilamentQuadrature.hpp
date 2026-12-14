#pragma once
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-slender/fn/FilamentInteraction.hpp"
#include "gravity-slender/fn/LengthQuadrature.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::gravity::slender {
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

inline ProjectedEndpoint projectEndpoint(const SlenderAxis& axis, world::Vector3Double base,
                                         world::Vector3Double otherBase, world::Vector3Double otherMidpoint,
                                         world::Vector3Double outward, const Crossing& frame, double height) {
    const double reach = frame.sine * axis.halfLengthMeters;
    const double center = computeDotProduct(subtractVectors(axis.midpointMeters, base), outward);
    const double lower = computeDotProduct(subtractVectors(base, otherBase), outward);
    const double upper = computeDotProduct(subtractVectors(base, otherMidpoint), outward);
    if (std::max(std::abs(lower), std::abs(upper)) <= height) {
        return {reach, center, 0, 0};
    }
    return {reach, center, lower, upper};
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
                        projectEndpoint(frame.first, firstBase, addVectors(frame.separationMeters, secondBase),
                                        secondMidpoint, frame.firstOutward, frame, height);
                    const auto right =
                        projectEndpoint(frame.second, secondBase, subtractVectors(firstBase, frame.separationMeters),
                                        firstMidpoint, frame.secondOutward, frame, height);
                    visitLengths<lengthOrder>(left, right, height, frame.cosine * frame.cosine / 4,
                                              [&](double alongFirst, double alongSecond, double weight) {
                                                  visit(filament(frame.first, firstBase, alongFirst),
                                                        filament(frame.second, secondBase, alongSecond),
                                                        weight * firstWeight * secondWeight * (1 - alongFirst) *
                                                            (1 - alongSecond));
                                              });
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
