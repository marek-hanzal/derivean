#pragma once
#include "gravity-slender/schema/LengthNode.hpp"
#include "gravity-slender/schema/ProjectedEndpoint.hpp"
#include <algorithm>
#include <array>
#include <boost/math/quadrature/gauss.hpp>
#include <cmath>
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

inline double crossingFraction(const ProjectedEndpoint& endpoint, double shift) {
    return shift == 0 ? 0 : shift / (std::copysign(endpoint.reachMeters, shift) - endpoint.centerMeters);
}

template <unsigned order>
void stretchInterval(double scale, double coupling, double start, double finish, const auto& visit) {
    if (start == finish) {
        return;
    }
    const double offset = std::asinh(start / scale);
    const double span = std::asinh(finish / scale) - offset;
    const double stretch = std::expm1(coupling * span);
    unitInterval<order>([&](double root, double weight) {
        const double parameter = offset + (stretch == 0 ? span * root : std::log1p(stretch * root) / coupling);
        const double rate = stretch == 0 ? span : stretch / coupling / (1 + stretch * root);
        visit(scale * std::sinh(parameter), weight * scale * rate * std::cosh(parameter));
    });
}

template <unsigned order>
std::vector<LengthNode> lengthNodes(const ProjectedEndpoint& endpoint, double height, double coupling) {
    const double start = crossingFraction(endpoint, endpoint.lowerMeters);
    const double finish = crossingFraction(endpoint, endpoint.upperMeters);
    const double slope = finish - start;
    std::vector<LengthNode> nodes;
    nodes.reserve((start == 0 && finish == 0 ? 1 : 2) * order);
    for (double edge : {0.0, 1.0}) {
        const double extent = std::max(std::abs(edge - start), std::abs(edge - finish));
        if (extent == 0) {
            continue;
        }
        stretchInterval<order>(
            height / (endpoint.reachMeters * extent), coupling, 0, 1, [&](double fraction, double factor) {
                nodes.push_back({start + (edge - start) * fraction, slope * (1 - fraction),
                                 factor * std::abs(edge - start), factor * (edge == 0 ? slope : -slope)});
            });
    }
    return nodes;
}

// A changes endpoint at b = change. On each strip a(b) is affine at fixed quadrature parameter.
// Along this line b - S_B(a(b)) increases strictly, even when B changes endpoint too.
template <unsigned order>
void visitStrip(const ProjectedEndpoint& first, const ProjectedEndpoint& second, double height, double coupling,
                double lower, double upper, double start, double finish, const auto& visit) {
    if (lower == upper) {
        return;
    }
    const auto offset = [&](double alongFirst) {
        return std::lerp(second.lowerMeters, second.upperMeters, alongFirst);
    };
    for (double edge : {0.0, 1.0}) {
        const double extent = std::max(std::abs(edge - start), std::abs(edge - finish));
        if (extent == 0) {
            continue;
        }
        // Split the outer interval wherever the second crossing enters or leaves this strip.
        std::array<double, 6> cuts{0, 1, 1, 1, 1, 1};
        std::size_t count = 2;
        const auto cut = [&](double alongSecond, double split) {
            const double begin = offset(split);
            const double end = offset(edge);
            for (double reach : {-second.reachMeters, second.reachMeters}) {
                const double target = alongSecond * (reach - second.centerMeters);
                if (std::min(begin, end) < target && target < std::max(begin, end)) {
                    cuts[count++] = (target - begin) / (end - begin);
                }
            }
        };
        cut(lower, start);
        cut(upper, finish);
        std::sort(cuts.begin(), cuts.end());
        const auto line = [&](double fraction, double weight) {
            const double initial = std::lerp(start, edge, fraction);
            const double final = std::lerp(finish, edge, fraction);
            const double firstOffset = offset(initial);
            const double lastOffset = offset(final);
            double split = lower;
            const double before = crossingFraction(second, firstOffset) - lower;
            if (before > 0) {
                // The root precedes any sign change in this offset, where the crossing would be zero.
                const double denominator = std::copysign(second.reachMeters, firstOffset) - second.centerMeters;
                const double after = upper - lastOffset / denominator;
                split = after <= 0 ? upper : std::lerp(lower, upper, before / (before + after));
            }
            for (double boundary : {lower, upper}) {
                const double length = std::abs(boundary - split);
                if (length == 0) {
                    continue;
                }
                stretchInterval<order>(
                    height / second.reachMeters, coupling, 0, length, [&](double distance, double factor) {
                        const double alongSecond = split + std::copysign(distance, boundary - split);
                        const double middle = std::lerp(start, finish, (alongSecond - lower) / (upper - lower));
                        visit(std::lerp(middle, edge, fraction), alongSecond,
                              weight * factor * std::abs(edge - middle));
                    });
            }
        };
        for (std::size_t index = 1; index < count; ++index) {
            stretchInterval<order>(height / (first.reachMeters * extent), coupling, cuts[index - 1], cuts[index], line);
        }
    }
}

template <unsigned order>
void visitLengths(const ProjectedEndpoint& first, const ProjectedEndpoint& second, double height, double coupling,
                  const auto& visit) {
    const auto changes = [](const ProjectedEndpoint& endpoint) {
        return std::min(endpoint.lowerMeters, endpoint.upperMeters) < 0 &&
               std::max(endpoint.lowerMeters, endpoint.upperMeters) > 0;
    };
    if (changes(first) || changes(second)) {
        const bool reverse = !changes(first);
        const auto& horizontal = reverse ? second : first;
        const auto& vertical = reverse ? first : second;
        const double change = horizontal.lowerMeters / (horizontal.lowerMeters - horizontal.upperMeters);
        const auto emit = [&](double alongFirst, double alongSecond, double weight) {
            visit(reverse ? alongSecond : alongFirst, reverse ? alongFirst : alongSecond, weight);
        };
        visitStrip<order>(horizontal, vertical, height, coupling, 0, change,
                          crossingFraction(horizontal, horizontal.lowerMeters), 0, emit);
        visitStrip<order>(horizontal, vertical, height, coupling, change, 1, 0,
                          crossingFraction(horizontal, horizontal.upperMeters), emit);
        return;
    }
    const auto left = lengthNodes<order>(first, height, coupling);
    const auto right = lengthNodes<order>(second, height, coupling);
    // Solve both affine maps together. Their determinant also divides the area weight.
    for (const auto& firstNode : left) {
        for (const auto& secondNode : right) {
            const double determinant = 1 - firstNode.slope * secondNode.slope;
            const double alongFirst = (firstNode.fraction + firstNode.slope * secondNode.fraction) / determinant;
            const double alongSecond = (secondNode.fraction + secondNode.slope * firstNode.fraction) / determinant;
            const double weightFirst = firstNode.weight + firstNode.weightSlope * alongSecond;
            const double weightSecond = secondNode.weight + secondNode.weightSlope * alongFirst;
            visit(alongFirst, alongSecond, weightFirst * weightSecond / determinant);
        }
    }
}
} // namespace derivean::simulation::gravity::slender
