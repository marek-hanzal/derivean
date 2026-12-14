#pragma once
#include "gravity-scaling/ScalingInputs.hpp"
#include <utility>

namespace derivean::simulation::test::gravityScaling {
// Five-point Gauss-Legendre on equal subintervals of [0,1]. Check the rule before using it.
// See docs/gravity-scaling.md for the difference density and singular corner substitution.
using Nodes = std::vector<std::pair<double, double>>;

inline Nodes integrationNodes(unsigned panels) {
    Nodes nodes;
    for (unsigned panel = 0; panel < panels; ++panel) {
        const auto append = [&](double position, double weight) {
            nodes.emplace_back((panel + (1 + position) / 2) / panels, weight / (2 * panels));
        };
        append(0, 128.0 / 225);
        for (double sign : {-1.0, 1.0}) {
            const double root = std::sqrt((35 + sign * 2 * std::sqrt(70.0)) / 63);
            const double weight = (322 - sign * 13 * std::sqrt(70.0)) / 900;
            append(-root, weight);
            append(root, weight);
        }
    }
    for (unsigned degree = 0; degree <= 9; ++degree) {
        double moment = 0;
        for (auto [position, weight] : nodes) {
            moment += weight * std::pow(position, degree);
        }
        if (std::abs(moment - 1.0 / (degree + 1)) > 1e-14) {
            throw std::runtime_error("Invalid quadrature moment at degree " + std::to_string(degree));
        }
    }
    return nodes;
}

struct KernelMean {
    double inverseDistance{};
    Vector3Double attraction{};
};

inline void sample(KernelMean& mean, Vector3Double separation, double weight) {
    const double squared = computeVectorLengthSquared(separation);
    const double contribution = weight / std::sqrt(squared);
    mean.inverseDistance += contribution;
    mean.attraction = addVectors(mean.attraction, scaleVector(separation, contribution / squared));
}

template <typename Function> void integrateUnitCube(const Nodes& nodes, Function function) {
    for (auto [first, firstWeight] : nodes) {
        for (auto [second, secondWeight] : nodes) {
            for (auto [third, thirdWeight] : nodes) {
                function(first, second, third, firstWeight * secondWeight * thirdWeight);
            }
        }
    }
}

using Offset = std::array<int, 3>;

inline KernelMean differenceMean(Offset distance, const Nodes& nodes) {
    KernelMean mean;
    for (unsigned octant = 0; octant < 8; ++octant) {
        const auto sign = [=](unsigned axis) {
            return (octant & (1U << axis)) ? 1 : -1;
        };
        bool singular = true;
        for (unsigned axis = 0; axis < 3; ++axis) {
            singular &= distance[axis] == 0 || distance[axis] == -sign(axis);
        }
        integrateUnitCube(nodes, [&](double first, double second, double third, double weight) {
            if (!singular) {
                sample(mean,
                       {distance[0] + sign(0) * first, distance[1] + sign(1) * second, distance[2] + sign(2) * third},
                       weight * (1 - first) * (1 - second) * (1 - third));
                return;
            }
            // Three pyramids, one per largest absolute component. Radius squared cancels the force singularity.
            for (unsigned axis = 0; axis < 3; ++axis) {
                std::array<double, 3> magnitude{};
                magnitude[axis] = first;
                magnitude[(axis + 1) % 3] = first * second;
                magnitude[(axis + 2) % 3] = first * third;
                double density = 1;
                for (unsigned index = 0; index < 3; ++index) {
                    density *= distance[index] == 0 ? 1 - magnitude[index] : magnitude[index];
                    if (distance[index] == 0) {
                        magnitude[index] *= sign(index);
                    }
                }
                sample(mean, {magnitude[0], magnitude[1], magnitude[2]}, weight * first * first * density);
            }
        });
    }
    return mean;
}
} // namespace derivean::simulation::test::gravityScaling
