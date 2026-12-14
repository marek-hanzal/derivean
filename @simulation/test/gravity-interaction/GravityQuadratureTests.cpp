#include "SimulationTestSupport.hpp"
#include "gravity-interaction/constant/GravityQuadrature.hpp"
#include <format>

namespace derivean::simulation::test::gravityInteraction {
namespace {
double factorial(unsigned exponent) {
    double value = 1;
    for (unsigned index = 2; index <= exponent; ++index) {
        value *= index;
    }
    return value;
}

// All homogeneous monomials at this degree also span lower degrees since the coordinates sum to one.
template <std::size_t cornerCount, std::size_t nodeCount>
void checkMoments(int& failures, const std::array<gravity::QuadratureNode<cornerCount>, nodeCount>& nodes,
                  const unsigned degree) {
    std::array<unsigned, cornerCount> powers{};
    auto enumerate = [&](const auto& recurse, std::size_t next, unsigned remaining) -> void {
        if (next + 1 < cornerCount) {
            for (unsigned power = 0; power <= remaining; ++power) {
                powers[next] = power;
                recurse(recurse, next + 1, remaining - power);
            }
            return;
        }
        powers[next] = remaining;
        double expected = factorial(cornerCount - 1) / factorial(degree + cornerCount - 1);
        auto inputs = std::format("{} gravity nodes, exponents", nodeCount);
        for (auto power : powers) {
            expected *= factorial(power);
            inputs += std::format(" {}", power);
        }
        double actual = 0;
        for (const auto& node : nodes) {
            double value = node.weight;
            for (std::size_t index = 0; index < cornerCount; ++index) {
                value *= std::pow(node.coordinates[index], powers[index]);
            }
            actual += value;
        }
        requireSimulationNear(failures, inputs.c_str(), actual, expected, 1e-14 * expected, "dimensionless");
    };
    enumerate(enumerate, 0, degree);
}
} // namespace

void checkGravityQuadrature(int& failures) {
    checkMoments(failures, gravity::faceDegreeFour, 4);
    checkMoments(failures, gravity::faceDegreeSix, 6);
    checkMoments(failures, gravity::volumeDegreeFive, 5);
    checkMoments(failures, gravity::volumeDegreeSix, 6);
}
} // namespace derivean::simulation::test::gravityInteraction
