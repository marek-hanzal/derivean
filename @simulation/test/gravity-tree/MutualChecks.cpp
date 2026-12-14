#include "SimulationTestSupport.hpp"
#include "gravity-reference/Quadrature.hpp"
#include "gravity-tree/fn/Multipoles.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <optional>

namespace derivean::simulation::test {
namespace {
using gravity::GravityBody;
using gravity::tree::GravityNode;
using gravity::tree::VectorSum;
using world::Vector3Double;
using Bodies = std::array<GravityBody, 3>;

struct CrossIntegral {
    std::array<Vector3Double, 3> forces{};
    std::array<Vector3Double, 3> torques{};
    double energy{};
};

Bodies threeVolumes(double translationMeters) {
    const world::MaterialVolume wedge{{{{0, 0, 0}, {1, 0, 0}, {0.25, 1, 0}, {0.125, 0.25, 0.75}}}};
    Bodies bodies{};
    for (std::size_t index = 0; index < 3; ++index) {
        auto volume = wedge;
        for (auto& corner : volume.cornersMeters) {
            const auto [first, second, third] = corner;
            if (index == 1) {
                corner = {-first, third, second};
            }
            if (index == 2) {
                corner = {translationMeters - third, first + 0.625, 0.5 - second};
            }
        }
        auto& body = bodies[index];
        body.massKilograms = (index + 1) * 100000;
        body.centroidMeters = volumeCentroid(volume);
        body.centeredVolume = volume;
        for (auto& corner : body.centeredVolume.cornersMeters) {
            corner = subtractVectors(corner, body.centroidMeters);
            body.radiusMeters = std::max(body.radiusMeters, computeVectorLength(corner));
        }
    }
    return bodies;
}

// Independent Fejer integration of the two cross pairs. Both lever arms are
// measured directly at mass sites, with no multipole or production pair solver.
CrossIntegral reference(const Bodies& bodies, int order) {
    const auto rule = gravityReference::coordinates(order);
    const auto sites = [&](const GravityBody& body) {
        std::vector<std::pair<Vector3Double, double>> samples;
        const auto& corners = body.centeredVolume.cornersMeters;
        gravityReference::visitFace(corners, 3, rule, [&](Vector3Double face, double weight) {
            for (auto [fraction, radial] : rule) {
                samples.emplace_back(gravityReference::between(corners[3], face, fraction),
                                     3 * fraction * fraction * radial * weight * body.massKilograms);
            }
        });
        return samples;
    };
    CrossIntegral result{};
    const auto sources = sites(bodies.back());
    for (std::size_t index = 0; index < 2; ++index) {
        const auto distance = subtractVectors(bodies.back().centroidMeters, bodies[index].centroidMeters);
        for (const auto& [target, targetMass] : sites(bodies[index])) {
            for (const auto& [source, sourceMass] : sources) {
                const auto ray = addVectors(distance, subtractVectors(source, target));
                const auto squaredLength = computeVectorLengthSquared(ray);
                const auto binding = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                     targetMass * sourceMass / std::sqrt(squaredLength);
                const auto force = scaleVector(ray, binding / squaredLength);
                result.energy -= binding;
                result.forces[index] = addVectors(result.forces[index], force);
                result.forces.back() = subtractVectors(result.forces.back(), force);
                result.torques[index] = addVectors(result.torques[index], computeCrossProduct(target, force));
                result.torques.back() = subtractVectors(result.torques.back(), computeCrossProduct(source, force));
            }
        }
    }
    return result;
}

std::optional<CrossIntegral> mutual(const Bodies& bodies) {
    const std::array<std::size_t, 2> pair{0, 1};
    const std::array<std::size_t, 1> single{2};
    GravityNode first{}, second{};
    first.members = pair;
    second.members = single;
    prepareNode(first, bodies);
    prepareNode(second, bodies);
    if (!interactIfSeparated(first, second)) {
        return std::nullopt;
    }
    gravity::GravityMechanics mechanics{};
    gravity::GravityStatistics statistics{};
    gravity::tree::GravityTotals totals{bodies, mechanics, statistics, std::vector<VectorSum>(3),
                                        std::vector<VectorSum>(3)};
    applyField(first, totals).value();
    applyField(second, totals).value();
    CrossIntegral result{};
    result.energy = combined(totals.energy);
    for (std::size_t index = 0; index < 3; ++index) {
        result.forces[index] = gravity::tree::resultant(totals.forces[index]);
        result.torques[index] = gravity::tree::resultant(totals.torques[index]);
    }
    return result;
}

void compare(int& failures, const CrossIntegral& actual, const CrossIntegral& expected, double tolerance) {
    requireSimulationNear(failures, "two wedges against third, mutual energy", actual.energy, expected.energy,
                          tolerance, "J");
    for (std::size_t index = 0; index < 3; ++index) {
        const auto label = "wedge " + std::to_string(index);
        requireSimulationNear(failures, (label + " force difference").c_str(),
                              computeVectorLength(subtractVectors(actual.forces[index], expected.forces[index])), 0,
                              tolerance, "N");
        requireSimulationNear(failures, (label + " intrinsic couple difference").c_str(),
                              computeVectorLength(subtractVectors(actual.torques[index], expected.torques[index])), 0,
                              tolerance, "N m");
    }
}

// Five-point differentiation holds the admitted pair fixed. Moving just one
// member changes the mass center as well as the offset within its node.
double negativeDerivative(const auto& energy) {
    constexpr double step = 0x1p-10;
    return (energy(2 * step) - energy(-2 * step) - 8 * (energy(step) - energy(-step))) / (12 * step);
}

void checkWork(int& failures, const Bodies& bodies, const CrossIntegral& result) {
    const double force = negativeDerivative([&](double displacementMeters) {
        auto shifted = bodies;
        shifted.front().centroidMeters.coordinateY += displacementMeters;
        return mutual(shifted).value().energy;
    });
    requireSimulationNear(failures, "wedge 0, energy derivative along Y", result.forces.front().coordinateY, force,
                          5e-11, "N");
    const double torque = negativeDerivative([&](double angleRadians) {
        auto rotated = bodies;
        for (auto& corner : rotated.front().centeredVolume.cornersMeters) {
            const auto [first, second, third] = corner;
            corner = {first * std::cos(angleRadians) - second * std::sin(angleRadians),
                      first * std::sin(angleRadians) + second * std::cos(angleRadians), third};
        }
        return mutual(rotated).value().energy;
    });
    requireSimulationNear(failures, "wedge 0, energy derivative about centroid Z", result.torques.front().coordinateZ,
                          torque, 5e-11, "N m");
}

void checkMomentConditioning(int& failures) {
    auto mixed = threeVolumes(3.125);
    for (auto& body : mixed) {
        body.massKilograms *= 1e15;
        body.centroidMeters = scaleVector(body.centroidMeters, 1e6);
        body.radiusMeters *= 1e6;
        for (auto& corner : body.centeredVolume.cornersMeters) {
            corner = scaleVector(corner, 1e6);
        }
    }
    auto& inclusion = mixed.front();
    inclusion.centroidMeters = {1, 1, 1};
    inclusion.massKilograms *= 1e-36;
    inclusion.radiusMeters *= 1e-12;
    for (auto& corner : inclusion.centeredVolume.cornersMeters) {
        corner = scaleVector(corner, 1e-12);
    }
    requireSimulationCondition(failures, !mutual(mixed),
                               "micrometre wedge in a megametre group must open before moment transfer");
}
} // namespace

void checkGravityMultipoles(int& failures) {
    checkMomentConditioning(failures);
    auto moved = threeVolumes(3.125);
    const auto original = mutual(moved).value();
    for (auto& body : moved) {
        body.centroidMeters = addVectors(body.centroidMeters, {0x1p44, 0x1p44, 0x1p44});
    }
    compare(failures, mutual(moved).value(), original, 1e-14);

    const auto close = threeVolumes(3);
    requireSimulationCondition(failures, !mutual(close), "three wedges, 3 m placement must open");
    const auto bodies = threeVolumes(3.1);
    const auto result = mutual(bodies);
    requireSimulationCondition(failures, result.has_value(), "three wedges, 3.1 m placement admits a mutual expansion");
    if (!result) {
        return;
    }
    checkWork(failures, bodies, *result);
    const auto fine = reference(bodies, 12);
    compare(failures, reference(bodies, 10), fine, 5e-10);
    compare(failures, *result, fine, 3e-8);
    Vector3Double force{}, moment{};
    for (std::size_t index = 0; index < 3; ++index) {
        force = addVectors(force, result->forces[index]);
        moment = addVectors(moment, addVectors(computeCrossProduct(bodies[index].centroidMeters, result->forces[index]),
                                               result->torques[index]));
    }
    requireSimulationNear(failures, "isolated cross interaction, net force", computeVectorLength(force), 0, 1e-14, "N");
    requireSimulationNear(failures, "isolated cross interaction, net moment", computeVectorLength(moment), 0, 1e-13,
                          "N m");
}
} // namespace derivean::simulation::test
