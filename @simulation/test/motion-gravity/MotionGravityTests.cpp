#include "SimulationTestSupport.hpp"
#include "gravity-spheres/SphereChecks.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "motion-gravity-interaction/constant/CloseQuadrature.hpp"
#include "motion-gravity/GravityStudyChecks.hpp"
#include "motion-gravity/SameGravity.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <format>

namespace derivean::simulation::test {
namespace {
using gravitySpheres::checkVector;
using world::MaterialPointInput;
using world::Vector3Double;
constexpr world::MaterialVolume lower{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}};
constexpr double gravitation = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

auto assemble(std::span<const MaterialPointInput> points) {
    return gravitySpheres::checked(world::assembleMaterialFields(points, 1), "motion gravity fixture");
}

auto pairAt(double gapMeters, double lowerScale = 1.0) {
    auto first = lower;
    for (auto& corner : first.cornersMeters) {
        corner = scaleVector(corner, lowerScale);
    }
    auto second = lower;
    for (auto& corner : second.cornersMeters) {
        corner.coordinateZ = gapMeters - corner.coordinateZ;
    }
    return std::array{MaterialPointInput{first, {{1, 1000}}, 40, {}}, MaterialPointInput{second, {{1, 3000}}, 80, {}}};
}

auto solve(std::shared_ptr<const world::MaterialFields> fields) {
    auto result = motion::evaluateMotionGravity(std::move(fields));
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    return std::move(*result);
}

void checkCornerSums(int& failures, const std::string& inputs, const motion::MotionGravity& motionResult,
                     double scale) {
    const auto& mechanics = motionResult.mechanics;
    const auto& fields = mechanics.field->fields;
    Vector3Double resultant{};
    Vector3Double torque{};
    double dilation = 0;
    for (std::size_t point = 0; point < mechanics.volumes.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto force = motionResult.cornerForcesNewtons[point][corner];
            const auto position = fields->extents[point].cornersMeters[corner];
            resultant = addVectors(resultant, force);
            torque = addVectors(torque, computeCrossProduct(position, force));
            dilation += computeDotProduct(position, force);
        }
    }
    checkVector(failures, inputs, resultant, {}, 1e-13 * scale, "N");
    checkVector(failures, inputs, torque, {}, 1e-13 * scale, "N m");
    requireSimulationNear(failures, inputs.c_str(), dilation, mechanics.potentialEnergyJoules, 1e-13 * scale, "J");
}

void checkPair(int& failures, double gapMeters, double lowerScale = 1.0) {
    const auto inputs = std::format("1000/3000 kg right tetrahedra, legs {}/1 m, gap {} m", lowerScale, gapMeters);
    const auto points = pairAt(gapMeters, lowerScale);
    const auto fields = assemble(points);
    const auto motionResult = solve(fields);
    const auto& mechanics = motionResult.mechanics;
    requireSimulationCondition(failures, mechanics.field->fields == fields,
                               "Motion gravity retains exact immutable fields");
    const auto reference = gravitySpheres::checked(gravity::gravityMechanics(mechanics.field), inputs);
    const double scale = gravitation * 3e6;
    requireSimulationNear(failures, inputs.c_str(), mechanics.potentialEnergyJoules, reference.potentialEnergyJoules,
                          5e-6 * scale, "J");
    checkCornerSums(failures, inputs, motionResult, scale);
    for (std::size_t point = 0; point < points.size(); ++point) {
        const auto& volume = mechanics.volumes[point];
        const auto& expected = reference.volumes[point];
        const double magnitude = computeVectorLength(expected.forceNewtons);
        checkVector(failures, inputs, volume.forceNewtons, expected.forceNewtons, 2e-4 * magnitude, "N");
        checkVector(failures, inputs, volume.torqueAboutCentroidNewtonMeters, expected.torqueAboutCentroidNewtonMeters,
                    1e-4 * magnitude, "N m");
        requireSimulationNear(failures, inputs.c_str(), volume.selfEnergyJoules, expected.selfEnergyJoules,
                              2e-14 * scale, "J");
    }

    // Move each apex separately to test the two derivatives of the receiver weight.
    for (std::size_t point = 0; point < points.size(); ++point) {
        const auto description = std::format("{}, apex {} along z", inputs, point);
        const auto energy = [&](double offsetMeters) {
            auto shifted = points;
            shifted[point].extent.cornersMeters[3].coordinateZ += offsetMeters;
            return solve(assemble(shifted)).mechanics.potentialEnergyJoules;
        };
        const auto derivative = [&](double spacingMeters) {
            return (energy(-spacingMeters) - energy(spacingMeters)) / (2 * spacingMeters);
        };
        const double fine = derivative(0x1p-15);
        requireSimulationNear(failures, description.c_str(), derivative(0x1p-14), fine, 5e-9 * scale, "N");
        requireSimulationNear(failures, description.c_str(), motionResult.cornerForcesNewtons[point][3].coordinateZ,
                              fine, 5e-9 * scale, "N");
    }
}

void checkIsolated(int& failures) {
    const auto upper = pairAt(0)[1].extent;
    const std::array unitBody{MaterialPointInput{upper, {{0, 1}}, 1, {}}};
    const auto isolated = solve(assemble(unitBody));
    checkCornerSums(failures, "1 kg on positive unit axes, self attraction only", isolated, gravitation);
    motionGravityStudy::checkZeroForceReference(failures, isolated.mechanics);

    const std::array points{MaterialPointInput{lower, {{1, 1000}}, 40, {}}};
    const auto original = solve(assemble(points));
    const auto& volume = original.mechanics.volumes.front();
    requireSimulationCondition(
        failures, volume.forceNewtons == Vector3Double{} && volume.torqueAboutCentroidNewtonMeters == Vector3Double{},
        "A single tetrahedron has exactly zero force and torque");
    const auto originalEnergy = original.mechanics.potentialEnergyJoules;
    requireSimulationCondition(failures, originalEnergy == volume.selfEnergyJoules && originalEnergy < 0,
                               "Self energy enters the total exactly once");
    const auto independentEnergy = [&](double offsetMeters) {
        auto shifted = points;
        shifted.front().extent.cornersMeters[2].coordinateX += offsetMeters;
        const auto field =
            gravitySpheres::checked(gravity::assembleGravityField(assemble(shifted)), "unit tetrahedron shear");
        return gravitySpheres::checked(gravity::gravityMechanics(field), "unit tetrahedron shear")
            .potentialEnergyJoules;
    };
    constexpr double spacing = 0x1p-15;
    const double expected = (independentEnergy(-spacing) - independentEnergy(spacing)) / (2 * spacing);
    requireSimulationNear(failures, "unit tetrahedron shear at 1000 kg", original.cornerForcesNewtons[0][2].coordinateX,
                          expected, 1e-9 * std::abs(originalEnergy), "N");
    auto affine = points;
    affine.front().fieldGradients = {{world::MaterialFieldQuantity::momentumX, 0, {1, 2, 3}},
                                     {world::MaterialFieldQuantity::internalEnergy, 0, {2, 0, 0}}};
    const auto changed = assemble(affine);
    const auto result = solve(changed);
    requireSimulationCondition(failures,
                               result.mechanics.field->fields == changed &&
                                   result.mechanics.field != original.mechanics.field &&
                                   result.mechanics.potentialEnergyJoules == originalEnergy &&
                                   result.cornerForcesNewtons == original.cornerForcesNewtons,
                               "Independent affine momentum and energy preserve gravity with a fresh source");
    affine.front().fieldGradients.push_back({world::MaterialFieldQuantity::componentMass, 1, {1, 0, 0}});
    requireSimulationCondition(failures, !motion::evaluateMotionGravity(assemble(affine)),
                               "A mass gradient cannot silently become uniform");
    std::stop_source cancellation;
    cancellation.request_stop();
    requireSimulationCondition(failures, !motion::evaluateMotionGravity(changed, cancellation.get_token()),
                               "A cancelled integration returns no partial result");
    requireSimulationCondition(failures, !motion::evaluateMotionGravity({}), "A missing candidate has no gravity");
}

void checkBatch(int& failures) {
    // 92 sources give 4,186 pairs. The first 4,096 slots end inside a row.
    std::vector<MaterialPointInput> points;
    for (std::size_t point = 0; point < 92; ++point) {
        auto extent = lower;
        for (auto& corner : extent.cornersMeters) {
            corner.coordinateX += 8.0 * point;
        }
        points.push_back({extent, {{1, 1000.0 + point}}, 0, {}});
    }
    const auto fields = assemble(points);
    const auto direct = solve(fields);
    std::size_t batches = 0;
    std::size_t evaluations = 0;
    const auto reverse = motion::evaluateMotionGravity(fields, {}, [&](std::size_t count, const auto& evaluate) {
        ++batches;
        for (std::size_t remaining = count; remaining > 0; --remaining) {
            evaluate(remaining - 1);
            ++evaluations;
        }
    });
    requireSimulationCondition(failures,
                               batches > 1 && evaluations == 4186 && reverse && sameMotionGravity(direct, *reverse),
                               "Reversing 4186 pair evaluations preserves every S05 integral bit");
    std::stop_source cancellation;
    const auto cancelled =
        motion::evaluateMotionGravity(fields, cancellation.get_token(), [&](std::size_t count, const auto& evaluate) {
            for (std::size_t index = 0; index < count; ++index) {
                evaluate(index);
                if (index == 0) {
                    cancellation.request_stop();
                }
            }
        });
    requireSimulationCondition(failures, !cancelled && cancelled.error().reason == "Motion gravity cancelled",
                               "Cancellation after the first pair discards the whole batch");
    const auto failed = motion::evaluateMotionGravity(fields, {}, [](std::size_t, const auto& evaluate) {
        evaluate(0);
        throw std::runtime_error("Worker batch failed");
    });
    requireSimulationCondition(failures, !failed && failed.error().reason == "Worker batch failed",
                               "Worker failure after one result cannot publish partial gravity");
}

void checkCloseRule(int& failures) {
    // All degree-14 barycentric moments imply the lower orders by the partition of unity.
    double maximumRelativeError = 0;
    for (unsigned first = 0; first <= 14; ++first) {
        for (unsigned second = 0; second + first <= 14; ++second) {
            for (unsigned third = 0; third + second + first <= 14; ++third) {
                const std::array powers{first, second, third, 14 - first - second - third};
                double expected = 6;
                for (auto power : powers) {
                    expected *= std::tgamma(power + 1.0);
                }
                expected /= std::tgamma(18.0);
                double measured = 0;
                for (const auto& node : gravity::affine::closeQuadrature) {
                    double term = node.weight;
                    for (std::size_t index = 0; index < 4; ++index) {
                        for (unsigned factor = 0; factor < powers[index]; ++factor) {
                            term *= node.coordinates[index];
                        }
                    }
                    measured += term;
                }
                maximumRelativeError = std::max(maximumRelativeError, std::abs(measured / expected - 1));
            }
        }
    }
    requireSimulationNear(failures, "236-node volume rule, normalized degree 14 moments", maximumRelativeError, 0,
                          1e-13, "relative");
}
} // namespace

int runMotionGravityTests() {
    int failures = 0;
    checkCloseRule(failures);
    checkIsolated(failures);
    checkBatch(failures);
    for (double gapMeters : {0.0, 0.5, 1.0, 1.875, 4.0}) {
        checkPair(failures, gapMeters);
    }
    // A/(A+B) = s²/(1+s²). Contact keeps the distance rule fixed while the receiver changes.
    for (double lowerScale : {0.75, 0.875, 1.125, 1.25}) {
        checkPair(failures, 0, lowerScale);
    }
    constexpr double separationMeters = 1e10 + 0.5;
    const auto distant = solve(assemble(pairAt(1e10)));
    const double attraction = gravitation * 3e6 / (separationMeters * separationMeters);
    requireSimulationNear(failures, "1000/3000 kg tetrahedra at 10^10 m gap, resolved mutual attraction",
                          distant.mechanics.volumes[0].forceNewtons.coordinateZ, attraction, 1e-13 * attraction, "N");
    return failures;
}
} // namespace derivean::simulation::test
