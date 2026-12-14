#include "gravity-reference/ReferenceChecks.hpp"
#include <algorithm>
#include <cstdlib>
#include <numbers>

namespace derivean::simulation::test::gravityReference {
namespace {

// Beck (2025), (1.198) at power -1 for a unit regular tetrahedron. See docs/gravity-reference.md.
// Independent antiderivative of sqrt(1 + coefficient * sec(angle)^2) minus the integral of 1.
double regularSelfEnergyJoules() {
    const auto excess = [](double coefficient, double angle) {
        const double substitution = std::asin(std::sin(angle) / std::sqrt(1 + coefficient));
        const double root = std::sqrt(coefficient);
        return substitution + root * std::atanh(root * std::tan(substitution)) - angle;
    };
    const double meanInverseUnitDistance = (36 * std::sqrt(2.) * excess(0.5, std::numbers::pi / 4) +
                                            32 * std::sqrt(4.5) * excess(0.125, std::numbers::pi / 3)) /
                                           5;
    // CODATA 2022 central value, not the compiled gravity constant. The edge length is 36 sqrt(2) m.
    return -0.5 * 6.67430e-11 * 128000000 * 128000000 * meanInverseUnitDistance / (36 * std::sqrt(2.));
}

void checkVirtualWork(int& failures, const DirectGravity& reference) {
    // Self energy is invariant for rigid rotation. Differentiate the mutual energy alone.
    const auto energy = [](double angleRadians) {
        const auto tilted = assemble(Placement::original, angleRadians);
        return integrateAssembly(*tilted->fields, routineOrder).mutualEnergyJoules;
    };
    const auto torque = [&](double stepRadians) {
        return (energy(-stepRadians) - energy(stepRadians)) / (2 * stepRadians);
    };
    const double coarse = torque(1.0 / 64);
    const double fine = torque(1.0 / 128);
    const double integrated = reference.volumes[1].torqueAboutCentroidNewtonMeters.coordinateY;
    requireSimulationNear(failures, "body 1 energy derivative, Y, 1/64 rad", coarse, integrated, 0.004, "N m");
    requireSimulationNear(failures, "body 1 energy derivative, Y, 1/128 rad", fine, integrated, 0.001, "N m");
    requireSimulationNear(failures, "body 1 energy derivative, Y, quadratic term removed", (4 * fine - coarse) / 3,
                          integrated, 2e-6, "N m");
}

void checkDistantRefinement(int& failures, int order, double potentialError, double vectorError,
                            double magnitudeError) {
    // Limit reference drift to one tenth of the far-field comparison budget. See docs/gravity-reference.md.
    constexpr double potentialTolerance = distantPotentialToleranceJoulesPerKilogram / 10;
    constexpr double accelerationTolerance = distantAccelerationToleranceMetersPerSecondSquared / 10;
    const auto label = std::format("order {} vs 22, distant probe {}", order, distantProbeIndex);
    std::printf("%s | potential %.8g J/kg, vector %.8g m/s^2, magnitude %.8g m/s^2\n", label.c_str(), potentialError,
                vectorError, magnitudeError);
    requireSimulationNear(failures, (label + " potential").c_str(), potentialError, 0, potentialTolerance, "J/kg");
    requireSimulationNear(failures, (label + " vector").c_str(), vectorError, 0, accelerationTolerance, "m/s^2");
    requireSimulationNear(failures, (label + " magnitude").c_str(), magnitudeError, 0, accelerationTolerance, "m/s^2");
}

void reportRefinement(int& failures, int order, const DirectGravity& trial, const DirectGravity& fine) {
    double potential = 0;
    double acceleration = 0;
    double magnitude = 0;
    double angle = 0;
    double force = 0;
    double couple = 0;
    double torque = 0;
    double self = 0;
    Vector3Double totalForce{};
    Vector3Double totalTorque{};
    const auto largest = [order](double previous, double error) {
        if (!std::isfinite(error)) {
            throw std::runtime_error(std::format("non-finite gravity refinement at order {} or 22", order));
        }
        return std::max(previous, error);
    };
    const auto separation = [](Vector3Double first, Vector3Double second) {
        return computeVectorLength(subtractVectors(first, second));
    };
    for (std::size_t probe = 0; probe < probesMeters.size(); ++probe) {
        const auto first = trial.probes[probe];
        const auto second = fine.probes[probe];
        const auto actual = first.accelerationMetersPerSecondSquared;
        const auto expected = second.accelerationMetersPerSecondSquared;
        const double potentialError = std::abs(first.potentialJoulesPerKilogram - second.potentialJoulesPerKilogram);
        const double vectorError = separation(actual, expected);
        const double magnitudeError = std::abs(computeVectorLength(actual) - computeVectorLength(expected));
        if (probe == distantProbeIndex && order >= routineOrder) {
            checkDistantRefinement(failures, order, potentialError, vectorError, magnitudeError);
        }
        potential = largest(potential, potentialError);
        acceleration = largest(acceleration, vectorError);
        magnitude = largest(magnitude, magnitudeError);
        angle = largest(angle, directionErrorRadians(actual, expected));
    }
    for (std::size_t point = 0; point < trial.volumes.size(); ++point) {
        const auto& actual = trial.volumes[point];
        const auto& expected = fine.volumes[point];
        self = largest(self, std::abs(actual.selfEnergyJoules - expected.selfEnergyJoules));
        force = largest(force, separation(actual.forceNewtons, expected.forceNewtons));
        couple = largest(couple,
                         separation(actual.torqueAboutCentroidNewtonMeters, expected.torqueAboutCentroidNewtonMeters));
        torque = largest(torque, separation(trial.torquesAboutSystemNewtonMeters[point],
                                            fine.torquesAboutSystemNewtonMeters[point]));
        totalForce = addVectors(totalForce, actual.forceNewtons);
        totalTorque = addVectors(totalTorque, trial.torquesAboutSystemNewtonMeters[point]);
    }
    const double energy = std::abs(trial.potentialEnergyJoules - fine.potentialEnergyJoules);
    const double mutual = std::abs(trial.mutualEnergyJoules - fine.mutualEnergyJoules);
    if (!std::isfinite(energy) || !std::isfinite(mutual)) {
        throw std::runtime_error(std::format("non-finite binding energy at order {} or 22", order));
    }
    std::printf("order %d vs 22 | potential %.4g J/kg, acceleration %.4g m/s^2, magnitude %.4g m/s^2, angle %.4g rad, "
                "total energy %.4g J, mutual %.4g J, self %.4g J, force %.4g N, couple %.4g N m, torque %.4g N m, "
                "residuals %.4g N and %.4g N m\n",
                order, potential, acceleration, magnitude, angle, energy, mutual, self, force, couple, torque,
                computeVectorLength(totalForce), computeVectorLength(totalTorque));
    if (order >= routineOrder) {
        const auto check = [&](const char* quantity, double error, double tolerance, const char* unit) {
            requireSimulationNear(failures, std::format("order {} vs 22, {}", order, quantity).c_str(), error, 0,
                                  tolerance, unit);
        };
        check("potential", potential, 2e-16, "J/kg");
        check("acceleration", acceleration, 5e-18, "m/s^2");
        check("magnitude", magnitude, 5e-18, "m/s^2");
        check("angle", angle, 5e-12, "rad");
        check("total energy", energy, 1e-8, "J");
        check("mutual energy", mutual, 1e-8, "J");
        check("self energy", self, 2e-9, "J");
        check("force", force, 2e-9, "N");
        check("couple", couple, 5e-8, "N m");
        check("torque", torque, 5e-8, "N m");
    }
}
} // namespace

void checkReference(int& failures, const DirectGravity& reference, const world::MaterialFields& fields) {
    requireSimulationNear(failures, "regular tetrahedron, 128000000 kg, edge 36 sqrt(2) m",
                          reference.volumes.front().selfEnergyJoules, regularSelfEnergyJoules(), 2e-9, "J");
    checkVector(failures, "center of mass, 128/80/48 million kg", reference.centerOfMassMeters,
                {28.125, 17.296875, 22.640625}, 1e-13, "m");
    Vector3Double totalForce{};
    Vector3Double totalTorque{};
    for (std::size_t point = 0; point < reference.volumes.size(); ++point) {
        totalForce = addVectors(totalForce, reference.volumes[point].forceNewtons);
        totalTorque = addVectors(totalTorque, reference.torquesAboutSystemNewtonMeters[point]);
    }
    checkVector(failures, "independent ordered volume integrals, net force", totalForce, {}, 2e-9, "N");
    checkVector(failures, "independent moment arms, net torque", totalTorque, {}, 5e-8, "N m");
    const auto* refinement = std::getenv("DERIVEAN_GRAVITY_REFINEMENT");
    if (refinement && std::string_view(refinement) == "1") {
        checkVirtualWork(failures, reference);
        const auto fine = integrateAssembly(fields, 22);
        for (int order = 6; order <= 20; order += 2) {
            reportRefinement(failures, order, order == routineOrder ? reference : integrateAssembly(fields, order),
                             fine);
        }
        checkVector(failures, "order 22 net force",
                    addVectors(addVectors(fine.volumes[0].forceNewtons, fine.volumes[1].forceNewtons),
                               fine.volumes[2].forceNewtons),
                    {}, 2e-11, "N");
        checkVector(
            failures, "order 22 net torque",
            addVectors(addVectors(fine.torquesAboutSystemNewtonMeters[0], fine.torquesAboutSystemNewtonMeters[1]),
                       fine.torquesAboutSystemNewtonMeters[2]),
            {}, 2e-10, "N m");
    }
}
} // namespace derivean::simulation::test::gravityReference
