#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace motionFixtures;
using motion::MotionWork;

void checkRelativeOverflow(int& failures) {
    // At 10 km/s along both axes even finite, opposing loads can overflow their dot product.
    constexpr double speed = 10000;
    auto owners = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0}), simplex({5, 0, 0})};
    for (auto& owner : owners) {
        owner.momentumKilogramMetersPerSecond = {40 * speed, 40 * speed, 0};
    }
    const auto start = endpoint(owners);
    for (auto& owner : owners) {
        for (auto& corner : owner.extent.cornersMeters) {
            corner = addVectors(corner, {1, 1, 0});
        }
    }
    const auto end = endpoint(owners);
    std::array<MotionWork, 3> work{};
    const auto run = [&] {
        return motion::checkMotionBalance(start, end, 1 / speed, work);
    };
    requireSimulationCondition(failures, run().has_value(), "representable diagonal translation at 10 km/s per axis");
    for (const auto load : {Vector3Double{1.e305, -1.e305, 0}, Vector3Double{1.e304, 0, 0}}) {
        work[1].gravityLoadImpulseKilogramMetersPerSecond = load;
        work[2].gravityLoadImpulseKilogramMetersPerSecond = scaleVector(load, -1);
        // The second case has a finite 10^308 J product, but the subtraction overflows.
        work[1].gravityWorkJoules = load.coordinateY == 0 ? -1.e308 : 0.;
        const auto result = run();
        const auto label = std::format("overflow with X load {} kg m/s at owner 1, got {}", load.coordinateX,
                                       result ? "accepted" : result.error().reason);
        requireSimulationCondition(
            failures, !result && result.error().point == 1 && result.error().reason.contains("gravity work"),
            label.c_str());
    }
}

void checkTranslationOnly(int& failures) {
    // Opposite pressure and gravity impulses support each owner. Relative velocities vanish.
    for (double speed : {0., 8192.}) {
        auto bodies = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0})};
        for (auto& body : bodies) {
            body.momentumKilogramMetersPerSecond.coordinateX = 40 * speed;
        }
        const auto start = endpoint(bodies);
        std::array<MotionWork, 2> work{};
        for (std::size_t owner = 0; owner < bodies.size(); ++owner) {
            for (auto& corner : bodies[owner].extent.cornersMeters) {
                corner.coordinateX += speed / 8192;
            }
            const double impulse = owner == 0 ? 1 : -1;
            const Vector3Double load{impulse, 0, 0};
            work[owner] = {0, speed * impulse, {-impulse, 0, 0}, load, load};
        }
        const auto end = endpoint(bodies);
        const auto run = [&](const gravity::GravityMechanics& closing) {
            return motion::checkMotionBalance(start, closing, 1. / 8192, work);
        };
        const auto supported = run(end);
        requireSimulationCondition(
            failures, supported && supported->energyExchangeJoules == 0 && supported->energyAllowanceJoules == 0,
            "exact translation of supported matter supplies no relative work");
        const auto shifted = run(endpoint(bodies, std::nextafter(-100., 0.)));
        requireSimulationCondition(
            failures,
            speed == 0 ? shifted.has_value() : !shifted && shifted.error().reason.contains("potential energy"),
            "nonzero translational work cannot authorize a one-spacing change of binding energy");
        if (speed != 0) {
            const double rounded = std::nextafter(-1., 0.);
            work[1].gravityLoadImpulseKilogramMetersPerSecond.coordinateX = rounded;
            work[1].gravityWorkJoules = speed * rounded;
            const auto drift = run(end);
            requireSimulationCondition(failures, !drift && drift.error().reason.contains("kinetic energy"),
                                       "a net translational work of 2^-40 J with zero exchange must fail");
        }
    }
}

void checkSharedReaction(int& failures) {
    // A manufactured zero-resultant load on each element still transfers momentum
    // through the three shared nodes of the consistent mass matrix.
    auto other = simplex();
    other.extent.cornersMeters[1].coordinateX = -1;
    motion::MotionGravity gravity;
    gravity.mechanics = endpoint(std::array{simplex(), other});
    gravity.cornerForcesNewtons.resize(2);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const double force = corner == 1 ? 3 : -1;
        gravity.cornerForcesNewtons[0][corner].coordinateX = force;
        gravity.cornerForcesNewtons[1][corner].coordinateX = -force;
    }
    motion::MotionMaterial material;
    material.states.resize(2);
    const auto mesh = motion::connectMotion(*gravity.mechanics.field->fields);
    requireSimulationCondition(failures, mesh && mesh->nodeCount == 5, "two 40 kg simplices share three nodes");
    if (!mesh) {
        return;
    }
    const auto forces = motion::motionForces(*mesh, material, gravity);
    requireSimulationCondition(failures, forces.has_value(), "project the two zero-resultant corner loads");
    if (!forces) {
        return;
    }
    for (std::size_t owner = 0; owner < 2; ++owner) {
        const auto acceleration = forces->averages.at(owner).gravityMetersPerSecondSquared;
        requireSimulationNear(failures, "projected owner mean with zero volume load", acceleration.coordinateX,
                              owner == 0 ? 0.1875 : -0.1875, 32 * std::numeric_limits<double>::epsilon(), "m/s^2");
    }
}
} // namespace

void checkGravityReceipts(int& failures) {
    checkRelativeOverflow(failures);
    checkTranslationOnly(failures);
    checkSharedReaction(failures);
}
} // namespace derivean::simulation::test
