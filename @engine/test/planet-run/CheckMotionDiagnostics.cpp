#include "PlanetInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::engine::test::planetChecks {
void checkMotionDiagnostics(const planetRun::Snapshot& source) {
    using namespace planetDiagnostics;
    require(source.hasBoundMotion() && source.lastInterval, "expected a committed motion interval");
    // Keep an independent mutable alias so these failures test the readers after successful binding.
    auto report = std::make_shared<simulation::motion::MotionReport>(*source.motion);
    planetRun::Snapshot snapshot{source.runIdentity,
                                 source.sample,
                                 {source.material.begin(), source.material.end()},
                                 source.mechanics,
                                 source.layerByPoint,
                                 source.reference,
                                 source.version,
                                 source.initialPointCount,
                                 report};
    snapshot.lastInterval = source.lastInterval;
    require(snapshot.hasBoundMotion() && readPlanetMotion(snapshot) && readMotionBalance(snapshot) &&
                readPlanetWork(snapshot) && readOwnerWork(snapshot, 0),
            "expected complete motion diagnostics on the bound control");
    const auto reject = [&](double& value, double invalid, auto read, std::string_view expected) {
        const double original = std::exchange(value, invalid);
        const auto result = read(snapshot);
        value = original;
        require(!result && result.error() == expected,
                std::format("bound report value {} | expected {}, got {}", invalid, expected,
                            result ? "available" : result.error()));
    };

    auto& balance = report->balance;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const auto firstWork = [](const auto& source) {
        return readOwnerWork(source, 0);
    };
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(), -infinity, infinity}) {
        reject(report->acceleration.back().gravityMetersPerSecondSquared.coordinateY, invalid, readPlanetMotion,
               "nonfiniteMotionMaximum");
        reject(report->work.front().pressureWorkJoules, invalid, firstWork, "nonfiniteOwnerWork");
        reject(report->work.front().gravityLoadImpulseKilogramMetersPerSecond.coordinateZ, invalid, firstWork,
               "nonfiniteOwnerWork");
        reject(report->work.back().gravityImpulseKilogramMetersPerSecond.coordinateX, invalid, readPlanetWork,
               "nonfiniteOwnerWork");
        reject(report->work.front().gravityLoadImpulseKilogramMetersPerSecond.coordinateZ, invalid, readPlanetWork,
               "nonfiniteOwnerWork");
        reject(report->elapsedSeconds, invalid, readMotionBalance, "invalidMotionCoverage");
        reject(balance.energyResidualJoules, invalid, readMotionBalance, "nonfiniteMotionBalance");
        reject(balance.centerOfMassResidualMeters.coordinateZ, invalid, readMotionBalance, "nonfiniteMotionBalance");
    }
    const double outside = std::nextafter(balance.energyAllowanceJoules, infinity);
    for (double residual : {-outside, outside}) {
        reject(balance.energyResidualJoules, residual, readMotionBalance, "motionEnergyResidualExceeded");
    }
    reject(balance.energyAllowanceJoules, outside, readMotionBalance, "invalidMotionEnergyAllowance");
    require(snapshot.lastInterval->endpointBalance && !snapshot.lastInterval->counts.refinedParents,
            "the independent momentum comparison requires unchanged supports");
    for (auto* residual : {&balance.momentumResidualKilogramMetersPerSecond.coordinateX,
                           &balance.angularMomentumResidualKilogramSquareMetersPerSecond.coordinateY}) {
        reject(*residual, std::nextafter(*residual, infinity), readMotionBalance, "inconsistentMotionMomentum");
    }
    require(readMotionBalance(snapshot).has_value(), "motion diagnostics did not recover after restoring the report");
    for (auto& owner : report->work) {
        owner.gravityLoadImpulseKilogramMetersPerSecond = {};
    }
    report->work.front().gravityLoadImpulseKilogramMetersPerSecond = {1, 2, -3};
    report->work.back().gravityLoadImpulseKilogramMetersPerSecond = {2, 4, 5};
    const auto work = readPlanetWork(snapshot);
    require(work && work->total.gravityLoadImpulseKilogramMetersPerSecond == world::Vector3Double{3, 6, 2},
            "expected sum of owner gravity loads (3, 6, 2) kg m/s");
    report->work.front().gravityLoadImpulseKilogramMetersPerSecond.coordinateX = std::numeric_limits<double>::max();
    reject(report->work.back().gravityLoadImpulseKilogramMetersPerSecond.coordinateX,
           std::numeric_limits<double>::max(), readPlanetWork, "nonfiniteTotalWork");
}
} // namespace derivean::engine::test::planetChecks
