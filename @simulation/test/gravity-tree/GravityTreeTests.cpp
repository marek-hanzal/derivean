#include "SimulationTestSupport.hpp"
#include "gravity-scaling/ScalingBody.hpp"
#include "gravity-tree/fn/IntegrateGravityTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/CommitMatter.hpp"
#include <limits>

namespace derivean::simulation::test {
void checkGravityMultipoles(int& failures);

namespace {
using gravity::GravityMethod;
using gravity::GravityStatistics;
using gravity::integrateGravityTree;

auto separatedCells() {
    std::vector<world::MaterialPointInput> points;
    for (unsigned cell = 0; cell < 12; ++cell) {
        gravityScaling::appendCell(points, {4 * (cell % 3), 4 * (cell / 3 % 2), 4 * (cell / 6)}, 1, 6000 + cell * 120);
    }
    return points;
}

auto assembleCells(std::span<const world::MaterialPointInput> points) {
    return gravity::assembleGravityField(world::assembleMaterialFields(points, 0).value()).value();
}

void compareTraversal(int& failures) {
    const auto points = separatedCells();
    const auto field = assembleCells(points);
    GravityStatistics statistics{};
    const auto estimate = integrateGravityTree(field, GravityMethod::Automatic, statistics).value();
    const auto pairs = points.size() * (points.size() - 1) / 2;
    requireSimulationCondition(
        failures,
        statistics.selfInteractions == points.size() && statistics.directPairs + statistics.representedPairs == pairs &&
            statistics.representedPairs > statistics.mutualInteractions && statistics.mutualInteractions > 0,
        "12 cells, count self, shared and individual interactions exactly once");
    requireSimulationCondition(failures,
                               statistics.reusedInteractions > 0 &&
                                   statistics.reusedInteractions < statistics.directPairs &&
                                   statistics.repeatedGeometryPeakBytes > 0,
                               "12 cells, reuse of close geometry is a subset of direct pairs");
    const auto direct = integrateGravityTree(field, GravityMethod::Direct, statistics).value();
    requireSimulationCondition(failures,
                               statistics.selfInteractions == points.size() && statistics.directPairs == pairs &&
                                   statistics.mutualInteractions == 0 && statistics.representedPairs == 0 &&
                                   statistics.reusedInteractions == 0 && statistics.repeatedGeometryPeakBytes == 0,
                               "direct traversal resets counters and visits all distinct pairs");
    const auto replay = gravity::gravityMechanics(field).value();
    bool stable = estimate.field == field && replay.field == field &&
                  estimate.potentialEnergyJoules == replay.potentialEnergyJoules;
    double forceError = 0, torqueError = 0;
    for (std::size_t index = 0; index < points.size(); ++index) {
        const auto& volume = estimate.volumes.at(index);
        const auto& repeated = replay.volumes.at(index);
        const auto& exact = direct.volumes.at(index);
        stable = stable && volume.forceNewtons == repeated.forceNewtons &&
                 volume.torqueAboutCentroidNewtonMeters == repeated.torqueAboutCentroidNewtonMeters &&
                 volume.meanAccelerationMetersPerSecondSquared == repeated.meanAccelerationMetersPerSecondSquared &&
                 volume.centroidMeters == exact.centroidMeters && volume.centroidMeters == repeated.centroidMeters &&
                 volume.selfEnergyJoules == exact.selfEnergyJoules &&
                 volume.selfEnergyJoules == repeated.selfEnergyJoules;
        forceError =
            std::max(forceError, computeVectorLength(subtractVectors(volume.forceNewtons, exact.forceNewtons)));
        torqueError =
            std::max(torqueError, computeVectorLength(subtractVectors(volume.torqueAboutCentroidNewtonMeters,
                                                                      exact.torqueAboutCentroidNewtonMeters)));
    }
    requireSimulationCondition(failures, stable,
                               "public gravity mechanics replays the tree, preserving centroids and self energies");
    requireSimulationNear(failures, "12 cells maximum vector force difference", forceError, 0, 1e-10, "N");
    requireSimulationNear(failures, "12 cells maximum intrinsic torque difference", torqueError, 0, 1e-10, "N m");
    requireSimulationNear(failures, "12 cells total energy", estimate.potentialEnergyJoules,
                          direct.potentialEnergyJoules, 1e-10, "J");
}

void checkFallback(int& failures) {
    auto points = separatedCells();
    GravityStatistics statistics{};
    const auto small = assembleCells(std::span(points).first(6));
    const auto estimate = integrateGravityTree(small, GravityMethod::Automatic, statistics).value();
    requireSimulationCondition(failures,
                               statistics.selfInteractions == 6 && statistics.directPairs == 15 &&
                                   statistics.mutualInteractions == 0 && statistics.repeatedGeometryPeakBytes == 0 &&
                                   estimate.field == small,
                               "single cell retains original small solver");
    points.back().components.front().kilograms = std::numeric_limits<double>::min();
    const auto unresolved = integrateGravityTree(assembleCells(points), GravityMethod::Automatic, statistics);
    requireSimulationCondition(failures, !unresolved && unresolved.error().find("71") != std::string::npos,
                               "underflowing last mass rejects the whole traversal and identifies the failing volume");
    const auto missing = integrateGravityTree({}, GravityMethod::Automatic, statistics);
    requireSimulationCondition(failures,
                               !missing && !missing.error().empty() && statistics.directPairs == 0 &&
                                   statistics.selfInteractions == 0,
                               "missing field does not retain previous counters or a partial result");
}
} // namespace

int runGravityTreeTests() {
    int failures = 0;
    checkGravityMultipoles(failures);
    compareTraversal(failures);
    checkFallback(failures);
    return failures;
}
} // namespace derivean::simulation::test
