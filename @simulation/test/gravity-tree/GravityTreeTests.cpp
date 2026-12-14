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

// Each 4 by 4 by 4 cluster divides evenly three times down to eight-volume
// leaves. Only cross-cluster interactions meet the opening criterion.
auto distantClusters() {
    std::vector<world::MaterialPointInput> points;
    for (double origin : {0.0, 96.0}) {
        for (unsigned index = 0; index < 64; ++index) {
            const unsigned layer = index / 16;
            const world::Vector3Double position{origin + 3 * (index % 4), 3.0 * (index / 4 % 4), 3.0 * layer};
            world::MaterialVolume extent{{position, addVectors(position, {1, 0, 0}), addVectors(position, {0, 1, 0}),
                                          addVectors(position, {0, 0, 1})}};
            points.push_back({extent, {{7, 1000}}, 0, {}});
        }
    }
    return points;
}

void checkOpening(int& failures) {
    auto points = distantClusters();
    const auto check = [&](const char* description, std::size_t interactions, std::size_t represented) {
        GravityStatistics statistics{};
        const auto field = assembleCells(points);
        const auto estimate = integrateGravityTree(field, GravityMethod::Automatic, statistics).value();
        requireSimulationNear(failures, description, statistics.mutualInteractions, interactions, 0.5, "node pairs");
        requireSimulationCondition(failures,
                                   statistics.representedPairs == represented &&
                                       statistics.directPairs + represented == 128 * 127 / 2 &&
                                       statistics.selfInteractions == 128,
                                   "distant clusters retain all distinct pairs and self interactions");
        return estimate;
    };
    // A sub-threshold mass leaves one branch unprepared. Its three siblings
    // can each interact with the complete opposite cluster.
    check("both clusters prepared", 1, 64 * 64);
    points.front().components.front().kilograms = 0x1p-101;
    const auto left = check("open the unprepared left cluster first", 3, 56 * 64);
    GravityStatistics statistics{};
    const auto direct = integrateGravityTree(left.field, GravityMethod::Direct, statistics).value();
    const auto maximumDifference = [&](auto component) {
        double maximum = 0;
        for (std::size_t index = 0; index < points.size(); ++index) {
            const auto difference =
                subtractVectors(left.volumes.at(index).*component, direct.volumes.at(index).*component);
            maximum = std::max(maximum, computeVectorLength(difference));
        }
        return maximum;
    };
    // At 96 m the cross terms are well resolved. Allow rounding of the 128-volume reductions.
    requireSimulationNear(failures, "one unprepared path, maximum force difference",
                          maximumDifference(&gravity::VolumeGravity::forceNewtons), 0, 1e-17, "N");
    requireSimulationNear(failures, "one unprepared path, maximum intrinsic couple difference",
                          maximumDifference(&gravity::VolumeGravity::torqueAboutCentroidNewtonMeters), 0, 1e-17, "N m");
    requireSimulationNear(failures, "one unprepared path, total energy", left.potentialEnergyJoules,
                          direct.potentialEnergyJoules, 1e-15, "J");
    points.back().components.front().kilograms = 0x1p-101;
    check("both clusters unprepared, open both paths", 9, 56 * 56);
    points.front().components.front().kilograms = 1000;
    check("open the unprepared right cluster first", 3, 64 * 56);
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
    checkOpening(failures);
    checkFallback(failures);
    return failures;
}
} // namespace derivean::simulation::test
