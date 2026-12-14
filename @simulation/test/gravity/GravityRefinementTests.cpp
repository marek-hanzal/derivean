#include "SimulationTestSupport.hpp"
#include "gravity-interaction/fn/IntegrateRegion.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/CommitMatter.hpp"

namespace derivean::simulation::test {
namespace {

void checkCrossingVolumes(int& failures) {
    constexpr double heightMeters = 0.0015;
    constexpr double gapMeters = 0.00015;
    const world::MaterialVolume horizontal{
        {world::Vector3Double{-1, 0, 0}, {1, 0, 0}, {0, heightMeters, 0}, {0, 0, -heightMeters}}};
    const world::MaterialVolume vertical{{world::Vector3Double{0, -1.01, gapMeters},
                                          {0, 1.01, gapMeters},
                                          {heightMeters, 0, gapMeters},
                                          {0, 0, gapMeters + heightMeters}}};
    const std::array<world::MaterialPointInput, 2> points{{{horizontal, {{1, 1}}, 0, {}}, {vertical, {{1, 1}}, 0, {}}}};
    world::MatterView inventory;
    const auto committed = commitMatter(inventory, points, {{{-3, -3, -3}, {3, 3, 3}}, 0.25, 10000});
    if (!committed) {
        requireSimulationCondition(failures, false, committed.error().c_str());
        return;
    }
    const auto result = gravity::assembleGravityField(inventory->fields).and_then(gravity::gravityMechanics);
    if (!result) {
        requireSimulationCondition(
            failures, result.error().contains("Gravity pair 0, 1") && result.error().contains("refinement budget"),
            result.error().c_str());
        return;
    }
    // Independent rectangular solid-angle integral, with unit masses and lengths in metres (docs/gravity.md).
    constexpr double referenceNewtons =
        13.7131824523438 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    requireSimulationNear(failures, "crossing 1 kg tetrahedra, height 1.5 mm, gap 0.15 mm, vertical force",
                          result->volumes.at(0).forceNewtons.coordinateZ, referenceNewtons, 1e-4 * referenceNewtons,
                          "N");
}

// Exercise the actual subdivision and stopping test with prescribed rule readings in newtons.
constexpr std::array triangle{world::Vector3Double{-1, 0, 0}, world::Vector3Double{1, 0, 0},
                              world::Vector3Double{0, 1, 0}};

auto refinementControl(const auto& forceNewtons) {
    const gravity::GravityBody first{{}, {}, 1, 1}, second{{}, {0, 0, 1}, 1, 1};
    const auto evaluate = [&](const auto& vertices,
                              bool coarse) -> std::expected<gravity::GravityInteraction, std::string> {
        return gravity::GravityInteraction{-1, {0, 0, forceNewtons(vertices, coarse)}, {}, {}};
    };
    return gravity::integrateRegion(first, second, triangle, evaluate, true, false);
}

auto uniformChildren(double initialForceNewtons, double childDifferenceNewtons) {
    return refinementControl([&](const auto& vertices, bool coarse) {
        if (vertices == triangle) {
            return coarse ? 2 * initialForceNewtons : initialForceNewtons;
        }
        return coarse ? 1 + childDifferenceNewtons : 1;
    });
}

void checkChangingScale(int& failures) {
    const auto tooLarge = uniformChildren(1e6, 0.01);
    requireSimulationCondition(failures, !tooLarge && tooLarge.error().contains("refinement budget"),
                               "1% unresolved force after a 1 MN initial estimate must exhaust the budget");
    const auto tooSmall = uniformChildren(1e-6, 1e-6);
    requireSimulationCondition(failures, tooSmall && tooSmall->forceOnFirstNewtons.coordinateZ == 1,
                               "1 micronewton error on 1 N is resolved despite a 1 micronewton initial estimate");

    // Refining the large half exposes the other half's 1% discrepancy. Both halves must then be split.
    const auto updated = refinementControl([](const auto& vertices, bool coarse) {
        constexpr std::array left{triangle[0], world::Vector3Double{}, triangle[2]};
        constexpr std::array right{world::Vector3Double{}, triangle[1], triangle[2]};
        if (vertices == triangle || vertices == left) {
            return coarse ? 0x1p61 : 0x1p60;
        }
        return vertices == right && !coarse ? 1.01 : 1.0;
    });
    requireSimulationCondition(failures, updated && updated->forceOnFirstNewtons.coordinateZ == 1,
                               "a 2^60 N neighbour must not hide an unresolved half or erase its final 1 N reading");

    const auto cancelled = refinementControl([](const auto& vertices, bool coarse) {
        if (vertices == triangle) {
            return coarse ? 2.0 : 1.0;
        }
        return vertices[0] == triangle[0] ? -1.0 : 1.0;
    });
    requireSimulationCondition(failures, !cancelled && cancelled.error().contains("quadrature scale"),
                               "opposite 1 N child readings leave no representable mutual force scale");
}
} // namespace

void checkGravityRefinement(int& failures) {
    checkChangingScale(failures);
    checkCrossingVolumes(failures);
}
} // namespace derivean::simulation::test
