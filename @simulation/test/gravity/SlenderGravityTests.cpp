#include "SimulationTestSupport.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/CommitMatter.hpp"
#include <format>
#include <numbers>

namespace derivean::simulation::test {
namespace {
using world::Vector3Double;

// Independent reference integrals, normalized by G times both masses. See docs/gravity-slender.md.
struct CrossingReference {
    double energyPerMeter;
    Vector3Double forcePerSquareMeter;
    Vector3Double firstMomentPerMeter;
    Vector3Double secondMomentPerMeter;
};

void compareInteraction(int& failures, const std::string& description, const gravity::GravityMechanics& result,
                        std::size_t firstSlot, double massProductKilogramsSquared, double halfLengthMeters,
                        const CrossingReference& reference, const auto& rotate) {
    const auto& first = result.volumes.at(firstSlot);
    const auto& second = result.volumes.at(1 - firstSlot);
    const double scale =
        gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massProductKilogramsSquared;
    const double energyJoules = reference.energyPerMeter * scale;
    requireSimulationNear(failures, (description + " mutual energy").c_str(),
                          result.potentialEnergyJoules - first.selfEnergyJoules - second.selfEnergyJoules, energyJoules,
                          -1e-4 * energyJoules, "J");
    const double forceNewtons = computeVectorLength(reference.forcePerSquareMeter) * scale;
    const auto compare = [&](const char* name, Vector3Double actual, Vector3Double expected, double allowance,
                             const char* unit) {
        const auto target = scaleVector(rotate(expected), scale);
        requireSimulationNear(failures, std::format("{} {} vector error", description, name).c_str(),
                              computeVectorLength(subtractVectors(actual, target)), 0, allowance, unit);
        // All nine reference components are nonzero. Check small lateral forces and intrinsic couples
        // independently because the overall scale could otherwise mask a lost component.
        const auto component = [&](const char* axis, double observed, double predicted) {
            requireSimulationNear(failures, std::format("{} {} {}", description, name, axis).c_str(), observed,
                                  predicted, 1e-3 * std::abs(predicted), unit);
        };
        component("X", actual.coordinateX, target.coordinateX);
        component("Y", actual.coordinateY, target.coordinateY);
        component("Z", actual.coordinateZ, target.coordinateZ);
    };
    compare("force", first.forceNewtons, reference.forcePerSquareMeter, 1e-4 * forceNewtons, "N");
    compare("first torque", first.torqueAboutCentroidNewtonMeters, reference.firstMomentPerMeter, 1e-4 * forceNewtons,
            "N m");
    compare("second torque", second.torqueAboutCentroidNewtonMeters, reference.secondMomentPerMeter,
            1e-4 * forceNewtons * halfLengthMeters, "N m");
    const auto angular = addVectors(
        computeCrossProduct(subtractVectors(first.centroidMeters, second.centroidMeters), first.forceNewtons),
        addVectors(first.torqueAboutCentroidNewtonMeters, second.torqueAboutCentroidNewtonMeters));
    requireSimulationNear(failures, (description + " force balance").c_str(),
                          computeVectorLength(addVectors(first.forceNewtons, second.forceNewtons)), 0,
                          1e-14 * forceNewtons, "N");
    requireSimulationNear(failures, (description + " moment balance").c_str(), computeVectorLength(angular), 0,
                          1e-13 * forceNewtons, "N m");
}

void checkCrossing(int& failures, double heightMeters, double halfLengthMeters, double angleRadians,
                   Vector3Double shiftMeters, const CrossingReference& reference, bool transformed = false,
                   double gapFraction = 0.1) {
    const double gapMeters = heightMeters * gapFraction;
    const auto description = std::format(
        "crossing h={} m, gap={} m, half-length={} m, angle={} rad, shift=({}, {}) m, transformed={}", heightMeters,
        gapMeters, halfLengthMeters, angleRadians, shiftMeters.coordinateX, shiftMeters.coordinateY, transformed);
    const auto rotate = [transformed](Vector3Double vector) {
        if (!transformed) {
            return vector;
        }
        const auto [coordinateX, coordinateY, coordinateZ] = vector;
        return Vector3Double{0.36 * coordinateX - 0.48 * coordinateY + 0.8 * coordinateZ,
                             0.8 * coordinateX + 0.6 * coordinateY,
                             -0.48 * coordinateX + 0.64 * coordinateY + 0.6 * coordinateZ};
    };
    const auto place = [&](Vector3Double corner) {
        return transformed ? addVectors(rotate(corner), Vector3Double{0.75, -1, 0.25}) : corner;
    };
    const auto other = [&](double along, double across, double height) {
        const double sine = std::sin(angleRadians);
        const double cosine = angleRadians == std::numbers::pi / 2 ? 0 : std::cos(angleRadians);
        return place(addVectors(shiftMeters, Vector3Double{along * cosine + across * sine,
                                                           along * sine - across * cosine, gapMeters + height}));
    };
    world::MaterialVolume horizontal{
        {place({-1, 0, 0}), place({1, 0, 0}), place({0, heightMeters, 0}), place({0, 0, -heightMeters})}};
    world::MaterialVolume vertical{{other(-halfLengthMeters, 0, 0), other(halfLengthMeters, 0, 0),
                                    other(0, heightMeters, 0), other(0, 0, heightMeters)}};
    const double firstMassKilograms = transformed ? 7 : 1;
    const double secondMassKilograms = transformed ? 3 : 1;
    std::array<world::MaterialPointInput, 2> points{
        {{horizontal, {{1, firstMassKilograms}}, 0, {}}, {vertical, {{1, secondMassKilograms}}, 0, {}}}};
    if (transformed) {
        std::swap(points[0], points[1]);
        std::swap(points[0].extent.cornersMeters[1], points[0].extent.cornersMeters[3]);
        std::swap(points[1].extent.cornersMeters[0], points[1].extent.cornersMeters[1]);
    }

    world::MatterView inventory;
    const auto committed = commitMatter(inventory, points, {{{-3, -3, -3}, {3, 3, 3}}, 0.25, 10000});
    if (!committed) {
        requireSimulationCondition(failures, false, (description + " " + committed.error()).c_str());
        return;
    }
    const auto result = gravity::assembleGravityField(inventory->fields).and_then(gravity::gravityMechanics);
    if (!result) {
        requireSimulationCondition(failures, false, (description + " " + result.error()).c_str());
        return;
    }
    compareInteraction(failures, description, *result, transformed ? 1 : 0, firstMassKilograms * secondMassKilograms,
                       halfLengthMeters, reference, rotate);
}

// Both off-axis vertices have the same transverse displacement, so the narrow transition
// moves across the entire range of the other filament length (docs/gravity-slender.md).
void checkMovingCrossing(int& failures, double halfLengthMeters, double widthMeters, double heightMeters,
                         double massKilograms, const auto& compare, double shiftMeters = 0) {
    const double gapMeters = heightMeters / 10;
    const world::MaterialVolume horizontal{{Vector3Double{-halfLengthMeters, 0, 0},
                                            {halfLengthMeters, 0, 0},
                                            {shiftMeters, widthMeters, 0},
                                            {shiftMeters, widthMeters, -heightMeters}}};
    const world::MaterialVolume vertical{{Vector3Double{0, -halfLengthMeters, gapMeters},
                                          {0, halfLengthMeters, gapMeters},
                                          {widthMeters, 0, gapMeters},
                                          {widthMeters, 0, gapMeters + heightMeters}}};
    std::array<world::MaterialPointInput, 2> points{
        {{horizontal, {{1, massKilograms}}, 0, {}}, {vertical, {{1, massKilograms}}, 0, {}}}};
    for (std::size_t first : {0u, 1u}) {
        const auto description = std::format("crossing half-length {} m width {} m gap {} m shift {} m first slot {}",
                                             halfLengthMeters, widthMeters, gapMeters, shiftMeters, first);
        if (first == 1) {
            std::swap(points[0], points[1]);
        }
        world::MatterView inventory;
        const auto committed = commitMatter(inventory, points, {{{-40, -40, -40}, {40, 40, 40}}, 2, 20000});
        if (!committed) {
            requireSimulationCondition(failures, false, (description + " " + committed.error()).c_str());
            continue;
        }
        const gravity::binding::Sources sources{inventory->fields};
        const auto [field, assembly] = gravity::binding::assemble(sources);
        if (!field.value) {
            requireSimulationCondition(failures, false, (description + " " + assembly.value.reason).c_str());
            continue;
        }
        const auto [mechanics, decision] = gravity::binding::integrate(sources, field);
        if (!mechanics.value) {
            requireSimulationCondition(failures, false, (description + " " + decision.value.reason).c_str());
            continue;
        }
        compare(description, *mechanics.value, first);
    }
}

void checkMovingForce(int& failures, double halfLengthMeters, double widthMeters, double heightMeters,
                      double massKilograms, double lateralNewtons, double verticalNewtons) {
    checkMovingCrossing(
        failures, halfLengthMeters, widthMeters, heightMeters, massKilograms,
        [&](const std::string& description, const gravity::GravityMechanics& result, std::size_t first) {
            const auto force = result.volumes.at(first).forceNewtons;
            const Vector3Double target{lateralNewtons, -lateralNewtons, verticalNewtons};
            requireSimulationNear(failures, (description + " force vector error").c_str(),
                                  computeVectorLength(subtractVectors(force, target)), 0,
                                  1e-4 * computeVectorLength(target), "N");
            requireSimulationNear(failures, (description + " force X").c_str(), force.coordinateX, lateralNewtons,
                                  1e-3 * lateralNewtons, "N");
            requireSimulationNear(failures, (description + " force Y").c_str(), force.coordinateY, -lateralNewtons,
                                  1e-3 * lateralNewtons, "N");
        });
}

void checkEndpointSwitch(int& failures, double widthMeters, double heightMeters, const CrossingReference& reference) {
    checkMovingCrossing(
        failures, 1, widthMeters, heightMeters, 1,
        [&](const std::string& description, const gravity::GravityMechanics& result, std::size_t first) {
            compareInteraction(failures, description, result, first, 1, 1, reference, [](Vector3Double value) {
                return value;
            });
        },
        widthMeters / 2);
}
} // namespace

void checkSlenderGravity(int& failures) {
    checkEndpointSwitch(failures, 4.373e-4, 1.102e-6,
                        {-4.20543320081764,
                         {0.0109112948383, -0.03791229020934, 14.1255847795702},
                         {0.00102874699917, -0.00257246173255, -1.34430279061e-5},
                         {-0.00411728104362, 0.00102818939107, 1.16840213954e-5}});
    checkMovingForce(failures, 1, 0.0004373094789373604, 1.101893707003671e-6, 1, 2.53008517e-12, 9.4244195e-10);
    checkMovingForce(failures, 32, 0.024, 0.002, 3.5427850167622386, 4.79689949e-14, 1.153236449e-11);
    constexpr CrossingReference shallow{-7.8125579738175,
                                        {15.19492127077, -494.12180670033, 630.4128024092},
                                        {-0.00586330164352, -280.43628779971, -59.60051767858},
                                        {0.023755125878, -3.24804835365, -162.75360971516}};
    checkCrossing(failures, 1e-4, 1.000000000001, 0.006, {0.45, 0, 0}, shallow, false, 0.5);
    checkCrossing(failures, 1e-4, 1.000000000001, 0.006, {0.45, 0, 0}, shallow, true, 0.5);
    checkCrossing(failures, 1e-4, 1.000000000001, 0.007, {0.45, 0, 0},
                  {-7.6610844718885,
                   {14.879967137014, -426.80402316234, 548.13993725715},
                   {-0.00512231893117, -244.28472876612, -50.84982040219},
                   {0.02039606011889, -2.37685092659, -141.21132072171}},
                  false, 0.5);
    constexpr double perpendicular = std::numbers::pi / 2;
    constexpr CrossingReference standard{-4.204370296707,
                                         {0.004519107475, -0.004519107425, 14.1088785622165},
                                         {0.0001175092422, -0.0004699600598, -3.20104423e-7},
                                         {-0.0004699600598, 0.0001175092422, 3.20104424e-7}};
    checkCrossing(failures, 1e-4, 1, perpendicular, {}, standard);
    checkCrossing(failures, 1e-4, 1, perpendicular, {}, standard, true);
    checkCrossing(failures, 1e-4, 1.000000000001, perpendicular, {},
                  {-4.2043702967049,
                   {0.004519107525, -0.004519107466, 14.1088785622024},
                   {0.0001175092422, -0.0004699600598, -3.20104429e-7},
                   {-0.0004699600598, 0.0001175092422, 3.20104430e-7}});
    checkCrossing(failures, 1e-6, 1.000000000001, perpendicular, {},
                  {-4.205441989309,
                   {7.28193672e-5, -7.28191150e-5, 14.1367293327003},
                   {1.17805062e-6, -4.71218926e-6, -5.273071e-11},
                   {-4.71218926e-6, 1.17805062e-6, 5.273078e-11}});
    checkCrossing(failures, 1e-6, 1.01, perpendicular, {},
                  {-4.1845478458583,
                   {7.21305168e-5, -7.14118879e-5, 13.996763694401},
                   {1.16638686e-6, -4.66553471e-6, -5.188277e-11},
                   {-4.66553493e-6, 1.16638707e-6, 5.206243e-11}});
    checkCrossing(failures, 0.0015, 1.01, perpendicular, {},
                  {-4.1686632446179,
                   {0.04308899005, -0.04265455888, 13.7131824523438},
                   {0.001704492427, -0.006808342121, -4.39979996e-5},
                   {-0.006808546744, 0.001704678792, 4.41609113e-5}});
    checkCrossing(failures, 0.0015, 1.01, 1.05, {0.1, 0.2, 0},
                  {-3.6874944748408,
                   {0.078693063965, 4.91823018142, 9.31461446837},
                   {0.001507651256, 0.127276842986, 0.708812995913},
                   {1.851757848898, -1.06169735841, -0.231084577235}},
                  true);
    checkCrossing(failures, 1e-6, 1.01, 0.2, {},
                  {-6.8739890820243,
                   {0.00074972034, -0.00743448451, 70.44497313837},
                   {5.86944232e-6, -0.000234001235, 8.64790727007},
                   {-4.07364158e-5, 0.00023050287, -8.64790727007}});
}
} // namespace derivean::simulation::test
