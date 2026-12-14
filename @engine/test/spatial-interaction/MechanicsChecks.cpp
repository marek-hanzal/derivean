#include "MechanicsChecks.hpp"

#include "MechanicsMotion.hpp"

#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <format>

namespace derivean::engine::test::interaction {
namespace {
using spatialAccuracy::fixtures::checked;
using spatialAccuracy::fixtures::compare;
using spatialAccuracy::fixtures::require;
using world::Vector3Double;
namespace transfer = simulation::transfer;
namespace time = simulation::time;
namespace interval = simulation::interval;

constexpr world::SpaceBox pressureRegion{{1, 0, -2}, {5, 3, 2}};
constexpr double pressurePascals = 100;
constexpr double impulseNewtonSeconds = 10;
constexpr double stockInternalEnergyJoules = 64;
constexpr std::array densityKilogramsPerCubicMeter{768.0, 384.0};

// A slice at fractional height h has area A(1-h)^2. The unique affine normal momentum density with
// areal impulse j and zero first moment in height is j(8-20h). Integrating its square against the
// slice area gives 8 A j^2, so the full kinetic energy (including internal motion) is 4 A j^2/rho.
constexpr double contactKineticJoules(double areaSquareMeters, double density, double arealImpulse) {
    return 4 * areaSquareMeters * arealImpulse * arealImpulse / density;
}

void checkPrescribedPressure() {
    const auto body = [](double side, double density) -> world::MaterialPointInput {
        return {world::MaterialVolume{{Vector3Double{2, 1, 0}, {4, 1, 0}, {2, 2, 0}, {2, 1, side}}},
                {{11, density / 6}, {29, density / 6}},
                stockInternalEnergyJoules,
                {}};
    };
    const std::array bodies{body(-1, densityKilogramsPerCubicMeter[0]), body(1, densityKilogramsPerCubicMeter[1])};
    const auto rest = checked(world::makeMatterView(bodies, 42, {pressureRegion, 1, 200}), "build the pressure pair");
    const auto root = interval::rootInterval(509);
    const time::PhysicalInterval physical{0, time::ExactSeconds{1, 10}};
    const std::array proposals{transfer::RefinementFlux{0, 1, root, root, {}, 0, 0, {0, 0, pressurePascals}}};
    const std::array exchanges{
        transfer::RefinementEnergyExchange{0, contactKineticJoules(1, densityKilogramsPerCubicMeter[0], 10)},
        transfer::RefinementEnergyExchange{1, contactKineticJoules(1, densityKilogramsPerCubicMeter[1], 10)}};
    const auto moving = checked(transfer::resolveRefinementFluxes(rest, root, physical, proposals, exchanges),
                                "settle 100 Pa for 0.1 s on 1 m^2");
    require(moving.size() == bodies.size(), "the prescribed impulse did not reach both bodies");
    for (std::size_t point = 0; point < moving.size(); ++point) {
        const double impulse = point == 0 ? -impulseNewtonSeconds : impulseNewtonSeconds;
        require(moving[point].point == point, "the prescribed impulse replaced the wrong point");
        compare(moving[point].material.momentumKilogramMetersPerSecond.coordinateZ, impulse, 1e-10 * std::abs(impulse),
                std::format("pressure point {} signed impulse (N s)", point));
    }
    std::printf("pressure pair | area 1 m^2 | prescribed 100 Pa for 0.1 s | impulse +/-10 N s\n");
}
} // namespace

bool checkMechanics() try {
    checkPrescribedPressure();
    checkMechanicsMotion();
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial interaction mechanics | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::interaction
