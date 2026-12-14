#include "FluxKineticChecks.hpp"

#include "FluxFixture.hpp"
#include "FluxSettlementChecks.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <string>

namespace derivean::engine::test::spatialAccuracy::flux {
void checkVariableDensityFluxEnergy() {
    using namespace fixtures;
    namespace transfer = simulation::transfer;
    using world::Vector3Double;
    const auto body = [](double side) -> world::MaterialPointInput {
        const world::MaterialVolume extent{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, side}}};
        return {extent,
                {{firstComponent, 5.0 / 24}},
                1,
                {},
                {{world::MaterialFieldQuantity::componentMass, firstComponent, {0, 0, side}}}};
    };
    const std::array bodies{body(-1), body(1)};
    const auto rest = checked(world::makeMatterView(bodies, 42, {{{-1, -1, -2}, {2, 2, 2}}, 0.5, 200}),
                              "commit the variable-density kinetic control");
    const auto root = simulation::interval::rootInterval(558);
    const simulation::time::PhysicalInterval physical{11, 1};
    // The area is 1/2 m^2. The resulting signed impulse is +1/16 kg m/s on the upper side.
    const std::array proposals{
        transfer::RefinementFlux{coarsePoint, finePoints.front(), root, root, {}, 0, 0, {0, 1.0 / 8, 0}}};
    const auto unfunded = transfer::resolveRefinementFluxes(rest, root, physical, proposals);
    require(!unfunded && unfunded.error().find("resolved kinetic energy change") != std::string::npos,
            "unfunded variable-density kinetic energy was accepted");

    // Let h = |Z|. Each slice has area (1-h)^2/2. Requiring integral p = 1/16 and integral h*p = 0
    // gives p(h) = 1 - 5h/2. Integrate p(h)^2 * (1-h)^2 / (4(1+h)) from 0 to 1 by polynomial division.
    const double kineticJoules = 49 * std::log(2.0) / 4 - 1625.0 / 192;
    const std::array exchanges{transfer::RefinementEnergyExchange{coarsePoint, kineticJoules},
                               transfer::RefinementEnergyExchange{finePoints.front(), kineticJoules}};
    const auto replacements = checked(transfer::resolveRefinementFluxes(rest, root, physical, proposals, exchanges),
                                      "settle with the independently integrated kinetic energy");
    const auto moving = applyFluxReplacements(rest, replacements);
    require(replacements.size() == bodies.size(), "the kinetic control must update both bodies");
    constexpr double sampleTolerance = 2e-14;
    for (std::size_t index = 0; index < replacements.size(); ++index) {
        const auto point = replacements[index].point;
        const double side = point == coarsePoint ? -1 : 1;
        compare(moving->fields->internalEnergyJoules.at(point), 1 - kineticJoules, sampleTolerance,
                "internal energy after the explicit conversion (J)");
        for (const auto& corner : bodies[index].extent.cornersMeters) {
            const double height = std::abs(corner.coordinateZ);
            const auto sample = checked(world::sampleMaterialField(*moving->fields, point, corner),
                                        "sample the resulting affine kinetic state");
            compare(sample.densityKilogramsPerCubicMeter, 1 + height, sampleTolerance, "shifted density (kg/m^3)");
            compare(sample.momentumKilogramMetersPerSecondPerCubicMeter.coordinateY, side * (1 - 2.5 * height),
                    sampleTolerance, std::format("point {} Y momentum density (kg/(m^2 s))", point));
            require(sample.momentumKilogramMetersPerSecondPerCubicMeter.coordinateX == 0 &&
                        sample.momentumKilogramMetersPerSecondPerCubicMeter.coordinateZ == 0,
                    "conversion created other coordinates of momentum");
        }
    }
}
} // namespace derivean::engine::test::spatialAccuracy::flux
