#include "Replay.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <cstdio>

namespace derivean::engine::test::motionReplay {
namespace {
namespace thermal = simulation::thermodynamics;
// Measured S04 input at point 3 on the old seed 42 start, reproduced in docs/motion-state.md.
// Only the two masses, volume and internal energy enter the material inversion.
constexpr std::array components{world::ComponentMass{thermal::ironComponent, 1.1883210513340912e21},
                                world::ComponentMass{thermal::forsteriteComponent, 2.777573089290909e21}};
constexpr double rejectedVolumeCubicMeters = 6.254761551164114e17;
constexpr double internalEnergyJoules = 3.0499630805429234e28;

world::MatterView isolatedOwner(double volumeCubicMeters) {
    constexpr double side = 0x1p20;
    const double height = 6 * volumeCubicMeters / (side * side);
    const world::MaterialVolume support{{world::Vector3Double{}, {side, 0, 0}, {0, side, 0}, {0, 0, height}}};
    const world::MaterialPointInput point{support, {components.begin(), components.end()}, internalEnergyJoules, {}};
    return checked(world::makeMatterView(std::array{point}, 1,
                                         {{{-side, -side, -side}, {4 * side, 4 * side, 4 * side}}, side, 256}));
}
} // namespace

void checkPressureLimit() {
    const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    const auto composition = thermal::mixture::bindComposition(components, laws);
    require(composition && composition->maximumPressurePascals == 170e9, "expected the S04 silicate pressure ceiling");
    const auto maximum = composition->maximumPressurePascals;
    // Two independent input states at zero duration, with the same mass and internal energy.
    const auto released = isolatedOwner(rejectedVolumeCubicMeters * (1 + 1e-8));
    const auto valid = simulation::motion::advanceMotion(released, 1, 0);
    require(valid && valid->material.size() == 1 && valid->material.front().pressurePascals < maximum,
            valid ? "the released owner did not return below the pressure ceiling" : valid.error().reason);

    const auto compressed = isolatedOwner(rejectedVolumeCubicMeters);
    const auto volume = world::materialVolumeCubicMeters(compressed->fields->extents.front());
    compare(volume, rejectedVolumeCubicMeters, "isolated control volume m³",
            2 * std::numeric_limits<double>::epsilon() * rejectedVolumeCubicMeters);
    const auto rejected = simulation::motion::advanceMotion(compressed, 1, 0);
    require(!rejected && rejected.error().point == 0 && rejected.error().elapsedSeconds == 0 &&
                rejected.error().materialLimit && rejected.error().reason.contains("No occupied solution") &&
                rejected.error().reason.contains(std::format("{}] Pa", maximum)) &&
                rejected.error().reason.contains(std::format("{} m³ and {} J", volume, internalEnergyJoules)),
            rejected ? "overcompressed control bypassed S04" : rejected.error().reason);
    const thermal::mixture::Inventory inventory{volume, internalEnergyJoules};
    const auto residual = [&](double pressure) {
        const auto trial = thermal::mixture::solveIsobar(*composition, inventory, pressure);
        require(trial && !trial->outsideTemperatureRange && !trial->outsideIntersectionEnergyRange,
                "pressure control hit a temperature or intersection limit");
        return trial->balance.volumeCubicMeters - volume;
    };
    const auto excess = residual(maximum);
    const auto allowance = thermal::mixture::volumeTolerance(inventory);
    require(excess > allowance && residual(maximum - 100) > excess,
            "pressure control did not isolate the 170 GPa volume constraint");
    std::puts(std::format("S10 | isolated owner at 170 GPa | excess {} m³ vs {} m³ | {} PASS", excess, allowance,
                          rejected.error().reason)
                  .c_str());
}
} // namespace derivean::engine::test::motionReplay
