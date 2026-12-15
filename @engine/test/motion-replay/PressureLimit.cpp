#include "Replay.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <charconv>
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

world::MatterView isolatedOwner(double volumeCubicMeters, double strainPerSecond = 0) {
    constexpr double side = 0x1p20;
    const double height = 6 * volumeCubicMeters / (side * side);
    const world::MaterialVolume support{{world::Vector3Double{}, {side, 0, 0}, {0, side, 0}, {0, 0, height}}};
    world::MaterialPointInput point{support, {components.begin(), components.end()}, internalEnergyJoules, {}};
    if (strainPerSecond != 0) {
        using enum world::MaterialFieldQuantity;
        const double density = (components[0].kilograms + components[1].kilograms) / volumeCubicMeters;
        const double gradient = density * strainPerSecond;
        point.fieldGradients = {
            {momentumX, 0, {gradient, 0, 0}}, {momentumY, 0, {0, gradient, 0}}, {momentumZ, 0, {0, 0, gradient}}};
    }
    return checked(world::makeMatterView(std::array{point}, 1,
                                         {{{-side, -side, -side}, {4 * side, 4 * side, 4 * side}}, side, 256}));
}

// S03 exposes the rejected state through its diagnostic. Read those binary64 values back and
// check the actual volume deficit independently of the reported classification.
void checkPressureDeficit(const thermal::mixture::Composition& composition, std::string_view reason) {
    constexpr std::string_view prefix = "No occupied solution for ";
    const auto maximum = composition.maximumPressurePascals;
    const auto position = reason.find(prefix);
    require(position != std::string_view::npos && reason.contains(std::format("{}] Pa", maximum)), reason);
    auto remaining = reason.substr(position + prefix.size());
    const auto read = [&](std::string_view suffix) {
        double value = 0;
        const auto [end, error] = std::from_chars(remaining.data(), remaining.data() + remaining.size(), value);
        require(error == std::errc{} && std::isfinite(value), reason);
        remaining.remove_prefix(static_cast<std::size_t>(end - remaining.data()));
        require(remaining.starts_with(suffix), reason);
        remaining.remove_prefix(suffix.size());
        return value;
    };
    const auto volume = read(" m³ and ");
    const auto energy = read(" J in ");
    const thermal::mixture::Inventory inventory{volume, energy};
    const auto residual = [&](double pressure) {
        const auto trial = thermal::mixture::solveIsobar(composition, inventory, pressure);
        require(trial && !trial->outsideTemperatureRange && !trial->outsideIntersectionEnergyRange,
                "pressure control hit a temperature or intersection limit");
        return trial->balance.volumeCubicMeters - volume;
    };
    const auto excess = residual(maximum);
    const auto allowance = thermal::mixture::volumeTolerance(inventory);
    require(excess > allowance && residual(maximum - 100) > excess,
            "pressure control did not isolate the 170 GPa volume constraint");
    std::puts(
        std::format("S10 | isolated owner at 170 GPa | excess {} m³ vs {} m³ | {} PASS", excess, allowance, reason)
            .c_str());
}

// Initially uniform inward strain about the centroid. All later states are computed by S03.
void checkCompression(const thermal::mixture::Composition& composition) {
    const auto matter = isolatedOwner(rejectedVolumeCubicMeters * 1.0016, -0.001);
    auto initial = simulation::motion::advanceMotion(matter, 1, 0);
    require(initial && initial->material.at(0).pressurePascals < composition.maximumPressurePascals,
            initial ? "invalid compression control opening pressure" : initial.error().reason);
    const auto start = simulation::time::deepTimeBoundary(0, totalSeconds).value();
    const auto sample = std::make_shared<const seededPlanet::Store::Sample>(matter, start, std::monostate{});
    const Snapshot source{1,
                          sample,
                          std::move(initial->material),
                          std::move(initial->mechanics),
                          {0},
                          checked(world::measureSurfaceReference(matter)),
                          simulation::initialMixing::algorithmVersion,
                          1,
                          std::make_shared<const simulation::motion::MotionReport>(std::move(initial->report))};
    checkReceiptComparison(source);
    // Intercept the pressure cut both before and after the first accepted private substep.
    checkPressureDeficit(composition, interceptPressureCut(source, 1, false));
    checkPressureDeficit(composition, interceptPressureCut(source, 8, true));
    checkScheduling(source);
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
    checkPressureDeficit(*composition, rejected.error().reason);
    checkCompression(*composition);
}
} // namespace derivean::engine::test::motionReplay
