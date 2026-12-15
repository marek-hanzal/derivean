#include "LayerChecks.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <vector>

namespace derivean::simulation::test::motionReference::layers {
namespace {
// The unit tetrahedra and S04 state from BoostContact.cpp. Each tip has pressure load p / 6.
constexpr double massKilograms = 722.96618139221391;
constexpr double acceleration = 20 * 27.246e9 / (6 * massKilograms);

void checkCut(double durationSeconds, double speedMetersPerSecond, double halfGapMeters) {
    std::vector<world::MaterialPointInput> owners;
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * massKilograms},
                                                        {thermodynamics::forsteriteComponent, 0.7 * massKilograms}};
    for (double side : {-1., 1.}) {
        const double height = side * halfGapMeters;
        const world::MaterialVolume extent{{{{0, 0, height}, {1, 0, height}, {0, 1, height}, {0, 0, height + side}}}};
        owners.push_back(
            {extent, composition, 2127681698.9937918, {0, 0, -side * speedMetersPerSecond * massKilograms}});
    }
    const auto label = std::format("S04 impact over {} s with half gap {} m", durationSeconds, halfGapMeters);
    const auto start = checked(world::makeMatterView(owners, 474, {{{-2, -2, -2}, {2, 2, 2}}, 2, 200}), label);
    const auto trial =
        motion::advanceMotion(start, 475, durationSeconds, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
    require(!trial && trial.error().retrySeconds,
            std::format("{} expected a shorter trial, got {}", label, trial ? "accepted" : trial.error().reason));

    // Uniform translation preserves pressure in the predictor. With S05 gravity, midpoint tip
    // acceleration differed by 2 epsilon from this estimate on arm64. Use the layer arithmetic budget.
    // Solve d = v t + a t² / 2 after scaling by sqrt(d), including subnormal d.
    const double scale = std::sqrt(halfGapMeters);
    const double rate = speedMetersPerSecond / scale;
    const double expected = 2 * scale / (rate + std::hypot(rate, std::sqrt(2 * acceleration)));
    compare(*trial.error().retrySeconds, expected, rounding * expected, label + " proposed cut (s)");
}
} // namespace

void checkRefinedImpact() {
    // Translation alone closes the gap at 3/4 of the half-step. With pressure the first
    // frozen chord crosses just after half its duration in one case and before 2^-37 in the other.
    constexpr double durationSeconds = 0x1p-21;
    constexpr double predictedSeconds = 0.375 * durationSeconds;
    for (double speed : {0.5 * acceleration * predictedSeconds * (1 + 0x1p-36), 0x1.8p-35}) {
        checkCut(durationSeconds, speed, speed * predictedSeconds);
    }
    // From rest the linear cut rounds to one subnormal second. The accelerated time has a midpoint.
    checkCut(0x1p-26, 0, std::numeric_limits<double>::denorm_min());
}
} // namespace derivean::simulation::test::motionReference::layers
