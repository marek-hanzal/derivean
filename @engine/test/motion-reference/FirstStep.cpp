#include "Compression.hpp"
#include "Evolution.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"

namespace derivean::engine::test::motionReference {
namespace {
// An initially stationary one-kick trial samples the initial gravity load.
// W_g(t) is proportional to t², while differences of stored potential energies
// in the same binary exponent range are multiples of one spacing.
void checkWorkResolution(const Prediction& prediction, const simulation::motion::MotionReport& accepted) {
    namespace motion = simulation::motion;
    const double magnitude = std::abs(prediction.potentialJoules);
    const double spacing = std::nextafter(magnitude, std::numeric_limits<double>::infinity()) - magnitude;
    world::CompensatedSum total{}, absolute{};
    for (const auto& entry : accepted.work) {
        accumulate(total, entry.gravityWorkJoules);
        accumulate(absolute, std::abs(entry.gravityWorkJoules));
    }
    for (const double seconds : {intervalSeconds, intervalSeconds / 2}) {
        const double ratio = seconds / accepted.elapsedSeconds;
        const double minimum = std::abs(std::remainder(combined(total) * ratio * ratio, spacing));
        const double exchange = combined(absolute) * ratio * ratio;
        const double allowance = motion::MotionLimits{}.maximumRelativeError * exchange;
        std::println("rest-work seconds={} spacing-J={:.13g} minimum-residual-J={:.13g} allowance-J={:.13g}", seconds,
                     spacing, minimum, allowance);
        if (minimum <= allowance + 128 * std::numeric_limits<double>::epsilon() * exchange) {
            continue;
        }
        const auto& initial = prediction.initial;
        const auto trial = motion::advanceMotion(initial, initial->fields->revision + 1, seconds,
                                                 motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
        require(!trial && trial.error().elapsedSeconds == seconds &&
                    trial.error().reason.contains("potential energy plus gravity work"),
                "unresolvable rest work did not fail at the gravity balance");
        std::println("rest-work rejected seconds={} reason={}", seconds, trial.error().reason);
    }
}
} // namespace

void describeFirstStep(const Prediction& prediction, const MotionResult& result) {
    const auto& fields = *prediction.initial->fields;
    const auto& current = *result.matter->fields;
    const auto reading = world::readPosition(prediction.initial, innerPositionMeters);
    require(reading && reading->material.has_value(), "central probe outside initial volume");
    const auto velocities = simulation::motion::motionVelocities(current);
    if (!velocities) {
        throw std::runtime_error(velocities.error().reason);
    }
    require(result.report.substeps == 1, "initial acceleration requires one kick from rest");
    if (prediction.mixingAmplitude == 0 && fields.extents.size() == 200) {
        checkWorkResolution(prediction, result.report);
    }
    const auto innerCount = fields.extents.size() / (3 * shellCount - 2);
    double maximumSpeed = 0;
    double minimumDivergence = std::numeric_limits<double>::infinity();
    std::size_t fastest{}, vertex{}, compressed{};
    for (std::size_t point = 0; point < current.extents.size(); ++point) {
        const auto& initial = fields.extents[point];
        const auto planes = volumePlanes(initial);
        const auto volume = materialVolumeCubicMeters(initial);
        double divergence = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto velocity = (*velocities)[point][corner];
            const double speed = computeVectorLength(velocity);
            if (speed > maximumSpeed) {
                maximumSpeed = speed;
                fastest = point;
                vertex = corner;
            }
            divergence +=
                computeDotProduct(velocity, planes[corner].inward) / (6 * volume * result.report.elapsedSeconds);
        }
        if (point < innerCount && divergence < minimumDivergence) {
            minimumDivergence = divergence;
            compressed = point;
        }
        if (point == reading->material->point) {
            std::println("inner owner={} V''/V-s^-2={:.12g} ratio={:.12g} pressure-Pa={:.12g}", point, divergence,
                         materialVolumeCubicMeters(current.extents[point]) / volume,
                         result.material[point].pressurePascals);
            compare(divergence, prediction.innerDivergence, "central acceleration divergence s^-2", 1.e-8);
        }
    }
    std::println("inner-min-s^-2={:.12g} owner={} fastest-m/s={:.12g} owner={} corner={} initial-m={}",
                 minimumDivergence, compressed, maximumSpeed, fastest, vertex,
                 coordinates(fields.extents[fastest].cornersMeters[vertex]));
}
} // namespace derivean::engine::test::motionReference
