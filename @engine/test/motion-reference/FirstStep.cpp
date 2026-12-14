#include "Compression.hpp"
#include "Evolution.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"

namespace derivean::engine::test::motionReference {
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
            divergence += computeDotProduct(velocity, planes[corner].inward) / (6 * volume * intervalSeconds);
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
