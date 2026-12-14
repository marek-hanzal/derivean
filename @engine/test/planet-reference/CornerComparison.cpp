#include "CornerComparison.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
std::vector<Vector3Double> accelerations(const world::MatterView& initial) {
    namespace motion = simulation::motion;
    const auto stage = motion::evaluateStage(initial, motion::recoverMotionMaterial, {});
    if (!stage) {
        throw std::runtime_error(stage.error().reason);
    }
    std::vector<Vector3Double> result;
    for (const auto& corners : stage->forces.accelerationMetersPerSecondSquared) {
        result.insert(result.end(), corners.begin(), corners.end());
    }
    return result;
}

std::string describe(Vector3Double value) {
    return std::format("({:.10g},{:.10g},{:.10g})", value.coordinateX, value.coordinateY, value.coordinateZ);
}
} // namespace

void compareCorners(CornerComparison& comparison, const world::MatterView& initial, const world::MatterView& current,
                    double amplitude, std::size_t step) {
    const auto& original = *initial->fields;
    const auto& fields = *current->fields;
    require(fields.extents.size() == original.extents.size() && fields.componentOffsets == original.componentOffsets &&
                fields.components == original.components,
            "paired corner histories require unchanged material identities");
    if (step == 1) {
        (amplitude == 0 ? comparison.originalAccelerations : comparison.mixedAccelerations) = accelerations(initial);
    }
    std::vector<Vector3Double> shifts;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            shifts.push_back(subtractVectors(fields.extents[point].cornersMeters[corner],
                                             original.extents[point].cornersMeters[corner]));
        }
    }
    if (amplitude == 0) {
        comparison.unmixed.push_back(std::move(shifts));
        return;
    }
    const auto& zero = comparison.unmixed.at(step - 1);
    require(zero.size() == shifts.size(), "incompatible paired histories");
    std::size_t largestZero{}, largestMixed{}, largestChange{};
    const auto change = [&](std::size_t index) {
        return computeVectorLength(subtractVectors(shifts[index], zero[index]));
    };
    for (std::size_t index = 0; index < shifts.size(); ++index) {
        if (computeVectorLength(zero[index]) > computeVectorLength(zero[largestZero])) {
            largestZero = index;
        }
        if (computeVectorLength(shifts[index]) > computeVectorLength(shifts[largestMixed])) {
            largestMixed = index;
        }
        if (change(index) > change(largestChange)) {
            largestChange = index;
        }
    }
    const auto report = [&](std::string_view selection, std::size_t index) {
        const auto start = original.extents[index / 4].cornersMeters[index % 4];
        const auto normal = normalizeVector(start);
        const auto unmixed = comparison.originalAccelerations.at(index);
        const auto extra = subtractVectors(comparison.mixedAccelerations.at(index), unmixed);
        std::println(
            "paired-corner step={} selected={} owner={} corner={} initial-m={} unmixed-m={} mixed-m={} "
            "unmixed-norm-m={:.12g} mixed-norm-m={:.12g} difference-m={:.12g} "
            "unmixed-radial-m={:.12g} unmixed-tangent-m={:.12g} initial-unmixed-m/s^2={} initial-change-m/s^2={}",
            step, selection, index / 4, index % 4, describe(start), describe(zero[index]), describe(shifts[index]),
            computeVectorLength(zero[index]), computeVectorLength(shifts[index]), change(index),
            computeDotProduct(zero[index], normal), computeVectorLength(projectOntoTangentPlane(zero[index], normal)),
            describe(unmixed), describe(extra));
    };
    report("zero", largestZero);
    report("mixed", largestMixed);
    report("difference", largestChange);
}
} // namespace derivean::engine::test::planetReference
