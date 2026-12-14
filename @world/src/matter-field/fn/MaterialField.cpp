#include "matter-field/fn/MaterialField.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/SampleAffineMaterialField.hpp"
#include "matter-field/fn/SampleUniformMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <utility>

namespace derivean::world {
bool hasMaterialFieldGradients(const MaterialFields& fields) {
    return !fields.fieldGradientRanges.empty();
}

std::span<const MaterialFieldGradient> pointFieldGradients(const MaterialFields& fields, std::uint32_t point) {
    const auto& ranges = fields.fieldGradientRanges;
    const auto range = std::ranges::lower_bound(ranges, point, {}, &MaterialFieldGradientRange::point);
    if (range == ranges.end() || range->point != point) {
        return {};
    }
    return std::span(fields.fieldGradients).subspan(range->offset, range->count);
}

Vector3Double fieldGradient(std::span<const MaterialFieldGradient> gradients, MaterialFieldQuantity quantity,
                            std::uint32_t component) {
    const auto key = std::pair{quantity, component};
    const auto gradientKey = [](const MaterialFieldGradient& gradient) {
        return std::pair{gradient.quantity, gradient.component};
    };
    const auto gradient = std::ranges::lower_bound(gradients, key, {}, gradientKey);
    return gradient != gradients.end() && gradientKey(*gradient) == key ? gradient->derivativePerMeter
                                                                        : Vector3Double{};
}

std::expected<MaterialFieldSample, std::string> sampleMaterialField(const MaterialFields& fields, std::uint32_t point,
                                                                    Vector3Double positionMeters) {
    if (point >= fields.extents.size() || !finitePosition(positionMeters)) {
        return std::unexpected("material field sample requires a known owner and a finite position");
    }
    const auto gradients = pointFieldGradients(fields, point);
    if (gradients.empty()) {
        if (auto sample = sampleUniformMaterialField(fields, point)) {
            return std::move(*sample);
        }
    }
    const auto geometry = exactMaterialFieldGeometry(fields.extents[point]);
    return sampleAffineMaterialField(fields, point, gradients, geometry, exactMaterialFieldPosition(positionMeters));
}

std::expected<MaterialFieldSample, std::string> sampleExactMaterialField(
    const MaterialFields& fields, std::uint32_t point, const ExactMaterialFieldVector& positionMeters) {
    if (point >= fields.extents.size()) {
        return std::unexpected("material field sample requires a known owner");
    }
    const auto gradients = pointFieldGradients(fields, point);
    if (gradients.empty()) {
        if (auto sample = sampleUniformMaterialField(fields, point)) {
            return std::move(*sample);
        }
    }
    const auto geometry = exactMaterialFieldGeometry(fields.extents[point]);
    return sampleAffineMaterialField(fields, point, gradients, geometry, positionMeters);
}
} // namespace derivean::world
