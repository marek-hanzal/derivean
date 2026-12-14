#include "material-bisection/fn/BisectMaterialVolume.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
namespace {
bool interiorOnSegment(const ExactMaterialFieldVector& first, const ExactMaterialFieldVector& second,
                       const ExactMaterialFieldVector& position) {
    auto largestAxis = std::size_t{0};
    for (std::size_t axis = 1; axis < position.size(); ++axis) {
        if (abs(second[axis] - first[axis]) > abs(second[largestAxis] - first[largestAxis])) {
            largestAxis = axis;
        }
    }
    const ExactMaterialFieldNumber length = second[largestAxis] - first[largestAxis];
    const ExactMaterialFieldNumber offset = position[largestAxis] - first[largestAxis];
    if (offset == 0 || offset.sign() != length.sign() || abs(offset) >= abs(length)) {
        return false;
    }
    for (std::size_t axis = 0; axis < position.size(); ++axis) {
        if ((position[axis] - first[axis]) * length != (second[axis] - first[axis]) * offset) {
            return false;
        }
    }
    return true;
}

bool changesMaterialField(std::span<const MaterialFieldGradient> gradients,
                          const ExactMaterialFieldVector& displacement) {
    return std::ranges::any_of(gradients, [&](const auto& gradient) {
        const auto derivative = exactMaterialFieldPosition(gradient.derivativePerMeter);
        ExactMaterialFieldNumber difference = 0;
        for (std::size_t axis = 0; axis < displacement.size(); ++axis) {
            difference += derivative[axis] * displacement[axis];
        }
        return difference != 0;
    });
}
} // namespace

std::expected<std::array<MaterialVolume, 2>, std::string> bisectMaterialVolume(
    const MaterialVolume& parent, std::span<const MaterialFieldGradient> gradients) {
    std::array<ExactMaterialFieldVector, 4> corners;
    for (std::size_t corner = 0; corner < corners.size(); ++corner) {
        corners[corner] = exactMaterialFieldPosition(parent.cornersMeters[corner]);
    }
    ExactMaterialFieldNumber longestSquared = 0;
    bool selectedChangesField = false;
    std::array<MaterialVolume, 2> children{};
    for (std::size_t first = 0; first < corners.size(); ++first) {
        for (std::size_t second = first + 1; second < corners.size(); ++second) {
            ExactMaterialFieldNumber lengthSquared = 0;
            ExactMaterialFieldVector displacement;
            for (std::size_t axis = 0; axis < displacement.size(); ++axis) {
                displacement[axis] = corners[second][axis] - corners[first][axis];
                lengthSquared += displacement[axis] * displacement[axis];
            }
            const bool changesField = changesMaterialField(gradients, displacement);
            if ((selectedChangesField && !changesField) ||
                (selectedChangesField == changesField && lengthSquared <= longestSquared)) {
                continue;
            }
            ExactMaterialFieldVector midpoint;
            for (std::size_t axis = 0; axis < midpoint.size(); ++axis) {
                midpoint[axis] = (corners[first][axis] + corners[second][axis]) / 2;
            }
            const Vector3Double position{roundRationalToBinary64(midpoint[0]), roundRationalToBinary64(midpoint[1]),
                                         roundRationalToBinary64(midpoint[2])};
            if (!interiorOnSegment(corners[first], corners[second], exactMaterialFieldPosition(position))) {
                continue;
            }
            longestSquared = lengthSquared;
            selectedChangesField = changesField;
            children = {parent, parent};
            children[0].cornersMeters[second] = position;
            children[1].cornersMeters[first] = position;
        }
    }
    if (longestSquared == 0) {
        return std::unexpected("no edge has a representable interior midpoint on the original support");
    }
    return children;
}
} // namespace derivean::world
