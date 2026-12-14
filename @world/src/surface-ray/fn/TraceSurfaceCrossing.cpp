#include "surface-ray/fn/TraceSurfaceCrossing.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstddef>
#include <optional>
#include <utility>

namespace derivean::world {
namespace {
std::optional<Vector3Double> outwardSurfaceNormal(const MaterialVolume& volume, const ExactPosition& position) {
    std::array<ExactPosition, 4> corners;
    for (std::size_t corner = 0; corner < corners.size(); ++corner) {
        corners[corner] = exactPlanePosition(volume.cornersMeters[corner]);
    }
    std::optional<Vector3Double> normal;
    for (std::size_t corner = 0; corner < corners.size(); ++corner) {
        const auto& anchor = corners[(corner + 1) % corners.size()];
        const auto area = faceCrossProduct(faceDifference(corners[(corner + 2) % corners.size()], anchor),
                                           faceDifference(corners[(corner + 3) % corners.size()], anchor));
        if (faceDotProduct(area, faceDifference(position, anchor)) != 0) {
            continue;
        }
        if (normal) {
            return std::nullopt;
        }
        const int inward = faceDotProduct(area, faceDifference(corners[corner], anchor)).sign();
        normal = scaleVector(unitFaceNormal(area), static_cast<double>(-inward));
    }
    return normal;
}
} // namespace

std::expected<SurfaceTraceCrossing, std::string> traceSurfaceCrossing(const MaterialFields& fields,
                                                                      SurfaceCrossing crossing, const RayLimit& limit,
                                                                      Vector3Double origin, Vector3Double direction) {
    const boost::multiprecision::cpp_rational parameter{limit.numerator, limit.denominator};
    auto position = exactPlanePosition(origin);
    const auto travel = exactPlanePosition(direction);
    for (std::size_t axis = 0; axis < position.size(); ++axis) {
        position[axis] += parameter * travel[axis];
    }
    auto sample = sampleExactMaterialField(fields, crossing.point, position);
    if (!sample) {
        return std::unexpected("surface crossing trace: " + sample.error());
    }
    return SurfaceTraceCrossing{crossing, std::move(*sample),
                                outwardSurfaceNormal(fields.extents[crossing.point], position)};
}
} // namespace derivean::world
