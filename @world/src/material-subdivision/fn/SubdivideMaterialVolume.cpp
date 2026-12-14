#include "material-subdivision/fn/SubdivideMaterialVolume.hpp"
#include "material-bisection/fn/BisectMaterialVolume.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-subdivision/schema/MaterialSubdivision.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::world {
std::expected<MaterialSubdivision, std::string> subdivideMaterialVolume(
    const MaterialVolume& parent, const ExactMaterialFieldVector& inverseSquaredResolution) {
    if (const auto edgeSplit = bisectMaterialVolume(parent, inverseSquaredResolution)) {
        return MaterialSubdivision{{(*edgeSplit)[0], (*edgeSplit)[1]}, edgeSplit->size()};
    }

    const auto centroid = exactMaterialFieldGeometry(parent).centroidMeters;
    const Vector3Double position{roundRationalToBinary64(centroid[0]), roundRationalToBinary64(centroid[1]),
                                 roundRationalToBinary64(centroid[2])};
    const auto& corners = parent.cornersMeters;
    MaterialSubdivision result;
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        const auto anchor = corners[(opposite + 1) % corners.size()];
        const DirectedSegment first{anchor, corners[(opposite + 2) % corners.size()]};
        const DirectedSegment second{anchor, corners[(opposite + 3) % corners.size()]};
        const auto side = orientationSign(first, second, {anchor, position});
        if (side == 0 || side != orientationSign(first, second, {anchor, corners[opposite]})) {
            return std::unexpected(
                "no edge midpoint or rounded centroid gives a resolvable split on the original support");
        }
        // Cone each intact face to the same strictly interior vertex.
        result.extents[opposite] = parent;
        result.extents[opposite].cornersMeters[opposite] = position;
    }
    result.count = corners.size();
    return result;
}
} // namespace derivean::world
