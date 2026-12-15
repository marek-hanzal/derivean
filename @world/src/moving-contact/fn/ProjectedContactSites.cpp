#include "matter-contact/fn/ContactPolygon.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include <algorithm>

namespace derivean::world::moving {
std::vector<std::pair<ExactPosition, ExactPosition>> projectedContactSites(const CornerPaths& paths,
                                                                           const ContactInstant& instant) {
    const auto normal = exactPlanePosition(instant.unitNormalFromFirst);
    const auto facing = [&](std::size_t owner, int direction) {
        std::array<ExactPosition, 4> corners;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            corners[corner] = contactGeometry::position(paths[owner * 4 + corner], instant.sampleFraction);
        }
        std::vector<std::pair<ContactTriangle, ExactPosition>> result;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            ContactTriangle face{corners[corner], corners[(corner + 1) % 4], corners[(corner + 2) % 4]};
            auto area = faceCrossProduct(faceDifference(face[1], face[0]), faceDifference(face[2], face[0]));
            const auto height = faceDotProduct(area, faceDifference(corners[(corner + 3) % 4], face[0]));
            const auto scale = faceDotProduct(area, normal);
            // The outward side must face the other owner. A parallel ray contributes no projected area.
            if (scale != 0 && scale.sign() == -direction * height.sign()) {
                for (auto& component : area) {
                    component /= scale;
                }
                result.emplace_back(std::move(face), std::move(area));
            }
        }
        return result;
    };
    // Clip the projection onto each first face, then lift each vertex back to its own second face.
    // The normalized plane covector gives the ray parameter directly, without rounding either site.
    const auto secondFaces = facing(1, -1);
    std::vector<std::pair<ExactPosition, ExactPosition>> result;
    for (const auto& [first, firstPlane] : facing(0, 1)) {
        for (const auto& [second, secondPlane] : secondFaces) {
            ContactPolygon projected;
            for (const auto& point : second) {
                projected.push_back(contactGeometry::advance(
                    point, normal, faceDotProduct(firstPlane, faceDifference(first[0], point))));
            }
            for (const auto& point : intersectContactPolygon(projected, first)) {
                const auto height = faceDotProduct(secondPlane, faceDifference(second[0], point));
                result.emplace_back(point, contactGeometry::advance(point, normal, height));
            }
        }
    }
    std::ranges::sort(result);
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}
} // namespace derivean::world::moving
