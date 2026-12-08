#include "world/fn/BuildOrbitalGlobeBounds.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <glm/common.hpp>

#include <algorithm>

namespace derivean::render::world {

namespace {

glm::vec3 toFloatDirection(const derivean::simulation::math::Vector3Double& direction) {
    return {direction.coordinateX, direction.coordinateY, direction.coordinateZ};
}

std::uint32_t appendOrbitalGlobeBoundsNode(
    const derivean::simulation::sphere::VoronoiSphereGrid& grid,
    std::uint32_t hierarchyNodeIndex,
    std::vector<OrbitalGlobeBoundsNode>& bounds
) {
    const auto index = static_cast<std::uint32_t>(bounds.size());
    bounds.emplace_back();
    auto result = OrbitalGlobeBoundsNode{};
    const auto& hierarchy = grid.hierarchyNodes[hierarchyNodeIndex];
    if (hierarchy.isLeafNode) {
        const auto& triangle = grid.triangles[hierarchy.leafTriangleIndex];
        const auto& first = grid.cellDirections[triangle.vertexIndices[0]];
        const auto& second = grid.cellDirections[triangle.vertexIndices[1]];
        const auto& third = grid.cellDirections[triangle.vertexIndices[2]];
        const glm::vec3 firstDirection = toFloatDirection(first);
        const glm::vec3 secondDirection = toFloatDirection(second);
        const glm::vec3 thirdDirection = toFloatDirection(third);
        const auto minimum = glm::min(firstDirection, glm::min(secondDirection, thirdDirection));
        const auto maximum = glm::max(firstDirection, glm::max(secondDirection, thirdDirection));
        // A convex blend's length is at least its projection onto the first unit direction.
        // This bounds every normalized subdivision vertex independently of subdivision level.
        using derivean::simulation::math::computeDotProduct;
        const double minimumLength = std::min(computeDotProduct(first, second), computeDotProduct(first, third));
        constexpr float directionRoundoff = 2.0e-6f;
        if (minimumLength > 0.0) {
            const float length = static_cast<float>(minimumLength);
            result.minimumDirection = glm::min(minimum, minimum / length) - directionRoundoff;
            result.maximumDirection = glm::max(maximum, maximum / length) + directionRoundoff;
        } else {
            result.minimumDirection = glm::vec3{-1.0f - directionRoundoff};
            result.maximumDirection = glm::vec3{1.0f + directionRoundoff};
        }
        // The base spherical triangles precede the extra flat-map polar vertices in the upload.
        result.firstTriangleVertex = hierarchy.leafTriangleIndex * 3U;
    } else {
        const auto firstChild = appendOrbitalGlobeBoundsNode(grid, hierarchy.childNodeIndices[0], bounds);
        result.minimumDirection = bounds[firstChild].minimumDirection;
        result.maximumDirection = bounds[firstChild].maximumDirection;
        for (std::size_t child = 1U; child < hierarchy.childNodeIndices.size(); ++child) {
            const auto childIndex = appendOrbitalGlobeBoundsNode(grid, hierarchy.childNodeIndices[child], bounds);
            result.minimumDirection = glm::min(result.minimumDirection, bounds[childIndex].minimumDirection);
            result.maximumDirection = glm::max(result.maximumDirection, bounds[childIndex].maximumDirection);
        }
    }
    // Preorder lets the shader skip a missed subtree with no traversal stack.
    result.subtreeEnd = static_cast<std::uint32_t>(bounds.size());
    bounds[index] = result;
    return index;
}

} // namespace

std::vector<OrbitalGlobeBoundsNode> buildOrbitalGlobeBounds(
    const derivean::simulation::sphere::VoronoiSphereGrid& grid
) {
    std::vector<OrbitalGlobeBoundsNode> bounds;
    bounds.reserve(grid.hierarchyNodes.size());
    for (const auto root : grid.rootHierarchyNodeIndices) {
        appendOrbitalGlobeBoundsNode(grid, root, bounds);
    }
    return bounds;
}

} // namespace derivean::render::world
