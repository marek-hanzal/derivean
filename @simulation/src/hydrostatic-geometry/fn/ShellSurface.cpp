#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <tuple>

namespace derivean::simulation::hydrostatic {
namespace {
world::Vector3Double cycle(world::Vector3Double direction) {
    return {direction.coordinateZ, direction.coordinateX, direction.coordinateY};
}

// Eight octant faces and four across each coordinate plane. The unscaled edges have length two.
std::vector<ShellFace> icosahedron() {
    std::vector<ShellFace> faces;
    faces.reserve(20);
    const double shorter = 1 / std::sqrt(1 + std::numbers::phi * std::numbers::phi);
    const double longer = shorter * std::numbers::phi;
    for (double signX : {-1., 1.}) {
        for (double signZ : {-1., 1.}) {
            const world::Vector3Double across{signX * longer, 0, signZ * shorter};
            for (double signY : {-1., 1.}) {
                faces.push_back({{{0, signY * shorter, signZ * longer}, across, {signX * shorter, signY * longer, 0}}});
            }
            ShellFace face{{{0, shorter, signZ * longer}, {0, -shorter, signZ * longer}, across}};
            for (unsigned plane = 0; plane < 3; ++plane) {
                faces.push_back(face);
                for (auto& vertex : face) {
                    vertex = cycle(vertex);
                }
            }
        }
    }
    return faces;
}

auto lineKey(world::Vector3Double direction) {
    // Antipodal faces use the same diagonals. A face never contains both ends of a diameter.
    const auto [first, second, third] = direction;
    return std::max(std::tuple{first, second, third}, std::tuple{-first, -second, -third});
}
} // namespace

std::vector<ShellFace> unitShellSurface(unsigned surfaceRefinements) {
    auto faces = icosahedron();
    for (unsigned refinement = 0; refinement < surfaceRefinements; ++refinement) {
        std::vector<ShellFace> refined;
        refined.reserve(4 * faces.size());
        for (const auto& face : faces) {
            ShellFace midpoints;
            for (std::size_t edge = 0; edge < 3; ++edge) {
                midpoints[edge] = normalizeVector(addVectors(face[edge], face[(edge + 1) % 3]));
            }
            for (std::size_t corner = 0; corner < 3; ++corner) {
                refined.push_back({face[corner], midpoints[corner], midpoints[(corner + 2) % 3]});
            }
            refined.push_back(midpoints);
        }
        faces = std::move(refined);
    }
    for (auto& face : faces) {
        std::ranges::sort(face, {}, lineKey);
    }
    return faces;
}
} // namespace derivean::simulation::hydrostatic
