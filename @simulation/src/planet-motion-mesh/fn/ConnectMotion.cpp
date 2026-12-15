#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>

namespace derivean::simulation::motion {
namespace {
using Face = std::array<world::Vector3Double, 3>;
using Owner = std::pair<std::size_t, std::size_t>;

bool ordered(const Face& first, const Face& second) {
    const auto coordinates = [](world::Vector3Double value) {
        return std::tuple{value.coordinateX, value.coordinateY, value.coordinateZ};
    };
    return std::ranges::lexicographical_compare(first, second, std::less{}, coordinates, coordinates);
}

std::size_t representative(std::vector<std::size_t>& parents, std::size_t index) {
    while (parents[index] != index) {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    return index;
}

void connect(std::vector<std::size_t>& parents, std::size_t first, std::size_t second) {
    const auto left = representative(parents, first);
    const auto right = representative(parents, second);
    parents[std::max(left, right)] = std::min(left, right);
}

void matchInterface(MotionMesh& mesh, std::vector<std::size_t>& parents, const world::MaterialFields& fields,
                    Owner first, Owner second, std::span<const world::Vector3Double> resolution) {
    const auto [left, leftFace] = first;
    const auto [right, rightFace] = second;
    const auto& leftCorners = fields.extents[left].cornersMeters;
    const auto& rightCorners = fields.extents[right].cornersMeters;
    CornerIndices matches{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (corner == leftFace) {
            continue;
        }
        const auto iterator = std::ranges::find(rightCorners, leftCorners[corner]);
        const auto opposite = static_cast<std::size_t>(iterator - rightCorners.begin());
        const auto difference = subtractVectors(mesh.velocities[left][corner], mesh.velocities[right][opposite]);
        // A coincident face with distinct traces is a contact problem, including a separating pair.
        for (auto axis : world::coordinateAxes) {
            if (std::abs(difference.*axis) > resolution[left].*axis + resolution[right].*axis) {
                return;
            }
        }
        matches[corner] = opposite;
    }
    mesh.neighbors[left][leftFace] = right;
    mesh.neighbors[right][rightFace] = left;
    connect(mesh.components, left, right);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (corner != leftFace) {
            connect(parents, 4 * left + corner, 4 * right + matches[corner]);
        }
    }
}
} // namespace

world::Vector3Double velocityResolution(const world::MaterialVolume& volume, const CornerVectors& velocities) {
    const auto bounds = volumeBounds(volume);
    const double diameter = computeVectorLength(subtractVectors(bounds.upperMeters, bounds.lowerMeters));
    const double condition = diameter * diameter * diameter / (6 * materialVolumeCubicMeters(volume));
    world::Vector3Double resolution{};
    // Each momentum component is recovered independently. Translation affects the mean, whereas
    // sensitivity to the tetrahedral inverse applies only to differences along the edges.
    for (auto axis : world::coordinateAxes) {
        double maximum = 0;
        double variation = 0;
        for (const auto& velocity : velocities) {
            maximum = std::max(maximum, std::abs(velocity.*axis));
            variation = std::max(variation, std::abs(velocity.*axis - velocities.front().*axis));
        }
        resolution.*axis = std::numeric_limits<double>::epsilon() * (4 * maximum + 32 * variation * condition);
    }
    return resolution;
}

std::expected<MotionMesh, MotionError> connectMotion(const world::MaterialFields& fields) {
    auto velocities = motionVelocities(fields);
    if (!velocities) {
        return std::unexpected(velocities.error());
    }
    const auto count = fields.extents.size();
    MotionMesh mesh;
    mesh.velocities = std::move(*velocities);
    mesh.nodes.resize(count);
    mesh.neighbors.resize(count);
    mesh.components.resize(count);
    std::iota(mesh.components.begin(), mesh.components.end(), std::size_t{0});
    std::vector<std::size_t> parents(count * 4);
    std::iota(parents.begin(), parents.end(), std::size_t{0});
    std::vector<world::Vector3Double> resolution(count);
    // Exact S09i full triangles. An edge, a vertex or proximity in a cell cannot join two owners.
    std::map<Face, Owner, decltype(&ordered)> exposed(&ordered);
    for (std::size_t point = 0; point < count; ++point) {
        const auto& volume = fields.extents[point];
        resolution[point] = velocityResolution(volume, mesh.velocities[point]);
        const auto planes = volumePlanes(volume);
        for (std::size_t face = 0; face < 4; ++face) {
            const Owner owner{point, face};
            const auto [iterator, inserted] = exposed.try_emplace(planes[face].cornersMeters, owner);
            if (!inserted) {
                matchInterface(mesh, parents, fields, iterator->second, owner, resolution);
                exposed.erase(iterator);
            }
        }
    }
    // Canonical owner order fixes the arithmetic and coordinates on every face across restoration.
    for (std::size_t point = 0; point < count; ++point) {
        mesh.components[point] = representative(mesh.components, point);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto root = representative(parents, point * 4 + corner);
            const auto owner = root / 4;
            const auto index = root % 4;
            mesh.nodes[point][corner] = owner == point ? mesh.nodeCount++ : mesh.nodes[owner][index];
            mesh.velocities[point][corner] = mesh.velocities[owner][index];
        }
    }
    return mesh;
}
} // namespace derivean::simulation::motion
