#include "planet-motion-force/fn/SolveInertia.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;

void applyMass(std::span<const CornerIndices> nodes, std::span<const double> massesKilograms,
               std::span<const Vector3Double> acceleration, std::span<Vector3Double> result) {
    std::ranges::fill(result, Vector3Double{});
    for (std::size_t point = 0; point < nodes.size(); ++point) {
        const auto& indices = nodes[point];
        const double factor = massesKilograms[point] / 20;
        const auto sum = addVectors(addVectors(acceleration[indices[0]], acceleration[indices[1]]),
                                    addVectors(acceleration[indices[2]], acceleration[indices[3]]));
        for (const auto index : indices) {
            result[index] = addVectors(result[index], scaleVector(addVectors(sum, acceleration[index]), factor));
        }
    }
}
} // namespace

std::expected<std::vector<CornerVectors>, MotionError> solveInertia(const MotionMesh& mesh,
                                                                    std::span<const double> massesKilograms,
                                                                    std::span<const CornerVectors> forcesNewtons) {
    const auto count = mesh.nodeCount;
    std::vector<Vector3Double> loads(count);
    std::vector<double> rowMass(count);
    std::vector<double> scales(count);
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto node = mesh.nodes[point][corner];
            const auto force = forcesNewtons[point][corner];
            loads[node] = addVectors(loads[node], force);
            scales[node] += computeVectorLength(force);
            rowMass[node] += massesKilograms[point] / 4;
        }
    }
    // M = sum m(I+11ᵀ)/20. The row-normalized spectrum is in [1/5,1].
    // The two-step polynomial contracts each mode by at least the bound in docs/motion-law.md.
    constexpr double ratio = 0.38196601125010515; // (sqrt(5)-1)/(sqrt(5)+1)
    constexpr double weight = (1 + ratio) * (1 + ratio);
    std::vector<Vector3Double> acceleration(count);
    std::vector<Vector3Double> change(count);
    std::vector<Vector3Double> applied(count);
    for (unsigned iteration = 0; iteration < 48; ++iteration) {
        applyMass(mesh.nodes, massesKilograms, acceleration, applied);
        for (std::size_t node = 0; node < count; ++node) {
            const auto residual = subtractVectors(loads[node], applied[node]);
            change[node] =
                addVectors(scaleVector(change[node], ratio * ratio), scaleVector(residual, weight / rowMass[node]));
            acceleration[node] = addVectors(acceleration[node], change[node]);
        }
    }
    applyMass(mesh.nodes, massesKilograms, acceleration, applied);
    std::vector<CornerVectors> result(mesh.nodes.size());
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto node = mesh.nodes[point][corner];
            const double speedChange = computeVectorLength(acceleration[node]);
            // Include cancellation against adjacent rows when the node itself has zero load.
            double maximum = speedChange;
            for (const auto neighbor : mesh.nodes[point]) {
                maximum = std::max(maximum, computeVectorLength(acceleration[neighbor]));
            }
            scales[node] += maximum * massesKilograms[point] / 4;
            result[point][corner] = acceleration[node];
        }
    }
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        for (const auto node : mesh.nodes[point]) {
            const double residual = computeVectorLength(subtractVectors(loads[node], applied[node]));
            if (!finitePosition(acceleration[node]) || !std::isfinite(scales[node]) ||
                !(residual <= 512 * std::numeric_limits<double>::epsilon() * scales[node])) {
                return std::unexpected(MotionError{"motion mass solve did not converge", point});
            }
        }
    }
    return result;
}
} // namespace derivean::simulation::motion
