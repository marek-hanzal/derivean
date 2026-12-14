#include "initial-equilibrium-tangent/fn/Tangent.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic/fn/ShellMechanics.hpp"
#include "initial-equilibrium-linear/fn/Direction.hpp"
#include "initial-equilibrium-tangent/constant/MaximumTangentNodeCount.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>
#include <numeric>

namespace derivean::simulation::initialEquilibrium {
namespace {
// For a fixed-entropy element with shape gradients b and bulk modulus K,
// d²Uᵢⱼ = V[(K-p)bᵢ bⱼᵀ + p bⱼ bᵢᵀ]. The second term accounts for moving faces.
void addPressureTangent(const motion::MotionMesh& mesh, const Trial& trial, std::span<double> upper) {
    const auto size = 3 * mesh.nodeCount;
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        const auto& extent = trial.points[point].extent;
        const auto volume = materialVolumeCubicMeters(extent);
        const auto planes = volumePlanes(extent);
        const double pressure = trial.pressurePascals[point];
        const double compression = trial.bulkModulusPascals[point] - pressure;
        const auto& nodes = mesh.nodes[point];
        for (std::size_t first = 0; first < 4; ++first) {
            const auto left = scaleVector(planes[first].inward, 1 / (6 * volume));
            for (std::size_t second = 0; second < 4; ++second) {
                if (nodes[second] < nodes[first]) {
                    continue;
                }
                const auto right = scaleVector(planes[second].inward, 1 / (6 * volume));
                for (std::size_t row = 0; row < 3; ++row) {
                    const auto vertical = world::coordinateAxes[row];
                    for (std::size_t column = 0; column < 3; ++column) {
                        const auto horizontal = world::coordinateAxes[column];
                        const auto offset = (3 * nodes[first] + row) * size + 3 * nodes[second] + column;
                        upper[offset] += volume * (compression * (left.*vertical) * (right.*horizontal) +
                                                   pressure * (right.*vertical) * (left.*horizontal));
                    }
                }
            }
        }
    }
}
} // namespace

std::expected<Tangent, std::string> initializeTangent(const motion::MotionMesh& mesh, const Trial& trial) {
    if (mesh.nodeCount == 0 || mesh.nodeCount > maximumTangentNodeCount) {
        return std::unexpected("Unrepresentable initial equilibrium tangent");
    }
    const auto size = 3 * mesh.nodeCount;
    Tangent result;
    result.gravityNewtonsPerMeter.resize(size * size);
    result.diagonalNewtonsPerMeter.resize(size);
    // Initial search scale from the uniform sphere at the densest occupied state's density.
    // Only the iteration matrix uses this estimate. Each residual uses S10 mutual and self gravity.
    double density = 0;
    for (const auto& point : trial.points) {
        density = std::max(density,
                           world::componentMassKilograms(point.components) / materialVolumeCubicMeters(point.extent));
    }
    const double frequencySquared = hydrostatic::sphereVolumeFactor *
                                    gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                    density;
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        const double scale = world::componentMassKilograms(trial.points[point].components) * frequencySquared;
        const auto& nodes = mesh.nodes[point];
        for (const auto first : nodes) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto row = 3 * first + axis;
                result.diagonalNewtonsPerMeter[row] += scale / 4;
                for (const auto second : nodes) {
                    result.gravityNewtonsPerMeter[row * size + 3 * second + axis] +=
                        first == second ? scale / 10 : scale / 20;
                }
            }
        }
    }
    return result;
}

std::expected<std::vector<double>, std::string> descentMeters(const motion::MotionMesh& mesh, const Trial& trial,
                                                              const Tangent& tangent, std::stop_token cancellation) {
    auto upper = tangent.gravityNewtonsPerMeter;
    addPressureTangent(mesh, trial, upper);
    return directionMeters(upper, trial.forceNewtons, tangent.diagonalNewtonsPerMeter, cancellation);
}

std::expected<void, std::string> updateTangent(const motion::MotionMesh& mesh, const Trial& before, const Trial& after,
                                               Tangent& tangent) {
    const auto size = 3 * mesh.nodeCount;
    std::vector<double> change(size);
    for (std::size_t point = 0; point < mesh.nodes.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto difference = subtractVectors(after.points[point].extent.cornersMeters[corner],
                                                    before.points[point].extent.cornersMeters[corner]);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                change[3 * mesh.nodes[point][corner] + axis] = difference.*world::coordinateAxes[axis];
            }
        }
    }
    const double square = std::inner_product(change.begin(), change.end(), change.begin(), 0.);
    if (!(square > 0 && std::isfinite(square))) {
        return std::unexpected("Unresolved equilibrium displacement");
    }
    auto& matrix = tangent.gravityNewtonsPerMeter;
    std::vector<double> error(size);
    for (std::size_t row = 0; row < size; ++row) {
        const double product = std::inner_product(change.begin(), change.end(), matrix.data() + row * size, 0.);
        error[row] = before.gravityNewtons[row] - after.gravityNewtons[row] - product;
    }
    // Symmetric least-change secant update of gravity only. Dennis & Schnabel (1979), Eq. 4.3.
    const double projection = std::inner_product(error.begin(), error.end(), change.begin(), 0.) / square;
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t column = row; column < size; ++column) {
            const double difference = (error[row] * change[column] + change[row] * error[column] -
                                       projection * change[row] * change[column]) /
                                      square;
            matrix[row * size + column] += difference;
            matrix[column * size + row] = matrix[row * size + column];
        }
    }
    return {};
}
} // namespace derivean::simulation::initialEquilibrium
