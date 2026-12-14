#include "initial-equilibrium/fn/Relax.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "initial-equilibrium-tangent/fn/Tangent.hpp"
#include "initial-equilibrium-trial/fn/Evaluate.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>

namespace derivean::simulation::initialEquilibrium {
namespace {
// A displaced face can be obtuse. Test the orthogonal projection and all three closed edges.
double nearestMeters(const world::BoundaryPlane& face) {
    const auto normal = normalizeVector(face.inward);
    const double height = computeDotProduct(normal, face.cornersMeters.front());
    double distance = std::numeric_limits<double>::infinity();
    bool positive = false;
    bool negative = false;
    for (std::size_t edge = 0; edge < 3; ++edge) {
        const auto start = face.cornersMeters[edge];
        const auto end = face.cornersMeters[(edge + 1) % 3];
        const auto direction = subtractVectors(end, start);
        const auto orientation = computeDotProduct(normal, computeCrossProduct(start, end));
        positive = positive || orientation > 0;
        negative = negative || orientation < 0;
        const double fraction =
            std::clamp(-computeDotProduct(start, direction) / computeVectorLengthSquared(direction), 0., 1.);
        distance = std::min(distance, computeVectorLength(addVectors(start, scaleVector(direction, fraction))));
    }
    return positive && negative ? distance : std::abs(height);
}

std::expected<void, std::string> finish(Solution& solution, const motion::MotionMesh& mesh, Trial trial) {
    auto& geometry = solution.geometry;
    geometry.minimumSurfaceRadiusMeters = std::numeric_limits<double>::infinity();
    geometry.maximumSurfaceRadiusMeters = 0;
    const auto count = solution.radial.shells.size();
    std::vector<world::CompensatedSum> volumes(count), energies(count);
    for (std::size_t point = 0; point < trial.points.size(); ++point) {
        const auto& current = trial.points[point];
        if (current.components != geometry.points[point].components) {
            return std::unexpected(std::format("Component kilograms changed at initial point {}", point));
        }
        const auto layer = geometry.layerByPoint[point];
        accumulate(volumes[layer], materialVolumeCubicMeters(current.extent));
        accumulate(energies[layer], current.internalEnergyJoules);
        for (std::size_t face = 0; face < 4; ++face) {
            if (mesh.neighbors[point][face]) {
                continue;
            }
            const auto plane = volumePlanes(current.extent)[face];
            geometry.minimumSurfaceRadiusMeters = std::min(geometry.minimumSurfaceRadiusMeters, nearestMeters(plane));
            for (const auto corner : plane.cornersMeters) {
                geometry.maximumSurfaceRadiusMeters =
                    std::max(geometry.maximumSurfaceRadiusMeters, computeVectorLength(corner));
            }
        }
    }
    if (!(geometry.minimumSurfaceRadiusMeters > 0 &&
          geometry.minimumSurfaceRadiusMeters <= geometry.maximumSurfaceRadiusMeters)) {
        return std::unexpected("Unresolved equilibrium surface");
    }
    solution.occupied.reserve(count);
    for (std::size_t layer = 0; layer < count; ++layer) {
        solution.occupied.push_back({combined(volumes[layer]), combined(energies[layer])});
    }
    geometry.points = std::move(trial.points);
    geometry.layout = trial.layout;
    solution.pressurePascalsByPoint = std::move(trial.pressurePascals);
    return {};
}

std::expected<Trial, std::string> search(const motion::MotionMesh& mesh, const Trial& current,
                                         std::span<const double> displacementMeters,
                                         double specificEntropyJoulesPerKilogramKelvin, double emptyMarginMeters,
                                         std::stop_token cancellation, const motion::GravityBatch& runBatch) {
    const double work =
        std::inner_product(displacementMeters.begin(), displacementMeters.end(), current.forceNewtons.begin(), 0.);
    if (!(work > 0 && std::isfinite(work))) {
        return std::unexpected(std::format("No resolved initial descent, predicted work {} J", work));
    }
    std::string reason;
    double fraction = 1;
    for (unsigned attempt = 0; attempt < 24; ++attempt, fraction *= .5) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Initial equilibrium cancelled");
        }
        auto trial = evaluate(mesh, current, displacementMeters, fraction, specificEntropyJoulesPerKilogramKelvin,
                              emptyMarginMeters, cancellation, runBatch);
        if (!trial) {
            if (!trial.error().canShorten) {
                return std::unexpected(std::move(trial.error().reason));
            }
            reason = std::move(trial.error().reason);
            continue;
        }
        const double change = trial->totalEnergyJoules - current.totalEnergyJoules;
        const double resolution = 64 * std::numeric_limits<double>::epsilon() * std::abs(current.totalEnergyJoules);
        // Prefer a resolved energy decrease. Near roundoff, require a decrease of the actual maximum acceleration.
        if (change <= -1.e-4 * fraction * work ||
            (std::abs(change) <= resolution &&
             trial->maximumAccelerationMetersPerSecondSquared < current.maximumAccelerationMetersPerSecondSquared)) {
            return std::move(*trial);
        }
        reason = std::format("Energy change {} J, predicted work {} J, peak acceleration {} m/s²", change,
                             fraction * work, trial->maximumAccelerationMetersPerSecondSquared);
    }
    return std::unexpected("Initial equilibrium line search exhausted. " + reason);
}
} // namespace

std::expected<void, std::string> relax(Solution& solution, double specificEntropyJoulesPerKilogramKelvin,
                                       double emptyMarginMeters, double relativeTolerance, std::stop_token cancellation,
                                       const motion::GravityBatch& runBatch) {
    const auto fields = world::assembleMaterialFields(solution.geometry.points, 1);
    if (!fields) {
        return std::unexpected(fields.error());
    }
    const auto mesh = motion::connectMotion(**fields);
    if (!mesh) {
        return std::unexpected(mesh.error().reason);
    }
    Trial initial;
    initial.points = solution.geometry.points;
    initial.pressurePascals = solution.pressurePascalsByPoint;
    const std::vector<double> zero(3 * mesh->nodeCount);
    auto current = evaluate(*mesh, initial, zero, 0, specificEntropyJoulesPerKilogramKelvin, emptyMarginMeters,
                            cancellation, runBatch);
    if (!current) {
        return std::unexpected(std::move(current.error().reason));
    }
    auto tangent = initializeTangent(*mesh, *current);
    if (!tangent) {
        return std::unexpected(std::move(tangent.error()));
    }
    const double radius = solution.radial.radiusMeters;
    const double accelerationScale = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                     solution.radial.massKilograms / (radius * radius);
    const double target = std::sqrt(relativeTolerance) * accelerationScale;
    while (current->maximumAccelerationMetersPerSecondSquared > target) {
        if (solution.relaxationIterations >= 128) {
            return std::unexpected(std::format("Initial equilibrium peak {} m/s² exceeds {} m/s² after {} iterations",
                                               current->maximumAccelerationMetersPerSecondSquared, target,
                                               solution.relaxationIterations));
        }
        auto direction = descentMeters(*mesh, *current, *tangent, cancellation);
        if (!direction) {
            return std::unexpected(std::move(direction.error()));
        }
        auto next = search(*mesh, *current, *direction, specificEntropyJoulesPerKilogramKelvin, emptyMarginMeters,
                           cancellation, runBatch);
        if (!next) {
            return std::unexpected(std::format("Equilibrium iteration {} at {} m/s². {}", solution.relaxationIterations,
                                               current->maximumAccelerationMetersPerSecondSquared, next.error()));
        }
        if (auto updated = updateTangent(*mesh, *current, *next, *tangent); !updated) {
            return updated;
        }
        ++solution.relaxationIterations;
        *current = std::move(*next);
    }
    return finish(solution, *mesh, std::move(*current));
}
} // namespace derivean::simulation::initialEquilibrium
