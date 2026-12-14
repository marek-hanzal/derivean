#include "initial-equilibrium-trial/fn/Evaluate.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "isentropic/fn/RecoverIsentrope.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include <cmath>
#include <format>

namespace derivean::simulation::initialEquilibrium {
namespace {
int orientation(const world::MaterialVolume& volume) {
    const auto& [first, second, third, fourth] = volume.cornersMeters;
    return world::orientationSign({first, second}, {first, third}, {first, fourth});
}

std::string location(const motion::MotionError& error) {
    return error.point ? std::format("Initial point {}. {}", *error.point, error.reason) : error.reason;
}

// The same S10 nodal forces and consistent inertia certify every corner, including the free surface.
std::expected<void, std::string> weighTrial(const motion::MotionMesh& mesh, Trial& trial,
                                            const world::MatterView& matter, std::stop_token cancellation,
                                            const motion::GravityBatch& runBatch) {
    auto recovered = hydrostatic::recoverMaterialStates(*matter->fields);
    if (!recovered) {
        const auto& error = recovered.error();
        return std::unexpected(error.point
                                   ? std::format("Initial point {}. {}", *error.point, error.materialError.reason)
                                   : error.materialError.reason);
    }
    auto gravity = motion::evaluateMotionGravity(matter->fields, cancellation, runBatch);
    if (!gravity) {
        return std::unexpected(location(gravity.error()));
    }
    const auto forces = motion::motionForces(mesh, {std::move(*recovered), {}}, *gravity);
    if (!forces) {
        return std::unexpected(location(forces.error()));
    }
    trial.gravityNewtons.resize(3 * mesh.nodeCount);
    trial.forceNewtons.resize(3 * mesh.nodeCount);
    world::CompensatedSum energy;
    accumulate(energy, gravity->mechanics.potentialEnergyJoules);
    for (std::size_t point = 0; point < trial.points.size(); ++point) {
        accumulate(energy, trial.points[point].internalEnergyJoules);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto gravityForce = gravity->cornerForcesNewtons[point][corner];
            const auto pressureForce = forces->pressureNewtons[point][corner];
            const auto node = mesh.nodes[point][corner];
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto coordinate = world::coordinateAxes[axis];
                trial.gravityNewtons[3 * node + axis] += gravityForce.*coordinate;
                trial.forceNewtons[3 * node + axis] += pressureForce.*coordinate + gravityForce.*coordinate;
            }
            const auto acceleration = computeVectorLength(forces->accelerationMetersPerSecondSquared[point][corner]);
            if (!std::isfinite(acceleration)) {
                return std::unexpected(
                    std::format("Invalid acceleration at initial point {} corner {}", point, corner));
            }
            trial.maximumAccelerationMetersPerSecondSquared =
                std::max(trial.maximumAccelerationMetersPerSecondSquared, acceleration);
        }
    }
    trial.totalEnergyJoules = combined(energy);
    if (!std::isfinite(trial.totalEnergyJoules)) {
        return std::unexpected("Invalid initial potential and internal energy sum");
    }
    return {};
}
} // namespace

std::expected<Trial, TrialError> evaluate(const motion::MotionMesh& mesh, const Trial& previous,
                                          std::span<const double> displacementMeters, double fraction,
                                          double specificEntropyJoulesPerKilogramKelvin, double emptyMarginMeters,
                                          std::stop_token cancellation, const motion::GravityBatch& runBatch) {
    const auto inadmissible = [](std::string reason) {
        return std::unexpected(TrialError{std::move(reason), true});
    };
    Trial trial;
    trial.points = previous.points;
    std::vector<world::MaterialVolume> volumes;
    volumes.reserve(trial.points.size());
    const auto origin = mesh.nodes.front().front();
    for (std::size_t point = 0; point < trial.points.size(); ++point) {
        if (cancellation.stop_requested()) {
            return std::unexpected(TrialError{"Initial equilibrium cancelled"});
        }
        auto& current = trial.points[point];
        const auto& nodes = mesh.nodes[point];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
                // Express the whole configuration in the frame of the central vertex. It still feels every force.
                const double change =
                    displacementMeters[3 * nodes[corner] + axis] - displacementMeters[3 * origin + axis];
                current.extent.cornersMeters[corner].*world::coordinateAxes[axis] += fraction * change;
            }
            if (!finitePosition(current.extent.cornersMeters[corner])) {
                return inadmissible(std::format("Initial point {} corner {} is not finite", point, corner));
            }
        }
        const double volume = materialVolumeCubicMeters(current.extent);
        if (!(volume > 0 && std::isfinite(volume)) ||
            orientation(current.extent) != orientation(previous.points[point].extent)) {
            return inadmissible(std::format("Initial point {} inverted or unresolved at {} m³", point, volume));
        }
        const auto state = thermodynamics::recoverIsentrope(
            current.components, volume, specificEntropyJoulesPerKilogramKelvin, previous.pressurePascals[point]);
        if (!state) {
            return inadmissible(std::format("Initial point {} at {} m³. {}", point, volume, state.error().reason));
        }
        current.internalEnergyJoules = state->internalEnergyJoules;
        trial.pressurePascals.push_back(state->pressurePascals);
        trial.bulkModulusPascals.push_back(state->bulkModulusPascals);
        volumes.push_back(current.extent);
    }
    auto layout = motion::motionLayout(volumes);
    if (!layout) {
        return inadmissible(location(layout.error()));
    }
    if (emptyMarginMeters > 0) {
        const world::Vector3Double margin{emptyMarginMeters, emptyMarginMeters, emptyMarginMeters};
        layout->coverage.lowerMeters = subtractVectors(layout->coverage.lowerMeters, margin);
        layout->coverage.upperMeters = addVectors(layout->coverage.upperMeters, margin);
    }
    trial.layout = *layout;
    auto matter = world::makeMatterView(trial.points, 1, trial.layout);
    if (!matter) {
        // Index construction also reports allocation failures. A shorter displacement cannot repair those.
        return std::unexpected(TrialError{std::move(matter.error())});
    }
    if (auto verified = weighTrial(mesh, trial, *matter, cancellation, runBatch); !verified) {
        // Failures of the force evaluation, including worker exceptions, cannot be repaired by moving vertices.
        return std::unexpected(TrialError{std::move(verified.error())});
    }
    return trial;
}
} // namespace derivean::simulation::initialEquilibrium
