#include "planet-motion-force/fn/MotionForces.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-force/fn/SolveInertia.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;

Vector3Double mean(const CornerVectors& values) {
    return scaleVector(addVectors(addVectors(values[0], values[1]), addVectors(values[2], values[3])), 0.25);
}

// Dobrev, Kolev & Rieben (2012), Eqs. 3.6, 3.14–17. The face integral of a linear shape is area / 3.
// Opposite S01 normals and the common pressure cancel at every shared degree of freedom.
CornerVectors pressureLoads(const MotionMesh& mesh, const MotionMaterial& material, std::size_t point,
                            const world::MaterialVolume& volume) {
    CornerVectors forces{};
    const auto planes = volumePlanes(volume);
    const auto pressure = material.states[point].pressurePascals;
    for (std::size_t face = 0; face < 4; ++face) {
        const auto neighbor = mesh.neighbors[point][face];
        const double interiorMinusTrace =
            neighbor ? 0.5 * (pressure - material.states[*neighbor].pressurePascals) : pressure;
        const auto contribution = scaleVector(planes[face].inward, -interiorMinusTrace / 6);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner != face) {
                forces[corner] = addVectors(forces[corner], contribution);
            }
        }
    }
    return forces;
}
} // namespace

std::expected<MotionForces, MotionError> motionForces(const MotionMesh& mesh, const MotionMaterial& material,
                                                      const MotionGravity& gravity) {
    const auto& field = *gravity.mechanics.field;
    const auto& volumes = field.fields->extents;
    const auto count = volumes.size();
    std::vector<CornerVectors> loads(count);
    MotionForces result;
    result.pressureNewtons.resize(count);
    result.averages.resize(count);
    for (std::size_t point = 0; point < count; ++point) {
        loads[point] = pressureLoads(mesh, material, point, volumes[point]);
        const auto planes = volumePlanes(volumes[point]);
        const double pressure = material.states[point].pressurePascals;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            // Local virtual work includes the internal pressure and excludes the shared traction.
            result.pressureNewtons[point][corner] = scaleVector(planes[corner].inward, pressure / 6);
        }
    }
    auto pressure = solveInertia(mesh, field.massesKilograms, loads);
    if (!pressure) {
        return std::unexpected(pressure.error());
    }
    auto gravitational = solveInertia(mesh, field.massesKilograms, gravity.cornerForcesNewtons);
    if (!gravitational) {
        return std::unexpected(gravitational.error());
    }
    for (std::size_t point = 0; point < count; ++point) {
        if (std::ranges::any_of(mesh.neighbors[point], [](const auto& neighbor) {
                return neighbor.has_value();
            })) {
            result.averages[point] = {mean((*pressure)[point]), mean((*gravitational)[point])};
        } else {
            // No shared nodes. Summing the four mass rows analytically cancels internal pressure
            // and self-attraction before rounding. Contact reactions enter after this solve.
            result.averages[point] = {{}, gravity.mechanics.volumes[point].meanAccelerationMetersPerSecondSquared};
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            (*pressure)[point][corner] = addVectors((*pressure)[point][corner], (*gravitational)[point][corner]);
        }
    }
    result.accelerationMetersPerSecondSquared = std::move(*pressure);
    result.gravityMetersPerSecondSquared = std::move(*gravitational);
    return result;
}
} // namespace derivean::simulation::motion
