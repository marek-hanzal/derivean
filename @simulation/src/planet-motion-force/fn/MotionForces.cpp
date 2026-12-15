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

// For an unshared tetrahedron, M = m(I + 11ᵀ)/20 gives aᵢ − mean(a) = 20(Fᵢ − mean(F))/m.
// Combine opposing loads before the inverse so their small difference sets the rounding scale.
// S05 supplies the translation separately, excluding self-attraction and retaining distant loads.
CornerVectors isolatedAcceleration(const CornerVectors& pressureNewtons, const CornerVectors& gravityNewtons,
                                   double massKilograms, Vector3Double translationMetersPerSecondSquared) {
    CornerVectors loads{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        loads[corner] = addVectors(pressureNewtons[corner], gravityNewtons[corner]);
    }
    const auto average = mean(loads);
    CornerVectors acceleration{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto relative = scaleVector(subtractVectors(loads[corner], average), 20 / massKilograms);
        acceleration[corner] = addVectors(translationMetersPerSecondSquared, relative);
    }
    return acceleration;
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
        auto& total = (*pressure)[point];
        if (std::ranges::any_of(mesh.neighbors[point], [](const auto& neighbor) {
                return neighbor.has_value();
            })) {
            result.averages[point] = {mean(total), mean((*gravitational)[point])};
            for (std::size_t corner = 0; corner < 4; ++corner) {
                total[corner] = addVectors(total[corner], (*gravitational)[point][corner]);
            }
        } else {
            const auto translation = gravity.mechanics.volumes[point].meanAccelerationMetersPerSecondSquared;
            result.averages[point] = {{}, translation};
            total = isolatedAcceleration(result.pressureNewtons[point], gravity.cornerForcesNewtons[point],
                                         field.massesKilograms[point], translation);
        }
        if (!std::ranges::all_of(total, world::finitePosition)) {
            return std::unexpected(MotionError{"unrepresentable corner acceleration", point});
        }
    }
    result.accelerationMetersPerSecondSquared = std::move(*pressure);
    result.gravityMetersPerSecondSquared = std::move(*gravitational);
    return result;
}
} // namespace derivean::simulation::motion
