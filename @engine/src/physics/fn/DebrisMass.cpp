#include "physics/fn/DebrisMass.hpp"

#include <stdexcept>

namespace derivean {
namespace {

template<typename Add>
void forMass(const Voxels& voxels, Add add) {
    const Cell size = voxels.extent;
    size_t index = 0;
    for (int y = 0; y < size.y; ++y)
        for (int z = 0; z < size.z; ++z)
            for (int x = 0; x < size.x; ++x) {
                const auto& material = materialInfo(voxels.cells[index++]);
                if (material.matter == Matter::Gas || material.matter == Matter::Liquid) continue;
                const Position point{(x + 0.5) * VoxelSize, (y + 0.5) * VoxelSize, (z + 0.5) * VoxelSize};
                add(point, double(material.density) * VoxelVolume);
            }
}

} // namespace

DebrisMass debrisMassProperties(const Voxels& voxels, float bodyMass) {
    Position center{};
    double mass = 0.0;
    forMass(voxels, [&](Position point, double kg) {
        mass += kg;
        for (int axis = 0; axis < 3; ++axis) center[axis] += kg * point[axis];
    });
    if (mass <= 0.0 || bodyMass <= 0.0f) throw std::invalid_argument("Debris needs positive solid mass");
    for (double& coordinate : center) coordinate /= mass;

    // Integrate the density-weighted moments of the cubes about the actual center of mass.
    // Each cube adds its own m*s²/6 and the parallel-axis contribution. See Mirtich (1996),
    // docs/credits/landscape.md#voxel-support-and-granular-relaxation.
    std::array<Position, 3> inertia{};
    constexpr double CellMoment = double(VoxelSize) * VoxelSize / 6.0;
    forMass(voxels, [&](Position radius, double kg) {
        for (int axis = 0; axis < 3; ++axis) radius[axis] -= center[axis];
        for (int col = 0; col < 3; ++col) {
            for (int row = 0; row < 3; ++row) {
                if (row == col) {
                    const double a = radius[(row + 1) % 3], b = radius[(row + 2) % 3];
                    inertia[col][row] += kg * (CellMoment + a * a + b * b);
                } else {
                    inertia[col][row] -= kg * radius[col] * radius[row];
                }
            }
        }
    });
    DebrisMass out{JPH::Vec3(float(center[0]), float(center[1]), float(center[2])), {}};
    out.properties.mMass = bodyMass;
    const double massScale = bodyMass / mass;
    for (int col = 0; col < 3; ++col) {
        const auto& values = inertia[col];
        out.properties.mInertia.SetColumn4(col, JPH::Vec4(float(values[0] * massScale), float(values[1] * massScale),
                                                         float(values[2] * massScale), 0.0f));
    }
    out.properties.mInertia.SetColumn4(3, JPH::Vec4(0, 0, 0, 1));
    return out;
}

} // namespace derivean
