#include "DensitySurface.hpp"
#include <map>

namespace derivean::engine::test::motionReference {
namespace {
double density(const simulation::hydrostatic::RadialShell& shell) {
    return componentMassKilograms(shell.components) / shell.volumeCubicMeters;
}

// Signed fans around the projected probe. Integrate both fan coordinates analytically.
// The angular term uses edge endpoints separately. See docs/motion-reference.md.
double integralMeters(const DensitySurface& face, Vector3Double position) {
    std::array<Vector3Double, 3> offsets;
    std::array<double, 3> radii;
    for (std::size_t corner = 0; corner < 3; ++corner) {
        offsets[corner] = subtractVectors(face.corners[corner], position);
        radii[corner] = computeVectorLength(offsets[corner]);
    }
    const double height = std::abs(computeDotProduct(face.normal, offsets[0]));
    double total = 0;
    for (std::size_t start = 0; start < 3; ++start) {
        const auto end = (start + 1) % 3;
        const auto tangent = face.tangents[start];
        const double signedWidth = computeDotProduct(face.normal, computeCrossProduct(offsets[start], tangent));
        if (signedWidth == 0) {
            continue;
        }
        const double distance = std::sqrt(height * height + signedWidth * signedWidth);
        const auto primitive = [&](std::size_t corner) {
            const double along = computeDotProduct(offsets[corner], tangent);
            const double halfAngle = (signedWidth / (distance + height)) * (along / (radii[corner] + distance));
            return signedWidth * std::asinh(along / distance) - 2 * height * std::atan(halfAngle);
        };
        total += primitive(end) - primitive(start);
    }
    return total;
}

using Triangle = std::array<std::array<double, 3>, 3>;

struct Adjacent {
    DensitySurface face;
    double densityInside;
    double shellInside;
    bool closed{};
};

// Orient once per geometric triangle. Adjacent owners contribute opposite signs,
// even when two tetrahedra within a single radial shell have different densities.
void insert(std::map<Triangle, Adjacent>& interfaces, const world::MaterialVolume& volume, std::size_t opposite,
            double occupied, double shell) {
    std::array<Vector3Double, 3> face;
    Triangle key;
    for (std::size_t corner = 0; corner < 3; ++corner) {
        face[corner] = volume.cornersMeters[(opposite + corner + 1) % 4];
        const auto vertex = face[corner];
        key[corner] = {vertex.coordinateX, vertex.coordinateY, vertex.coordinateZ};
    }
    std::ranges::sort(key);
    const auto inward = subtractVectors(volume.cornersMeters[opposite], face[0]);
    const auto prior = interfaces.find(key);
    if (prior != interfaces.end()) {
        auto& adjacent = prior->second;
        require(!adjacent.closed && computeDotProduct(adjacent.face.normal, inward) > 0,
                "S07 cells overlap across a shared face");
        adjacent.densityInside -= occupied;
        adjacent.shellInside -= shell;
        adjacent.closed = true;
        return;
    }
    auto normal =
        normalizeVector(computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0])));
    if (computeDotProduct(normal, inward) > 0) {
        std::swap(face[1], face[2]);
        normal = scaleVector(normal, -1);
    }
    std::array<Vector3Double, 3> tangents;
    for (std::size_t edge = 0; edge < 3; ++edge) {
        tangents[edge] = normalizeVector(subtractVectors(face[(edge + 1) % 3], face[edge]));
    }
    interfaces.emplace(key, Adjacent{{face, normal, tangents, 0, 0}, occupied, shell});
}
} // namespace

std::vector<DensitySurface> densitySurfaces(const world::MaterialFields& fields, const RadialSolution& solution) {
    const auto triangles = fields.extents.size() / (3 * shellCount - 2);
    require(solution.shells.size() == shellCount && fields.fieldGradients.empty(), "unexpected starting density");
    std::map<Triangle, Adjacent> interfaces;
    std::size_t point = 0;
    for (std::size_t layer = 0; layer < shellCount; ++layer) {
        const auto& group = solution.shells[layer];
        const double shell = density(group);
        const auto count = triangles * (layer == 0 ? 1U : 3U);
        world::CompensatedSum mass{}, volume{};
        for (std::size_t piece = 0; piece < count; ++piece, ++point) {
            const auto& extent = fields.extents.at(point);
            const auto cubicMeters = materialVolumeCubicMeters(extent);
            const double kilograms = massKilograms(fields, point);
            accumulate(mass, kilograms);
            accumulate(volume, cubicMeters);
            for (std::size_t opposite = 0; opposite < 4; ++opposite) {
                insert(interfaces, extent, opposite, kilograms / cubicMeters, shell);
            }
        }
        compare(combined(mass), componentMassKilograms(group.components), "S07 layer mass kg", combined(mass) * 1.e-12);
        compare(combined(volume), group.volumeCubicMeters, "S07 layer volume m³", combined(volume) * 1.e-12);
    }
    require(point == fields.extents.size(), "incomplete spherical shell inventory");
    std::size_t freeCount = 0;
    std::vector<DensitySurface> surfaces;
    for (auto& [key, adjacent] : interfaces) {
        freeCount += !adjacent.closed;
        if (adjacent.densityInside == 0 && adjacent.shellInside == 0) {
            continue;
        }
        const double negativeGravity = -simulation::test::initialReference::gravitation;
        auto& face = adjacent.face;
        face.accelerationPerMeter = negativeGravity * adjacent.densityInside;
        face.shellAccelerationPerMeter = negativeGravity * adjacent.shellInside;
        surfaces.push_back(face);
    }
    require(freeCount == triangles, "unexpected openings in the S07 planet");
    return surfaces;
}

Vector3Double fieldFromSurfaces(std::span<const DensitySurface> faces, Vector3Double position, Vector3Double* mean) {
    Vector3Double acceleration{};
    for (const auto& face : faces) {
        const double value = integralMeters(face, position);
        acceleration = addVectors(acceleration, scaleVector(face.normal, value * face.accelerationPerMeter));
        if (mean) {
            *mean = addVectors(*mean, scaleVector(face.normal, value * face.shellAccelerationPerMeter));
        }
    }
    return acceleration;
}
} // namespace derivean::engine::test::motionReference
