#include "DensitySurface.hpp"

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
} // namespace

std::vector<DensitySurface> densitySurfaces(const world::MaterialFields& fields, const RadialSolution& solution) {
    // S07 partitions each noncentral triangular frustum in inner / middle / outer order.
    // Verify the source density and the topology used for cancellation before dropping internal faces.
    const std::size_t triangles = fields.extents.size() / (3 * shellCount - 2);
    require(solution.shells.size() == shellCount && fields.fieldGradients.empty(), "unexpected starting density");
    std::vector<DensitySurface> surfaces;
    std::size_t point = 0;
    for (std::size_t layer = 0; layer < shellCount; ++layer) {
        const double inside = density(solution.shells[layer]);
        const double outside = layer + 1 == shellCount ? 0 : density(solution.shells[layer + 1]);
        for (std::size_t triangle = 0; triangle < triangles; ++triangle) {
            const auto first = point;
            for (std::size_t piece = 0; piece < (layer == 0 ? 1U : 3U); ++piece, ++point) {
                const auto occupied = materialVolumeCubicMeters(fields.extents.at(point));
                compare(massKilograms(fields, point) / occupied, inside, "shell density kg/m³", inside * 1.e-12);
            }
            if (layer > 0) {
                const auto& prior = surfaces.at((layer - 1) * triangles + triangle);
                for (auto corner : prior.corners) {
                    const auto& inner = fields.extents[first].cornersMeters;
                    require(std::find(inner.begin(), inner.begin() + 3, corner) != inner.begin() + 3,
                            "S07 shell interface mismatch");
                }
            }
            const auto& outer = fields.extents[point - 1].cornersMeters;
            std::array<Vector3Double, 3> face{outer[1], outer[2], outer[3]};
            auto normal = normalizeVector(
                computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0])));
            if (computeDotProduct(normal, face[0]) < 0) {
                std::swap(face[1], face[2]);
                normal = scaleVector(normal, -1);
            }
            std::array<Vector3Double, 3> tangents;
            for (std::size_t edge = 0; edge < 3; ++edge) {
                tangents[edge] = normalizeVector(subtractVectors(face[(edge + 1) % 3], face[edge]));
            }
            surfaces.push_back(
                {face, normal, tangents, -simulation::test::initialReference::gravitation * (inside - outside)});
        }
    }
    require(point == fields.extents.size(), "incomplete spherical shell inventory");
    return surfaces;
}

Vector3Double fieldFromSurfaces(std::span<const DensitySurface> faces, Vector3Double position) {
    Vector3Double acceleration{};
    for (const auto& face : faces) {
        const double value = integralMeters(face, position);
        acceleration = addVectors(acceleration, scaleVector(face.normal, value * face.accelerationPerMeter));
    }
    return acceleration;
}
} // namespace derivean::engine::test::motionReference
