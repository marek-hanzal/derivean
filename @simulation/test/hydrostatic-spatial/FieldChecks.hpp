#pragma once
#include "hydrostatic-spatial/SpatialCase.hpp"
#include "matter-query/fn/ReadMatter.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
// Probe either side of one actual triangle, including the composition change and the last occupied layer.
inline void checkFace(int& failures, const SpatialCase& body, std::size_t layer, std::size_t faces) {
    const auto& extent = body.matter->fields->extents.at(faces * (1 + 3 * layer) - 1);
    const auto& corners = extent.cornersMeters;
    const auto center = scaleVector(addVectors(corners[1], addVectors(corners[2], corners[3])), 1.0 / 3);
    const auto label =
        std::format("{} S01 crossing after layer {}, r={} m", body.name, layer, computeVectorLength(center));
    const auto inside = checked(readPosition(body.matter, scaleVector(center, 1 - 1e-6)), label);
    const auto outside = checked(readPosition(body.matter, scaleVector(center, 1 + 1e-6)), label);
    const bool vacuum = layer + 1 == body.radial.shells.size();
    requireSimulationCondition(
        failures,
        inside.material && body.layerByPoint.at(inside.material->point) == layer &&
            (vacuum ? !outside.material
                    : outside.material && body.layerByPoint.at(outside.material->point) == layer + 1),
        label.c_str());
}

struct FieldDifferences {
    double shapeMetersPerSecondSquared{};
};

inline FieldDifferences checkField(int& failures, const SpatialCase& body, std::size_t faces,
                                   const gravity::GravityView& field) {
    const auto& shells = body.radial.shells;
    const auto middle = shells.size() / 2 - 1;
    checkFace(failures, body, middle, faces);
    checkFace(failures, body, shells.size() - 1, faces);
    FieldDifferences errors;
    const auto probe = [&](double radiusMeters, double enclosedFraction) {
        constexpr world::Vector3Double direction{2.0 / 7, 3.0 / 7, 6.0 / 7};
        const auto label = std::format("{} r={} m, q={}", body.name, radiusMeters, enclosedFraction);
        const auto position = scaleVector(direction, radiusMeters);
        const auto sample = checked(gravityAt(field, position), label).accelerationMetersPerSecondSquared;
        const auto inward = radiusMeters == 0
                                ? 0.0
                                : newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                      body.radial.massKilograms * enclosedFraction / (radiusMeters * radiusMeters);
        const auto spherical = scaleVector(direction, -inward);
        const double shape = computeVectorLength(subtractVectors(sample, spherical));
        if (radiusMeters == 0) {
            requireSimulationNear(failures, (label + " center").c_str(), computeVectorLength(sample), 0.0, 1e-3,
                                  "m/s^2");
        } else {
            requireSimulationCondition(failures, computeDotProduct(sample, direction) < 0,
                                       (label + " inward gravity").c_str());
        }
        errors.shapeMetersPerSecondSquared = std::max(errors.shapeMetersPerSecondSquared, shape);
    };
    probe(0, 0);
    probe(shells[middle].outerRadiusMeters, shells[middle].outerMassFraction);
    probe(body.radial.radiusMeters, 1);
    probe(2 * body.radial.radiusMeters, 1);
    return errors;
}
} // namespace derivean::simulation::test::hydrostaticSpatial
