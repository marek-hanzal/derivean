#pragma once
#include "hydrostatic-spatial/SpatialCase.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
// Each layer has constant density. Its S01 exterior and oppositely oriented interior faces are the
// source for the independent S05 boundary integral. No radius or radial density enters this reference.
inline void forEachSource(const world::MaterialFields& fields, std::size_t faces, const auto& visit) {
    const auto volumes = std::span(fields.extents);
    for (std::size_t first = 0; first < volumes.size();) {
        const auto shape = first == 0 ? gravitySpheres::Shape::solid : gravitySpheres::Shape::shell;
        const auto count = first == 0 ? faces : 3 * faces;
        const auto layer = volumes.subspan(first, count);
        const auto surface = gravitySpheres::boundary(layer, shape);
        const double density =
            world::pointProperties(fields, static_cast<std::uint32_t>(first)).densityKilogramsPerCubicMeter;
        visit(surface, density);
        first += count;
    }
}

inline world::Vector3Double boundaryField(const world::MaterialFields& fields, std::size_t faces,
                                          world::Vector3Double positionMeters, unsigned panels) {
    world::Vector3Double acceleration{};
    forEachSource(fields, faces, [&](gravitySpheres::Surface surface, double density) {
        const auto reference = gravitySpheres::shapeSample(surface, density, positionMeters, panels);
        acceleration = addVectors(acceleration, reference.accelerationMetersPerSecondSquared);
    });
    return acceleration;
}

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
    double solverMetersPerSecondSquared{};
    double referenceMetersPerSecondSquared{};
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
        const auto coarse = boundaryField(*field->fields, faces, position, 4);
        const auto fine = boundaryField(*field->fields, faces, position, 8);
        const auto inward = radiusMeters == 0
                                ? 0
                                : newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                      body.radial.massKilograms * enclosedFraction / (radiusMeters * radiusMeters);
        const auto spherical = scaleVector(direction, -inward);
        const double reference = computeVectorLength(subtractVectors(coarse, fine));
        const double solver = computeVectorLength(subtractVectors(sample, fine));
        const double shape = computeVectorLength(subtractVectors(fine, spherical));
        requireSimulationNear(failures, (label + " panels 4 vs 8").c_str(), reference, 0, 1e-11, "m/s^2");
        requireSimulationNear(failures, (label + " S05 vs boundary").c_str(), solver, 0, 1e-10, "m/s^2");
        if (radiusMeters == 0) {
            requireSimulationNear(failures, (label + " center").c_str(), computeVectorLength(sample), 0, 1e-12,
                                  "m/s^2");
        } else {
            requireSimulationCondition(failures, computeDotProduct(sample, direction) < 0,
                                       (label + " inward gravity").c_str());
        }
        errors.referenceMetersPerSecondSquared = std::max(errors.referenceMetersPerSecondSquared, reference);
        errors.solverMetersPerSecondSquared = std::max(errors.solverMetersPerSecondSquared, solver);
        errors.shapeMetersPerSecondSquared = std::max(errors.shapeMetersPerSecondSquared, shape);
    };
    probe(0, 0);
    probe(shells[middle].outerRadiusMeters, shells[middle].outerMassFraction);
    probe(body.radial.radiusMeters, 1);
    probe(2 * body.radial.radiusMeters, 1);
    return errors;
}
} // namespace derivean::simulation::test::hydrostaticSpatial
