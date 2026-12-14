#pragma once
#include "gravity-spatial/GravityPartitionReference.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-motion/schema/MotionGravity.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <cstdio>

namespace derivean::simulation::test::motionGravityStudy {
namespace boundaryReference {
using Corners = std::array<world::Vector3Double, 4>;

// The outer integral uses a triangular map from the unit cube. The source integral uses signed
// face fans from the independent S05 test reference, including the receiver's own mass.
template <unsigned order, class Evaluate> void visitUnitInterval(const Evaluate& evaluate) {
    using Rule = boost::math::quadrature::gauss<double, order>;
    for (std::size_t node = 0; node < Rule::abscissa().size(); ++node) {
        const double offset = Rule::abscissa()[node] / 2;
        const double weight = Rule::weights()[node] / 2;
        evaluate(0.5 + offset, weight);
        if (offset != 0) {
            evaluate(0.5 - offset, weight);
        }
    }
}

template <unsigned order> Corners integrate(const world::MaterialFields& fields, std::uint32_t point, unsigned panels) {
    const auto& corners = fields.extents.at(point).cornersMeters;
    const auto mass = world::pointProperties(fields, point).massKilograms;
    std::vector<gravitySpatial::TetrahedronSurface> surfaces;
    std::vector<double> densities;
    for (std::uint32_t source = 0; source < fields.extents.size(); ++source) {
        surfaces.push_back(gravitySpatial::tetrahedronSurface(fields.extents[source]));
        densities.push_back(world::pointProperties(fields, source).densityKilogramsPerCubicMeter);
    }
    Corners forces{};
    visitUnitInterval<order>([&](double first, double firstWeight) {
        visitUnitInterval<order>([&](double second, double secondWeight) {
            visitUnitInterval<order>([&](double third, double thirdWeight) {
                const double width = 1 - first;
                const double length = width * (1 - second);
                const std::array basis{first, width * second, length * third, length * (1 - third)};
                const double kilograms = 6 * mass * firstWeight * secondWeight * thirdWeight * width * length;
                world::Vector3Double location{};
                for (std::size_t index = 0; index < 4; ++index) {
                    location = addVectors(location, scaleVector(corners[index], basis[index]));
                }
                world::Vector3Double acceleration{};
                for (std::size_t source = 0; source < surfaces.size(); ++source) {
                    const auto reading =
                        gravitySpheres::shapeSample(surfaces[source], densities[source], location, panels);
                    acceleration = addVectors(acceleration, reading.accelerationMetersPerSecondSquared);
                }
                for (std::size_t index = 0; index < 4; ++index) {
                    forces[index] = addVectors(forces[index], scaleVector(acceleration, kilograms * basis[index]));
                }
            });
        });
    });
    return forces;
}

inline world::Vector3Double sum(const Corners& forces) {
    world::Vector3Double total{};
    for (auto force : forces) {
        total = addVectors(total, force);
    }
    return total;
}

inline void report(world::Vector3Double measured, world::Vector3Double coarse, world::Vector3Double fine) {
    std::printf("reference (%.12g, %.12g, %.12g) N, refinement %.9g N, discrepancy %.9g N (%.9g relative)\n",
                fine.coordinateX, fine.coordinateY, fine.coordinateZ,
                computeVectorLength(subtractVectors(fine, coarse)),
                computeVectorLength(subtractVectors(measured, fine)),
                computeVectorLength(subtractVectors(measured, fine)) / computeVectorLength(fine));
}
} // namespace boundaryReference

template <unsigned lowerOrder = 7, unsigned upperOrder = 14>
void compareCorners(const motion::MotionGravity& measured, std::uint32_t point) {
    using namespace boundaryReference;
    const auto& fields = *measured.mechanics.field->fields;
    const auto& volume = measured.mechanics.volumes.at(point);
    const auto center = volume.centroidMeters;
    const auto mass = world::pointProperties(fields, point).massKilograms;
    std::printf("owner %u, mass %.12g kg, centroid (%.12g, %.12g, %.12g) m\n", point, mass, center.coordinateX,
                center.coordinateY, center.coordinateZ);
    const auto coarse = integrate<lowerOrder>(fields, point, 4);
    const auto fine = integrate<upperOrder>(fields, point, 8);
    report(volume.forceNewtons, sum(coarse), sum(fine));
    for (std::size_t corner = 0; corner < 4; ++corner) {
        std::printf("corner %zu ", corner);
        report(measured.cornerForcesNewtons.at(point)[corner], coarse[corner], fine[corner]);
    }
    const auto acceleration = scaleVector(sum(fine), 1 / mass);
    std::printf("reference mean (%.12g, %.12g, %.12g) m/s^2, discrepancy %.9g m/s^2\n", acceleration.coordinateX,
                acceleration.coordinateY, acceleration.coordinateZ,
                computeVectorLength(subtractVectors(acceleration, volume.meanAccelerationMetersPerSecondSquared)));
}
} // namespace derivean::simulation::test::motionGravityStudy
