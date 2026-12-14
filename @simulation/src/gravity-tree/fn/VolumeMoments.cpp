#include "gravity-kernel/constant/DistantQuadrature.hpp"
#include "gravity-tree/fn/Multipoles.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>

namespace derivean::simulation::gravity::tree {
namespace {
using world::Vector3Double;

Vector3Double relativeCentroid(const GravityBody& body, const GravityNode& node) {
    return subtractVectors(subtractVectors(body.centroidMeters, node.anchorMeters), node.centerOffsetMeters);
}

auto relativeCorners(const GravityBody& body, const GravityNode& node) {
    auto corners = body.centeredVolume.cornersMeters;
    const auto offset = relativeCentroid(body, node);
    for (auto& corner : corners) {
        corner = addVectors(corner, offset);
    }
    return corners;
}

// The coefficients of (z + (x+iy)t/2 - (x-iy)/(2t))^n / n! are regular
// solid harmonics. Integrate over the simplex before contracting with any field.
Expansion volumeMoments(const std::array<Vector3Double, 4>& corners, double massKilograms) {
    Expansion moments{};
    moments[0] = massKilograms;
    for (const auto& corner : corners) {
        const Complex positive{0.5 * corner.coordinateX, 0.5 * corner.coordinateY};
        for (int degree = 1; degree <= expansionDegree; ++degree) {
            for (int mode = 1 - degree; mode < degree; ++mode) {
                const auto term = moments[middle(degree - 1) + mode];
                const auto index = middle(degree) + mode;
                moments[index - 1] -= std::conj(positive) * term;
                moments[index] += corner.coordinateZ * term;
                moments[index + 1] += positive * term;
            }
        }
    }
    // Complete homogeneous polynomial of the four corner projections times 3!/(n+3)!.
    double weight = 1;
    for (int degree = 1; degree <= expansionDegree; ++degree) {
        weight /= degree + 3;
        for (int mode = -degree; mode <= degree; ++mode) {
            moments[middle(degree) + mode] *= weight;
        }
    }
    return moments;
}

void boundRadii(GravityNode& node, const std::array<Vector3Double, 4>& corners) {
    RadialBounds means{};
    means[0] = 1;
    double squaredRadius = 0;
    for (auto corner : corners) {
        squaredRadius = std::max(squaredRadius, computeVectorLengthSquared(corner));
    }
    node.radiusMeters = std::max(node.radiusMeters, std::sqrt(squaredRadius));
    // Zhang, Cui and Liu, section 4.2. Only the degree-eight error majorant uses quadrature.
    for (const auto& sample : kernel::distantQuadrature) {
        Vector3Double ray{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            ray = addVectors(ray, scaleVector(corners[corner], sample.barycentric[corner]));
        }
        const auto squared = computeVectorLengthSquared(ray);
        double weighted = sample.massFraction;
        for (int degree = 2; degree <= 8; degree += 2) {
            weighted *= squared;
            means[degree] += weighted;
        }
    }
    for (int degree = 10; degree <= expansionDegree; degree += 2) {
        means[degree] = means[degree - 2] * squaredRadius;
    }
    for (int degree = 1; degree < expansionDegree; degree += 2) {
        means[degree] = std::sqrt(means[degree - 1] * means[degree + 1]);
    }
    for (std::size_t degree = 0; degree < means.size(); ++degree) {
        node.maximumMeans[degree] = std::max(node.maximumMeans[degree], means[degree]);
    }
}

// Translation and rotation derivatives of the same regular harmonics.
// The rotation here is about the node center. Transfer its arm to the S01 centroid below.
void differentiate(const Expansion& moments, const Expansion& field, Vector3Double& force, Vector3Double& moment) {
    for (int degree = 1; degree <= expansionDegree; ++degree) {
        for (int mode = -degree; mode <= degree; ++mode) {
            const auto index = middle(degree) + mode;
            const auto coefficient = field[index];
            const auto previous = middle(degree - 1) + mode;
            const auto lower = mode >= 2 - degree ? moments[previous - 1] : Complex{};
            const auto upper = mode <= degree - 2 ? moments[previous + 1] : Complex{};
            force.coordinateX += 0.5 * std::real(coefficient * (lower - upper));
            force.coordinateY -= 0.5 * std::imag(coefficient * (lower + upper));
            if (std::abs(mode) < degree) {
                force.coordinateZ += std::real(coefficient * moments[previous]);
            }
            const auto rising = mode > -degree ? (degree - mode + 1.0) * moments[index - 1] : Complex{};
            const auto falling = mode < degree ? (degree + mode + 1.0) * moments[index + 1] : Complex{};
            moment.coordinateX += 0.5 * std::imag(coefficient * (rising + falling));
            moment.coordinateY += 0.5 * std::real(coefficient * (rising - falling));
            moment.coordinateZ -= mode * std::imag(coefficient * moments[index]);
        }
    }
}
} // namespace

void prepareNode(GravityNode& node, std::span<const GravityBody> bodies) {
    const auto anchor = bodies[node.members.front()].centroidMeters;
    VectorSum offsets{};
    world::CompensatedSum mass;
    for (auto index : node.members) {
        const auto& body = bodies[index];
        // Keep powers through 15 and the products of radial bounds inside binary64.
        // Leave the node unprepared outside this range so the walk opens it.
        if (body.massKilograms < 0x1p-100 || body.massKilograms > 0x1p100 || body.radiusMeters < 0x1p-32 ||
            body.radiusMeters > 0x1p32 ||
            computeVectorLengthSquared(subtractVectors(body.centroidMeters, anchor)) > 0x1p64) {
            return;
        }
        accumulate(mass, body.massKilograms);
        addContribution(offsets, scaleVector(subtractVectors(body.centroidMeters, anchor), body.massKilograms));
    }
    node.anchorMeters = anchor;
    node.centerOffsetMeters = scaleVector(resultant(offsets), 1 / combined(mass));
    // Removing the orbital arm amplifies rounding by offset / member radius.
    // Open before this consumes the numerical allowance in docs/gravity-tree.md.
    constexpr double maximumArmRatio = 0x1p22;
    for (auto index : node.members) {
        const auto& body = bodies[index];
        const double limit = maximumArmRatio * body.radiusMeters;
        if (computeVectorLengthSquared(relativeCentroid(body, node)) > limit * limit) {
            return;
        }
    }
    for (auto index : node.members) {
        const auto& body = bodies[index];
        const auto corners = relativeCorners(body, node);
        boundRadii(node, corners);
        const auto contribution = volumeMoments(corners, body.massKilograms);
        for (std::size_t term = 0; term < contribution.size(); ++term) {
            node.moments[term] += contribution[term];
        }
    }
}

Status applyField(const GravityNode& node, GravityTotals& totals) {
    constexpr double attraction = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    for (auto index : node.members) {
        const auto& body = totals.bodies[index];
        const auto moments = volumeMoments(relativeCorners(body, node), body.massKilograms);
        double binding = 0;
        for (std::size_t term = 0; term < moments.size(); ++term) {
            binding += std::real(moments[term] * node.localField[term]);
        }
        Vector3Double force{}, moment{};
        differentiate(moments, node.localField, force, moment);
        const auto offset = relativeCentroid(body, node);
        const auto torque = scaleVector(subtractVectors(moment, computeCrossProduct(offset, force)), attraction);
        const auto corrected =
            scaleVector(addVectors(force, scaleVector(node.centerDerivative, body.massKilograms)), attraction);
        const auto energy = -0.5 * attraction * binding;
        if (!std::isnormal(energy) || energy >= 0 || !finitePosition(corrected) || !finitePosition(torque)) {
            return std::unexpected(
                GravityMechanicsError{"Unrepresentable gravity expansion on source " + std::to_string(index), index});
        }
        accumulate(totals.energy, energy);
        addContribution(totals.forces[index], corrected);
        addContribution(totals.torques[index], torque);
    }
    return {};
}
} // namespace derivean::simulation::gravity::tree
