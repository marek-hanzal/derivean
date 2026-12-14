#include "matter-query/fn/IntegrateVolume.hpp"
#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string_view>

namespace derivean::world {
namespace {

constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
constexpr std::array momentumQuantities{MaterialFieldQuantity::momentumX, MaterialFieldQuantity::momentumY,
                                        MaterialFieldQuantity::momentumZ};

bool roundIntegral(const ExactMaterialFieldNumber& exact, double& rounded) {
    rounded = roundRationalToBinary64(exact);
    return std::isfinite(rounded) && (rounded != 0 || exact == 0);
}

bool roundIntegral(const ExactMaterialFieldVector& exact, Vector3Double& rounded) {
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        if (!roundIntegral(exact[axis], rounded.*coordinates[axis])) {
            return false;
        }
    }
    return true;
}

ExactMaterialFieldVector angularMomentumContribution(const ExactVolumeMoments& moments,
                                                     const ExactMaterialFieldGeometry& geometry,
                                                     const ExactMaterialFieldVector& momentOrigin,
                                                     const ExactMaterialFieldVector& angularOrigin,
                                                     const ExactMaterialFieldVector& linearMomentum,
                                                     Vector3Double totalPointMomentum,
                                                     std::span<const MaterialFieldGradient> gradients) {
    // L = integral of (position - angular origin) cross momentum density. Translate the
    // moment taken near the support by the exact offset cross the integrated linear momentum.
    // MIT 16.07 L26, p. 1, in docs/credits.md.
    ExactMaterialFieldVector centroidOffset, originOffset;
    std::array<ExactMaterialFieldVector, 3> momentumGradients;
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        centroidOffset[axis] = geometry.centroidMeters[axis] - momentOrigin[axis];
        originOffset[axis] = momentOrigin[axis] - angularOrigin[axis];
        momentumGradients[axis] = exactMaterialFieldPosition(fieldGradient(gradients, momentumQuantities[axis]));
    }
    const auto firstMomentOfMomentum = [&](std::size_t positionAxis,
                                           std::size_t momentumAxis) -> ExactMaterialFieldNumber {
        ExactMaterialFieldNumber firstMoment = rationalCoordinate(totalPointMomentum.*coordinates[momentumAxis]) *
                                               moments.firstMomentMetersToFourth[positionAxis] /
                                               geometry.volumeCubicMeters;
        for (std::size_t derivativeAxis = 0; derivativeAxis < coordinates.size(); ++derivativeAxis) {
            firstMoment += momentumGradients[momentumAxis][derivativeAxis] *
                           (moments.secondMomentMetersToFifth[positionAxis][derivativeAxis] -
                            moments.firstMomentMetersToFourth[positionAxis] * centroidOffset[derivativeAxis]);
        }
        return firstMoment + originOffset[positionAxis] * linearMomentum[momentumAxis];
    };
    ExactMaterialFieldVector angularMomentum;
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        const auto first = (axis + 1) % coordinates.size();
        const auto second = (axis + 2) % coordinates.size();
        angularMomentum[axis] = firstMomentOfMomentum(first, second) - firstMomentOfMomentum(second, first);
    }
    return angularMomentum;
}

} // namespace

std::string_view volumeQueryError(const MatterView& view, SpaceBox box,
                                  std::optional<Vector3Double> angularMomentumOriginMeters) {
    if (!view || !view->fields) {
        return "volume query requires a committed state";
    }
    if (!finitePosition(box.lowerMeters) || !finitePosition(box.upperMeters) ||
        box.upperMeters.coordinateX <= box.lowerMeters.coordinateX ||
        box.upperMeters.coordinateY <= box.lowerMeters.coordinateY ||
        box.upperMeters.coordinateZ <= box.lowerMeters.coordinateZ) {
        return "volume query requires finite positive box bounds";
    }
    if (angularMomentumOriginMeters && !finitePosition(*angularMomentumOriginMeters)) {
        return "angular momentum requires a finite reference origin";
    }
    return {};
}

std::expected<VolumeReading, std::string> integrateVolume(const MatterView& view, SpaceBox box,
                                                          std::optional<Vector3Double> angularMomentumOriginMeters) {
    if (const auto error = volumeQueryError(view, box, angularMomentumOriginMeters); !error.empty()) {
        return std::unexpected(std::string(error));
    }
    VolumeReading result;
    result.fields = view->fields;
    result.box = box;
    result.quality = QueryNumericalQuality::analytic;
    if (angularMomentumOriginMeters) {
        result.angularMomentum = AngularMomentumReading{*angularMomentumOriginMeters, {}};
    }
    const auto lower = exactMaterialFieldPosition(box.lowerMeters);
    const auto upper = exactMaterialFieldPosition(box.upperMeters);
    const ExactMaterialFieldNumber queryVolume = (upper[0] - lower[0]) * (upper[1] - lower[1]) * (upper[2] - lower[2]);
    if (!roundIntegral(queryVolume, result.queryCubicMeters)) {
        return std::unexpected("query volume exceeds numeric range");
    }
    const auto angularOrigin = angularMomentumOriginMeters ? exactMaterialFieldPosition(*angularMomentumOriginMeters)
                                                           : ExactMaterialFieldVector{};
    const auto& fields = *view->fields;
    ExactMaterialFieldNumber occupiedVolume, energy;
    ExactMaterialFieldVector linearMomentum{}, angularMomentum{};
    std::map<std::uint32_t, ExactMaterialFieldNumber> masses;
    for (const auto point : candidates(*view, box)) {
        const auto& extent = fields.extents[point];
        const auto origin = extent.cornersMeters.front();
        const auto intersection = intersectVolumeMomentsExact(extent, box, origin);
        if (!intersection) {
            return std::unexpected("cannot compute material volume intersection");
        }
        const auto& moments = intersection->moments;
        if (moments.volumeCubicMeters == 0) {
            continue;
        }
        const auto geometry = exactMaterialFieldGeometry(extent);
        VolumeContribution contribution{point, 0, 0};
        if (!roundIntegral(moments.volumeCubicMeters, contribution.occupiedCubicMeters) ||
            !roundIntegral(moments.volumeCubicMeters / geometry.volumeCubicMeters, contribution.fractionOfPoint)) {
            return std::unexpected("unrepresentable positive intersection or fraction");
        }
        result.contributions.push_back(contribution);
        occupiedVolume += moments.volumeCubicMeters;
        const auto momentOrigin = exactMaterialFieldPosition(origin);
        const auto gradients = pointFieldGradients(fields, point);
        const auto integrate = [&](double integral, MaterialFieldQuantity quantity, std::uint32_t component = 0) {
            return integrateExactMaterialField(integral, fieldGradient(gradients, quantity, component), geometry,
                                               moments.volumeCubicMeters, moments.firstMomentMetersToFourth,
                                               momentOrigin);
        };
        for (const auto& component : pointComponents(fields, point)) {
            const auto amount =
                integrate(component.kilograms, MaterialFieldQuantity::componentMass, component.component);
            if (amount < 0) {
                return std::unexpected("negative integrated component mass");
            }
            masses[component.component] += amount;
        }
        energy += integrate(fields.internalEnergyJoules[point], MaterialFieldQuantity::internalEnergy);
        const auto pointMomentum = fields.momentumKilogramMetersPerSecond[point];
        ExactMaterialFieldVector integratedMomentum;
        for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
            integratedMomentum[axis] = integrate(pointMomentum.*coordinates[axis], momentumQuantities[axis]);
            linearMomentum[axis] += integratedMomentum[axis];
        }
        if (angularMomentumOriginMeters) {
            const auto angularContribution = angularMomentumContribution(moments, geometry, momentOrigin, angularOrigin,
                                                                         integratedMomentum, pointMomentum, gradients);
            for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
                angularMomentum[axis] += angularContribution[axis];
            }
        }
    }
    result.components.reserve(masses.size());
    for (const auto& [component, amount] : masses) {
        double rounded = 0;
        if (!roundIntegral(amount, rounded)) {
            return std::unexpected("integrated component mass exceeds numeric range");
        }
        result.components.push_back({component, rounded});
    }
    if (!roundIntegral(occupiedVolume, result.occupiedCubicMeters)) {
        return std::unexpected("integrated occupied volume exceeds binary64 range");
    }
    if (!roundIntegral(energy, result.internalEnergyJoules)) {
        return std::unexpected("integrated internal energy exceeds binary64 range");
    }
    if (!roundIntegral(linearMomentum, result.momentumKilogramMetersPerSecond)) {
        return std::unexpected("integrated linear momentum exceeds binary64 range");
    }
    if (result.angularMomentum &&
        !roundIntegral(angularMomentum, result.angularMomentum->kilogramMetersSquaredPerSecond)) {
        return std::unexpected("integrated angular momentum exceeds binary64 range");
    }
    if (!std::isfinite(totalMassKilograms(result))) {
        return std::unexpected("integrated total mass exceeds numeric range");
    }
    return result;
}
} // namespace derivean::world
