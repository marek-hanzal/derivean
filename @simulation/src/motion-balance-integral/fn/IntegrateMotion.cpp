#include "motion-balance/fn/IntegrateMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "motion-balance-integral/fn/AccumulateOwnerMotion.hpp"
#include "motion-balance-integral/fn/MeasureOwnerMotion.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <array>
#include <cmath>
#include <exception>
#include <format>

namespace derivean::simulation::motion {
namespace detail {
namespace {
using world::Vector3Double;

bool addProduct(world::EndpointSum& sum, double first, double second) {
    if (first == 0 || second == 0) {
        return true;
    }
    const double product = first * second;
    if (!std::isfinite(product) || product == 0) {
        return false;
    }
    // Retain the low product across large opposing orbital terms (Ogita et al., Algorithm 3.5).
    world::accumulate(sum, product);
    world::accumulate(sum, std::fma(first, second, -product));
    return true;
}
} // namespace

bool accumulateOwnerMotion(MotionIntegralSums& sums, const OwnerMotion& owner, const world::MaterialVolume& extent,
                           Vector3Double momentum, Vector3Double originMeters, double sign) {
    if (sign > 0) {
        sums.kineticEnergy.units += owner.bulkKineticEnergy.units;
    } else {
        sums.kineticEnergy.units -= owner.bulkKineticEnergy.units;
    }
    world::accumulate(sums.kineticEnergy, sign * owner.relativeKineticEnergyJoules);
    constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY,
                                     &Vector3Double::coordinateZ};
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        world::accumulate(sums.angularMomentum[axis],
                          sign * (owner.angularMomentumAboutCentroidKilogramSquareMetersPerSecond.*coordinates[axis]));
        const auto first = (axis + 1) % coordinates.size();
        const auto second = (axis + 2) % coordinates.size();
        const double portion = (momentum.*coordinates[axis]) * (sign * 0.25);
        if (portion == 0) {
            if (momentum.*coordinates[axis] != 0) {
                return false;
            }
            continue;
        }
        // Linear momentum acts at the vertex mean. Subtract the origin before summing without rounding
        // a planetary centroid that can mask local motion.
        for (const auto corner : extent.cornersMeters) {
            const auto term = [&](std::size_t arm, std::size_t component, double amount) {
                const auto [high, low] = world::exactSum(corner.*coordinates[arm], -(originMeters.*coordinates[arm]));
                return addProduct(sums.angularMomentum[component], high, amount) &&
                       addProduct(sums.angularMomentum[component], low, amount);
            };
            if (!term(second, first, portion) || !term(first, second, -portion)) {
                return false;
            }
        }
    }
    return true;
}

std::expected<MotionIntegral, std::string> finishMotionIntegral(const MotionIntegralSums& sums) {
    MotionIntegral result{world::combined(sums.kineticEnergy),
                          {world::combined(sums.angularMomentum[0]), world::combined(sums.angularMomentum[1]),
                           world::combined(sums.angularMomentum[2])}};
    if (!std::isfinite(result.kineticEnergyJoules) ||
        !world::finitePosition(result.angularMomentumKilogramSquareMetersPerSecond)) {
        return std::unexpected("motion integral exceeds the representable range");
    }
    return result;
}
} // namespace detail

std::expected<MotionIntegral, std::string> integrateMotion(const world::MaterialFields& end,
                                                           const world::MaterialFields* start,
                                                           world::Vector3Double originMeters) try {
    if (!world::finitePosition(originMeters)) {
        return std::unexpected("angular momentum requires a finite origin in m");
    }
    detail::MotionIntegralSums sums;
    const auto addInventory = [&](const world::MaterialFields& fields,
                                  double sign) -> std::expected<void, std::string> {
        if (!detail::validMotionColumns(fields)) {
            return std::unexpected("incomplete motion inventory");
        }
        for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
            const auto owner = detail::measureOwnerMotion(fields, point);
            if (!owner ||
                !detail::accumulateOwnerMotion(sums, *owner, fields.extents[point],
                                               fields.momentumKilogramMetersPerSecond[point], originMeters, sign)) {
                return std::unexpected(std::format("motion point {}: {}", point,
                                                   owner ? "angular momentum overflow or underflow" : owner.error()));
            }
        }
        return {};
    };
    if (start) {
        if (auto opening = addInventory(*start, -1); !opening) {
            return std::unexpected(opening.error());
        }
    }
    if (auto closing = addInventory(end, 1); !closing) {
        return std::unexpected(closing.error());
    }
    return detail::finishMotionIntegral(sums);
} catch (const std::exception& exception) {
    return std::unexpected(std::format("motion integration failed: {}", exception.what()));
}
} // namespace derivean::simulation::motion
