#pragma once

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-diagnostics/schema/ResolvedMotion.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics::detail {

[[nodiscard]] inline std::expected<ResolvedMotion, std::string_view> readResolvedMotion(
    const world::MaterialFields& end, const world::MaterialFields* start = nullptr) {
    world::CompensatedSum kineticEnergy{};
    std::array<world::CompensatedSum, 3> angularMomentum{};
    const auto accumulateFields = [&](const world::MaterialFields& fields,
                                      double sign) -> std::expected<void, std::string_view> {
        const std::size_t count = world::cellCount(fields);
        if (count == 0U || fields.componentOffsets.size() != count + 1U ||
            fields.momentumKilogramMetersPerSecond.size() != count || fields.centroidMeters.size() != count) {
            return std::unexpected("Incomplete material motion columns");
        }
        for (std::size_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
            const auto momentum = fields.momentumKilogramMetersPerSecond[cellIndex];
            if (!world::finitePosition(momentum)) {
                return std::unexpected("Non-finite linear momentum");
            }
            const double massKilograms = world::cellMassKilograms(fields, cellIndex);
            if (!(massKilograms > 0.0) || !std::isfinite(massKilograms)) {
                return std::unexpected("Invalid material cell mass");
            }
            const double momentumSquared = world::computeVectorLengthSquared(momentum);
            const double ownerKineticEnergyJoules = 0.5 * momentumSquared / massKilograms;
            if (!std::isfinite(ownerKineticEnergyJoules)) {
                return std::unexpected("Kinetic energy exceeds the representable range");
            }
            world::accumulate(kineticEnergy, sign * ownerKineticEnergyJoules);
            const auto centroidMeters = fields.centroidMeters[cellIndex];
            const auto ownerAngularMomentum = world::computeCrossProduct(centroidMeters, momentum);
            if (!world::finitePosition(centroidMeters) || !world::finitePosition(ownerAngularMomentum)) {
                return std::unexpected("Angular momentum exceeds the representable range");
            }
            world::accumulate(angularMomentum[0], sign * ownerAngularMomentum.coordinateX);
            world::accumulate(angularMomentum[1], sign * ownerAngularMomentum.coordinateY);
            world::accumulate(angularMomentum[2], sign * ownerAngularMomentum.coordinateZ);
        }
        return {};
    };
    if (start) {
        if (auto opening = accumulateFields(*start, -1.0); !opening) {
            return std::unexpected(opening.error());
        }
    }
    if (auto closing = accumulateFields(end, 1.0); !closing) {
        return std::unexpected(closing.error());
    }
    const ResolvedMotion result{world::combined(kineticEnergy),
                                {world::combined(angularMomentum[0]), world::combined(angularMomentum[1]),
                                 world::combined(angularMomentum[2])}};
    if (!std::isfinite(result.kineticEnergyJoules) ||
        !world::finitePosition(result.angularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("Motion integral exceeds the representable range");
    }
    return result;
}

} // namespace derivean::engine::planetDiagnostics::detail
