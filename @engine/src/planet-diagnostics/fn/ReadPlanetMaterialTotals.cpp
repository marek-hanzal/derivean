#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <cmath>
#include <map>
#include <new>
#include <stdexcept>
#include <utility>

namespace derivean::engine::planetDiagnostics {
namespace {
struct MaterialReduction {
    std::map<std::uint32_t, world::CompensatedSum> componentMasses;
    world::CompensatedSum mass;
    world::CompensatedSum internalEnergy;
    detail::VectorSum momentum;
};

std::expected<void, std::string_view> accumulateMaterial(MaterialReduction& totals, const world::MaterialFields& fields,
                                                         double sign) {
    const auto count = fields.extents.size();
    const auto& offsets = fields.componentOffsets;
    if (count == 0 || offsets.empty() || offsets.size() - 1 != count || offsets.front() != 0 ||
        offsets.back() != fields.components.size() || fields.internalEnergyJoules.size() != count ||
        fields.momentumKilogramMetersPerSecond.size() != count) {
        return std::unexpected("Incomplete S01 material columns");
    }
    for (std::size_t owner = 0; owner < count; ++owner) {
        const auto internalEnergy = fields.internalEnergyJoules[owner];
        const auto momentum = fields.momentumKilogramMetersPerSecond[owner];
        if (offsets[owner + 1] <= offsets[owner] || offsets[owner + 1] > fields.components.size() ||
            !std::isfinite(internalEnergy) || !world::finitePosition(momentum)) {
            return std::unexpected("Invalid S01 material owner");
        }
        for (const auto& [component, kilograms] : world::pointComponents(fields, owner)) {
            if (!std::isfinite(kilograms) || kilograms < 0) {
                return std::unexpected("Invalid S01 component mass");
            }
            world::accumulate(totals.componentMasses[component], sign * kilograms);
            world::accumulate(totals.mass, sign * kilograms);
        }
        world::accumulate(totals.internalEnergy, sign * internalEnergy);
        detail::accumulateVector(totals.momentum, momentum, sign);
    }
    return {};
}

std::expected<PlanetMaterialTotals, std::string_view> finishMaterial(const MaterialReduction& sums,
                                                                     std::size_t ownerCount) {
    PlanetMaterialTotals result{ownerCount,
                                {},
                                world::combined(sums.mass),
                                world::combined(sums.internalEnergy),
                                detail::combinedVector(sums.momentum)};
    if (!std::isfinite(result.massKilograms) || !std::isfinite(result.internalEnergyJoules) ||
        !world::finitePosition(result.momentumKilogramMetersPerSecond)) {
        return std::unexpected("The S01 material reduction is outside the representable range");
    }
    result.componentMasses.reserve(sums.componentMasses.size());
    for (const auto& [component, kilograms] : sums.componentMasses) {
        const double mass = world::combined(kilograms);
        if (!std::isfinite(mass)) {
            return std::unexpected("An S01 component reduction is outside the representable range");
        }
        result.componentMasses.push_back({component, mass});
    }
    return result;
}
} // namespace

std::expected<PlanetMaterialTotals, std::string_view> readPlanetMaterialTotals(
    const world::MaterialFields& fields) try {
    MaterialReduction sums;
    if (const auto reduced = accumulateMaterial(sums, fields, 1); !reduced) {
        return std::unexpected(reduced.error());
    }
    return finishMaterial(sums, fields.extents.size());
} catch (const std::bad_alloc&) {
    return std::unexpected("Insufficient memory for the S01 material reading");
} catch (const std::length_error&) {
    return std::unexpected("Too many S01 components for the material reading");
}

std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const world::MaterialFields& before, const world::MaterialFields& after) noexcept try {
    MaterialReduction sums;
    if (const auto reduced = accumulateMaterial(sums, before, -1); !reduced) {
        return std::unexpected(reduced.error());
    }
    if (const auto reduced = accumulateMaterial(sums, after, 1); !reduced) {
        return std::unexpected(reduced.error());
    }
    auto material = finishMaterial(sums, after.extents.size());
    if (!material) {
        return std::unexpected(material.error());
    }
    const auto motion = detail::readHomogeneousMotion(after, &before);
    if (!motion) {
        return std::unexpected(motion.error());
    }
    return PlanetMaterialChange{std::move(material->componentMasses), material->internalEnergyJoules,
                                material->momentumKilogramMetersPerSecond, *motion};
} catch (const std::bad_alloc&) {
    return std::unexpected("Insufficient memory for the S01 endpoint comparison");
} catch (const std::length_error&) {
    return std::unexpected("Too many S01 components for the endpoint comparison");
}
} // namespace derivean::engine::planetDiagnostics
