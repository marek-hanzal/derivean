#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/AccumulateDifference.hpp"
#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <new>
#include <span>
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

std::expected<void, std::string_view> validateMaterial(const world::MaterialFields& fields) {
    const auto count = fields.extents.size();
    const auto& offsets = fields.componentOffsets;
    if (count == 0 || offsets.empty() || offsets.size() - 1 != count || offsets.front() != 0 ||
        offsets.back() != fields.components.size() || fields.internalEnergyJoules.size() != count ||
        fields.momentumKilogramMetersPerSecond.size() != count) {
        return std::unexpected("Incomplete S01 material columns");
    }
    for (std::size_t owner = 0; owner < count; ++owner) {
        if (offsets[owner + 1] <= offsets[owner] || offsets[owner + 1] > fields.components.size() ||
            !std::isfinite(fields.internalEnergyJoules[owner]) ||
            !world::finitePosition(fields.momentumKilogramMetersPerSecond[owner])) {
            return std::unexpected("Invalid S01 material owner");
        }
    }
    for (const auto& component : fields.components) {
        if (!std::isfinite(component.kilograms) || component.kilograms < 0) {
            return std::unexpected("Invalid S01 component mass");
        }
    }
    return {};
}

void accumulateComponents(MaterialReduction& totals, std::span<const world::ComponentMass> before,
                          std::span<const world::ComponentMass> after) {
    // The slot groups summands. Only a shared component key lets their masses cancel before reduction.
    const std::size_t pairedCount = std::min(before.size(), after.size());
    for (std::size_t slot = 0; slot < pairedCount; ++slot) {
        const auto& opening = before[slot];
        const auto& closing = after[slot];
        detail::accumulateDifference(totals.mass, opening.kilograms, closing.kilograms);
        if (opening.component == closing.component) {
            detail::accumulateDifference(totals.componentMasses[closing.component], opening.kilograms,
                                         closing.kilograms);
        } else {
            world::accumulate(totals.componentMasses[opening.component], -opening.kilograms);
            world::accumulate(totals.componentMasses[closing.component], closing.kilograms);
        }
    }
    for (const auto& component : before.subspan(pairedCount)) {
        world::accumulate(totals.componentMasses[component.component], -component.kilograms);
        world::accumulate(totals.mass, -component.kilograms);
    }
    for (const auto& component : after.subspan(pairedCount)) {
        world::accumulate(totals.componentMasses[component.component], component.kilograms);
        world::accumulate(totals.mass, component.kilograms);
    }
}

MaterialReduction reduceMaterial(const world::MaterialFields* before, const world::MaterialFields& after) {
    MaterialReduction totals;
    const auto beforeCount = before ? before->extents.size() : 0;
    const auto afterCount = after.extents.size();
    for (std::size_t owner = 0; owner < std::max(beforeCount, afterCount); ++owner) {
        const auto openingEnergy = owner < beforeCount ? before->internalEnergyJoules[owner] : 0;
        const auto closingEnergy = owner < afterCount ? after.internalEnergyJoules[owner] : 0;
        const auto openingMomentum =
            owner < beforeCount ? before->momentumKilogramMetersPerSecond[owner] : world::Vector3Double{};
        const auto closingMomentum =
            owner < afterCount ? after.momentumKilogramMetersPerSecond[owner] : world::Vector3Double{};
        detail::accumulateDifference(totals.internalEnergy, openingEnergy, closingEnergy);
        detail::accumulateVectorDifference(totals.momentum, openingMomentum, closingMomentum);
    }
    const auto beforeComponents =
        before ? std::span<const world::ComponentMass>{before->components} : std::span<const world::ComponentMass>{};
    accumulateComponents(totals, beforeComponents, after.components);
    return totals;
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
    if (const auto valid = validateMaterial(fields); !valid) {
        return std::unexpected(valid.error());
    }
    return finishMaterial(reduceMaterial(nullptr, fields), fields.extents.size());
} catch (const std::bad_alloc&) {
    return std::unexpected("Insufficient memory for the S01 material reading");
} catch (const std::length_error&) {
    return std::unexpected("Too many S01 components for the material reading");
}

std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const world::MaterialFields& before, const world::MaterialFields& after) noexcept try {
    if (const auto valid = validateMaterial(before); !valid) {
        return std::unexpected(valid.error());
    }
    if (const auto valid = validateMaterial(after); !valid) {
        return std::unexpected(valid.error());
    }
    auto material = finishMaterial(reduceMaterial(&before, after), after.extents.size());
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
