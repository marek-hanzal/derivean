#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "planet-diagnostics/fn/ReadResolvedMotion.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"

#include <cmath>
#include <map>
#include <utility>

namespace derivean::engine::planetDiagnostics {
namespace {

struct MaterialReduction {
    std::map<std::uint32_t, world::CompensatedSum> componentMasses;
    world::CompensatedSum mass{};
    world::CompensatedSum internalEnergy{};
    detail::VectorSum<world::CompensatedSum> momentum{};
};

std::expected<void, std::string_view> validateMaterial(const world::MaterialFields& fields) {
    const std::size_t count = world::cellCount(fields);
    const auto& offsets = fields.componentOffsets;
    if (count == 0U || offsets.size() != count + 1U || offsets.front() != 0U ||
        offsets.back() != fields.components.size() || fields.internalEnergyJoules.size() != count ||
        fields.momentumKilogramMetersPerSecond.size() != count) {
        return std::unexpected("Incomplete material columns");
    }
    for (std::size_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
        if (offsets[cellIndex + 1U] <= offsets[cellIndex] || offsets[cellIndex + 1U] > fields.components.size() ||
            !std::isfinite(fields.internalEnergyJoules[cellIndex]) ||
            !world::finitePosition(fields.momentumKilogramMetersPerSecond[cellIndex])) {
            return std::unexpected("Invalid material cell");
        }
    }
    for (const auto& component : fields.components) {
        if (!std::isfinite(component.kilograms) || component.kilograms < 0.0) {
            return std::unexpected("Invalid component mass");
        }
    }
    return {};
}

void accumulateMaterial(MaterialReduction& totals, const world::MaterialFields& fields, double sign) {
    for (const auto& component : fields.components) {
        world::accumulate(totals.componentMasses[component.component], sign * component.kilograms);
        world::accumulate(totals.mass, sign * component.kilograms);
    }
    for (double energy : fields.internalEnergyJoules) {
        world::accumulate(totals.internalEnergy, sign * energy);
    }
    for (const auto& momentum : fields.momentumKilogramMetersPerSecond) {
        detail::accumulateVector(totals.momentum, momentum, sign);
    }
}

} // namespace

std::expected<PlanetMaterialTotals, std::string_view> readPlanetMaterialTotals(
    const world::MaterialFields& fields) try {
    if (auto valid = validateMaterial(fields); !valid) {
        return std::unexpected(valid.error());
    }
    MaterialReduction totals{};
    accumulateMaterial(totals, fields, 1.0);
    std::vector<world::ComponentMass> components;
    components.reserve(totals.componentMasses.size());
    for (const auto& [key, sum] : totals.componentMasses) {
        const double value = world::combined(sum);
        if (!std::isfinite(value)) {
            return std::unexpected("Component mass total exceeds the representable range");
        }
        components.push_back({key, value});
    }
    const double totalMass = world::combined(totals.mass);
    const double totalEnergy = world::combined(totals.internalEnergy);
    const world::Vector3Double totalMomentum = detail::combinedVector(totals.momentum);
    if (!(totalMass > 0.0) || !std::isfinite(totalMass) || !std::isfinite(totalEnergy) ||
        !world::finitePosition(totalMomentum)) {
        return std::unexpected("Material totals exceed the representable range");
    }
    return PlanetMaterialTotals{world::cellCount(fields), std::move(components), totalMass, totalEnergy, totalMomentum};
} catch (...) {
    return std::unexpected("Failed to summarize material totals");
}

std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const world::MaterialFields& before, const world::MaterialFields& after) noexcept try {
    if (auto valid = validateMaterial(before); !valid) {
        return std::unexpected(valid.error());
    }
    if (auto valid = validateMaterial(after); !valid) {
        return std::unexpected(valid.error());
    }
    auto motion = detail::readResolvedMotion(after, &before);
    if (!motion) {
        return std::unexpected(motion.error());
    }
    MaterialReduction delta{};
    accumulateMaterial(delta, before, -1.0);
    accumulateMaterial(delta, after, 1.0);
    std::vector<world::ComponentMass> components;
    components.reserve(delta.componentMasses.size());
    for (const auto& [key, sum] : delta.componentMasses) {
        components.push_back({key, world::combined(sum)});
    }
    return PlanetMaterialChange{std::move(components), world::combined(delta.internalEnergy),
                                detail::combinedVector(delta.momentum), *motion};
} catch (...) {
    return std::unexpected("Failed to compare material endpoints");
}

} // namespace derivean::engine::planetDiagnostics
