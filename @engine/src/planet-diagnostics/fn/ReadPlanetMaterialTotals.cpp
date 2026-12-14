#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "planet-diagnostics/fn/EndpointSum.hpp"
#include "planet-diagnostics/fn/ReadHomogeneousMotion.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include <cmath>
#include <exception>
#include <map>
#include <new>
#include <stdexcept>
#include <utility>

namespace derivean::engine::planetDiagnostics {
namespace {
template <typename Sum> struct MaterialReduction {
    std::map<std::uint32_t, Sum> componentMasses;
    Sum mass;
    Sum internalEnergy;
    detail::VectorSum<Sum> momentum;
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

template <typename Sum>
void accumulateMaterial(MaterialReduction<Sum>& totals, const world::MaterialFields& fields, double sign) {
    using world::accumulate;
    for (const auto& component : fields.components) {
        accumulate(totals.componentMasses[component.component], sign * component.kilograms);
        accumulate(totals.mass, sign * component.kilograms);
    }
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        accumulate(totals.internalEnergy, sign * fields.internalEnergyJoules[owner]);
        detail::accumulateVector(totals.momentum, fields.momentumKilogramMetersPerSecond[owner], sign);
    }
}

template <typename Sum>
std::expected<PlanetMaterialTotals, std::string_view> finishMaterial(const MaterialReduction<Sum>& sums,
                                                                     std::size_t ownerCount) {
    using world::combined;
    PlanetMaterialTotals result{
        ownerCount, {}, combined(sums.mass), combined(sums.internalEnergy), detail::combinedVector(sums.momentum)};
    if (!std::isfinite(result.massKilograms) || !std::isfinite(result.internalEnergyJoules) ||
        !world::finitePosition(result.momentumKilogramMetersPerSecond)) {
        return std::unexpected("The S01 material reduction is outside the representable range");
    }
    result.componentMasses.reserve(sums.componentMasses.size());
    for (const auto& [component, kilograms] : sums.componentMasses) {
        const double mass = combined(kilograms);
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
    MaterialReduction<world::CompensatedSum> sums;
    accumulateMaterial(sums, fields, 1);
    return finishMaterial(sums, fields.extents.size());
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
    MaterialReduction<detail::EndpointSum> sums;
    accumulateMaterial(sums, before, -1);
    accumulateMaterial(sums, after, 1);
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
} catch (const std::exception&) {
    return std::unexpected("Could not evaluate the exact S01 endpoint comparison");
}
} // namespace derivean::engine::planetDiagnostics
