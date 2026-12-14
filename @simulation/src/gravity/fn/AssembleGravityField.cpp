#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::gravity {
namespace {
// Validate ranges before asking S01 for spans. Spatial overlap remains the responsibility of makeMatterView.
bool validColumns(const world::MaterialFields& fields) {
    const auto count = fields.extents.size();
    return count <= std::numeric_limits<std::uint32_t>::max() && fields.componentOffsets.size() == count + 1 &&
           fields.componentOffsets.front() == 0 && fields.componentOffsets.back() == fields.components.size() &&
           std::ranges::is_sorted(fields.componentOffsets) && fields.internalEnergyJoules.size() == count &&
           fields.momentumKilogramMetersPerSecond.size() == count;
}

std::expected<double, std::string> sourceMassKilograms(const world::MaterialFields& fields, std::size_t point) {
    const auto mixture = world::pointComponents(fields, point);
    for (std::size_t index = 0; index < mixture.size(); ++index) {
        const auto component = mixture[index];
        if (!std::isfinite(component.kilograms) || component.kilograms < 0 ||
            (index > 0 && component.component <= mixture[index - 1].component)) {
            return std::unexpected("invalid mass or component order");
        }
    }
    const auto mass = world::componentMassKilograms(mixture);
    if (!std::isfinite(mass) || mass <= 0) {
        return std::unexpected("expected positive finite mass in kilograms");
    }
    const auto& extent = fields.extents[point];
    const auto volume = world::materialVolumeCubicMeters(extent);
    if (!std::isfinite(volume) || volume <= 0 || !std::isfinite(mass / volume) || mass / volume <= 0) {
        return std::unexpected("invalid source volume or density");
    }
    return mass;
}
} // namespace

std::expected<GravityView, std::string> assembleGravityField(std::shared_ptr<const world::MaterialFields> fields) try {
    if (!fields) {
        return std::unexpected("no material fields for gravity");
    }
    if (std::ranges::contains(fields->fieldGradients, world::MaterialFieldQuantity::componentMass,
                              &world::MaterialFieldGradient::quantity)) {
        return std::unexpected("S05 gravity requires uniform mass density within every source tetrahedron");
    }
    if (!validColumns(*fields)) {
        return std::unexpected("inconsistent material columns for gravity");
    }
    std::vector<double> massesKilograms;
    massesKilograms.reserve(fields->extents.size());
    for (std::size_t point = 0; point < fields->extents.size(); ++point) {
        const auto mass = sourceMassKilograms(*fields, point);
        if (!mass) {
            return std::unexpected("gravity source " + std::to_string(point) + ": " + mass.error());
        }
        massesKilograms.push_back(*mass);
    }
    return GravityView{new GravityField(std::move(fields), std::move(massesKilograms))};
} catch (const std::bad_alloc&) {
    return std::unexpected("gravity field allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("gravity field exceeds storage capacity");
}
} // namespace derivean::simulation::gravity
