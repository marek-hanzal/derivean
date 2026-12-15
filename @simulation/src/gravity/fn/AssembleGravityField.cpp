#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::gravity {
namespace {

struct SourceProperties {
    double massKilograms;
    world::Vector3Double centroidMeters;
    double equivalentRadiusMeters;
};

[[nodiscard]] bool validColumns(const world::MaterialFields& fields) noexcept {
    const std::size_t count = fields.volumeCubicMeters.size();
    return count <= std::numeric_limits<std::uint32_t>::max() && fields.centroidMeters.size() == count &&
           fields.componentOffsets.size() == count + 1U && fields.componentOffsets.front() == 0U &&
           fields.componentOffsets.back() == fields.components.size() &&
           std::ranges::is_sorted(fields.componentOffsets) && fields.internalEnergyJoules.size() == count &&
           fields.momentumKilogramMetersPerSecond.size() == count;
}

[[nodiscard]] std::expected<SourceProperties, std::string> measureSource(const world::MaterialFields& fields,
                                                                         std::size_t cellIndex) {
    const auto mixture = world::componentsAt(fields, cellIndex);
    for (std::size_t index = 0U; index < mixture.size(); ++index) {
        const auto component = mixture[index];
        if (!std::isfinite(component.kilograms) || component.kilograms < 0.0 ||
            (index > 0U && component.component <= mixture[index - 1U].component)) {
            return std::unexpected("invalid mass or component order");
        }
    }
    const double massKilograms = world::componentMassKilograms(mixture);
    if (!std::isfinite(massKilograms) || !(massKilograms > 0.0)) {
        return std::unexpected("expected positive finite mass in kilograms");
    }
    const double volumeCubicMeters = fields.volumeCubicMeters[cellIndex];
    if (!std::isfinite(volumeCubicMeters) || !(volumeCubicMeters > 0.0) ||
        !std::isfinite(massKilograms / volumeCubicMeters) || !(massKilograms / volumeCubicMeters > 0.0)) {
        return std::unexpected("invalid source volume or density");
    }
    const world::Vector3Double centroidMeters = fields.centroidMeters[cellIndex];
    const double equivalentRadiusMeters = equivalentSphereRadiusMeters(volumeCubicMeters);
    if (!world::finitePosition(centroidMeters) || !std::isfinite(equivalentRadiusMeters) ||
        !(equivalentRadiusMeters > 0.0)) {
        return std::unexpected("invalid source centroid or equivalent sphere radius");
    }
    return SourceProperties{massKilograms, centroidMeters, equivalentRadiusMeters};
}

} // namespace

std::expected<GravityView, std::string> assembleGravityField(std::shared_ptr<const world::MaterialFields> fields) try {
    if (!fields) {
        return std::unexpected("no material fields for gravity");
    }
    if (!validColumns(*fields)) {
        return std::unexpected("inconsistent material columns for gravity");
    }

    const std::size_t count = fields->volumeCubicMeters.size();
    std::vector<double> massesKilograms;
    std::vector<world::Vector3Double> centroidsMeters;
    std::vector<double> equivalentRadiiMeters;
    massesKilograms.reserve(count);
    centroidsMeters.reserve(count);
    equivalentRadiiMeters.reserve(count);

    for (std::size_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
        const auto source = measureSource(*fields, cellIndex);
        if (!source) {
            return std::unexpected("gravity source " + std::to_string(cellIndex) + ": " + source.error());
        }
        massesKilograms.push_back(source->massKilograms);
        centroidsMeters.push_back(source->centroidMeters);
        equivalentRadiiMeters.push_back(source->equivalentRadiusMeters);
    }

    BarnesHutTree accelerationTree;
    if (count > directSummationVolumeLimit) {
        auto built = buildBarnesHutTree(centroidsMeters, massesKilograms, equivalentRadiiMeters);
        if (!built) {
            return std::unexpected("gravity tree: " + built.error());
        }
        accelerationTree = std::move(*built);
    }

    return GravityView{new GravityField(std::move(fields), std::move(massesKilograms), std::move(centroidsMeters),
                                        std::move(equivalentRadiiMeters), std::move(accelerationTree))};
} catch (const std::bad_alloc&) {
    return std::unexpected("gravity field allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("gravity field exceeds storage capacity");
}

} // namespace derivean::simulation::gravity
