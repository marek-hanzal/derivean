#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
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

// Validate ranges before asking S01 for spans. Spatial overlap remains the responsibility of makeMatterView.
bool validColumns(const world::MaterialFields& fields) {
    const auto count = fields.extents.size();
    return count <= std::numeric_limits<std::uint32_t>::max() && fields.componentOffsets.size() == count + 1 &&
           fields.componentOffsets.front() == 0 && fields.componentOffsets.back() == fields.components.size() &&
           std::ranges::is_sorted(fields.componentOffsets) && fields.internalEnergyJoules.size() == count &&
           fields.momentumKilogramMetersPerSecond.size() == count;
}

std::expected<SourceProperties, std::string> measureSource(const world::MaterialFields& fields, std::size_t point) {
    const auto mixture = world::pointComponents(fields, point);
    for (std::size_t index = 0; index < mixture.size(); ++index) {
        const auto component = mixture[index];
        if (!std::isfinite(component.kilograms) || component.kilograms < 0.0 ||
            (index > 0 && component.component <= mixture[index - 1].component)) {
            return std::unexpected("invalid mass or component order");
        }
    }
    const double massKilograms = world::componentMassKilograms(mixture);
    if (!std::isfinite(massKilograms) || !(massKilograms > 0.0)) {
        return std::unexpected("expected positive finite mass in kilograms");
    }
    const auto& extent = fields.extents[point];
    const double volumeCubicMeters = world::materialVolumeCubicMeters(extent);
    if (!std::isfinite(volumeCubicMeters) || !(volumeCubicMeters > 0.0) ||
        !std::isfinite(massKilograms / volumeCubicMeters) || !(massKilograms / volumeCubicMeters > 0.0)) {
        return std::unexpected("invalid source volume or density");
    }
    const world::Vector3Double centroidMeters = world::volumeCentroid(extent);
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
    if (!world::hasOnlyNonMassGradients(fields->fieldGradients)) {
        return std::unexpected("S05 gravity requires uniform mass density within every source tetrahedron");
    }
    if (!validColumns(*fields)) {
        return std::unexpected("inconsistent material columns for gravity");
    }

    const std::size_t count = fields->extents.size();
    std::vector<double> massesKilograms;
    std::vector<world::Vector3Double> centroidsMeters;
    std::vector<double> equivalentRadiiMeters;
    massesKilograms.reserve(count);
    centroidsMeters.reserve(count);
    equivalentRadiiMeters.reserve(count);

    for (std::size_t point = 0; point < count; ++point) {
        const auto source = measureSource(*fields, point);
        if (!source) {
            return std::unexpected("gravity source " + std::to_string(point) + ": " + source.error());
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
