#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"
#include "planet-diagnostics/fn/ReadResolvedMotion.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include <cmath>
#include <utility>

namespace derivean::engine::planetDiagnostics {
namespace {
std::expected<double, std::string_view> readPotentialEnergy(
    const simulation::gravity::GravityMechanics& mechanics,
    const std::shared_ptr<const world::MaterialFields>& fields) {
    if (fields->extents.empty()) {
        return std::unexpected("S05 gravitational potential requires occupied S01 material");
    }
    if (!mechanics.field || mechanics.field->fields != fields || mechanics.volumes.size() != fields->extents.size() ||
        mechanics.field->massesKilograms.size() != fields->extents.size()) {
        return std::unexpected("S05 gravity column does not belong to the committed S01 inventory");
    }
    const double energy = mechanics.potentialEnergyJoules;
    if (!(energy < 0) || !std::isfinite(energy)) {
        return std::unexpected("S05 gravitational potential is outside the representable range");
    }
    return energy;
}
} // namespace

PlanetInventory readPlanetInventory(const planetRun::Snapshot& snapshot) {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields) {
        const std::unexpected<std::string_view> unavailable{"Missing committed S01 material sample"};
        return {unavailable, unavailable, unavailable, unavailable, unavailable};
    }
    const auto& fields = snapshot.sample->matter->fields;
    auto potentialEnergy = readPotentialEnergy(snapshot.mechanics, fields);
    auto material = readPlanetMaterialTotals(*fields);
    if (!material) {
        const std::unexpected unavailable{material.error()};
        return {unavailable, unavailable, unavailable, unavailable, potentialEnergy};
    }

    const auto motion = detail::readResolvedMotion(*fields);
    auto homogeneous = motion;
    if (world::hasMaterialFieldGradients(*fields)) {
        homogeneous = std::unexpected("Homogeneous motion reading requires material without spatial gradients");
    }
    auto thermodynamics = detail::readPlanetThermodynamics(snapshot, material->massKilograms);
    return {std::move(material), motion, homogeneous, thermodynamics, potentialEnergy};
}
} // namespace derivean::engine::planetDiagnostics
