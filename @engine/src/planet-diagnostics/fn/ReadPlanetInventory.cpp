#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "matter/fn/MaterialFields.hpp"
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
    const std::size_t count = world::cellCount(*fields);
    if (count == 0U) {
        return std::unexpected("Gravitational potential requires occupied material");
    }
    if (!mechanics.field || mechanics.field->fields != fields || mechanics.volumes.size() != count ||
        mechanics.field->massesKilograms.size() != count) {
        return std::unexpected("Gravity column does not belong to the committed inventory");
    }
    const double energy = mechanics.potentialEnergyJoules;
    if (!(energy < 0.0) || !std::isfinite(energy)) {
        return std::unexpected("Gravitational potential is outside the representable range");
    }
    return energy;
}

} // namespace

PlanetInventory readPlanetInventory(const planetRun::Snapshot& snapshot) {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields) {
        const std::unexpected<std::string_view> unavailable{"Missing committed material sample"};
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
    auto thermodynamics = detail::readPlanetThermodynamics(snapshot, material->massKilograms);
    return {std::move(material), motion, motion, thermodynamics, potentialEnergy};
}

} // namespace derivean::engine::planetDiagnostics
