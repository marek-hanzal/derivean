#include "PlanetEvidence.hpp"
#include <type_traits>

namespace derivean::engine::test::planetRestart {
namespace {
void observeMaterial(FieldEvidence& evidence, const simulation::thermodynamics::ThermodynamicState& state) {
    const auto& [purpose, pressure, temperature, density, volume, energy, entropy, components] = state;
    evidence.field("material.purpose", "enum", static_cast<int>(purpose));
    evidence.field("material.pressure", "Pa", pressure);
    evidence.field("material.temperature", "K", temperature);
    evidence.field("material.density", "kg/m^3", density);
    evidence.field("material.volume", "m^3", volume);
    evidence.field("material.energy", "J", energy);
    evidence.field("material.specificEntropy", "J/(kg K)", entropy);
    evidence.field("material.components.size", "entries", components.size());
    for (const auto& [component, solidMass, liquidMass, solidVolume, liquidVolume, specificInternalEnergy] :
         components) {
        evidence.member = component;
        evidence.field("material.component", "key", component);
        evidence.field("material.solidMass", "kg", solidMass);
        evidence.field("material.liquidMass", "kg", liquidMass);
        evidence.field("material.solidVolume", "m^3", solidVolume);
        evidence.field("material.liquidVolume", "m^3", liquidVolume);
        evidence.field("material.specificInternalEnergy", "J/kg", specificInternalEnergy);
    }
    evidence.member = 0;
}
} // namespace

void observePlanet(FieldEvidence& evidence, const planetRun::Snapshot& snapshot) {
    const auto& [identity, sample, material, mechanics, layerByPoint, surface, initializationVersion] = snapshot;
    const auto& [matter, time, continuation] = *sample;
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(continuation)>, std::monostate>);
    observeTime(evidence, time);
    observeMatter(evidence, *matter);
    const auto& [gravityField, gravityByPoint, potentialEnergy] = mechanics;
    const auto& [centerOfMass, radius, surfaceSource] = surface;
    require(material.belongsTo(matter->fields) && gravityField && surfaceSource == matter->fields,
            "restored S04, S05 or surface sources do not own this S01 revision");
    const auto& [gravitySource, masses] = *gravityField;
    const auto count = matter->fields->extents.size();
    require(gravitySource == matter->fields && material.size() == count && layerByPoint.size() == count &&
                gravityByPoint.size() == count && masses.size() == count,
            "incomplete, unrelated or misaligned physical columns");
    evidence.field("initializationVersion", "version", initializationVersion);
    evidence.vector("surface.centerOfMass", "m", centerOfMass);
    evidence.field("surface.radius", "m", radius);
    evidence.field("balance.gravitationalEnergy", "J", potentialEnergy);
    for (std::size_t region = 0; region < count; ++region) {
        evidence.region = region;
        evidence.field("material.layer", "index", layerByPoint[region]);
        observeMaterial(evidence, material.at(region));
        const auto& [centroid, acceleration, force, torque, selfEnergy] = gravityByPoint[region];
        evidence.field("gravity.sourceMass", "kg", masses[region]);
        evidence.vector("gravity.centroid", "m", centroid);
        evidence.vector("gravity.acceleration", "m/s^2", acceleration);
        evidence.vector("gravity.force", "N", force);
        evidence.vector("gravity.torque", "N m", torque);
        evidence.field("gravity.selfEnergy", "J", selfEnergy);
    }
    evidence.region = 0;
}
} // namespace derivean::engine::test::planetRestart
