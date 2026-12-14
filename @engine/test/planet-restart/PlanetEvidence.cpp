#include "PlanetEvidence.hpp"
#include <type_traits>

namespace derivean::engine::test::planetRestart {
namespace {
void observeMaterial(FieldEvidence& evidence, const simulation::thermodynamics::ThermodynamicState& state) {
    evidence.field("material.purpose", "enum", static_cast<int>(state.purpose));
    evidence.field("material.pressure", "Pa", state.pressurePascals);
    evidence.field("material.temperature", "K", state.temperatureKelvin);
    evidence.field("material.density", "kg/m^3", state.densityKilogramsPerCubicMeter);
    evidence.field("material.volume", "m^3", state.volumeCubicMeters);
    evidence.field("material.energy", "J", state.internalEnergyJoules);
    evidence.field("material.specificEntropy", "J/(kg K)", state.specificEntropyJoulesPerKilogramKelvin);
    evidence.field("material.components.size", "entries", state.components.size());
    for (const auto& component : state.components) {
        evidence.member = component.component;
        evidence.field("material.component", "key", component.component);
        evidence.field("material.solidMass", "kg", component.solidMassKilograms);
        evidence.field("material.liquidMass", "kg", component.liquidMassKilograms);
        evidence.field("material.solidVolume", "m^3", component.solidVolumeCubicMeters);
        evidence.field("material.liquidVolume", "m^3", component.liquidVolumeCubicMeters);
        evidence.field("material.specificInternalEnergy", "J/kg", component.specificInternalEnergyJoulesPerKilogram);
    }
    evidence.member = 0;
}
} // namespace

void observePlanet(FieldEvidence& evidence, const planetRun::Snapshot& snapshot) {
    const auto& [matter, time, continuation] = *snapshot.sample;
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(continuation)>, std::monostate>);
    observeTime(evidence, time);
    observeMatter(evidence, *matter);
    const auto& mechanics = snapshot.mechanics;
    require(snapshot.material.belongsTo(matter->fields) && mechanics.field &&
                mechanics.field->fields == matter->fields && snapshot.reference.fields == matter->fields,
            "restored S04, S05 or surface sources do not own this S01 revision");
    const auto count = matter->fields->extents.size();
    require(snapshot.material.size() == count && snapshot.layerByPoint.size() == count &&
                mechanics.volumes.size() == count && mechanics.field->massesKilograms.size() == count,
            "incomplete or misaligned physical columns");
    evidence.field("initializationVersion", "version", snapshot.version);
    evidence.vector("surface.centerOfMass", "m", snapshot.reference.centerOfMassMeters);
    evidence.field("surface.radius", "m", snapshot.reference.radiusMeters);
    evidence.field("balance.gravitationalEnergy", "J", mechanics.potentialEnergyJoules);
    for (std::size_t region = 0; region < count; ++region) {
        evidence.region = region;
        evidence.field("material.layer", "index", snapshot.layerByPoint[region]);
        observeMaterial(evidence, snapshot.material.at(region));
        const auto& gravity = mechanics.volumes[region];
        evidence.field("gravity.sourceMass", "kg", mechanics.field->massesKilograms[region]);
        evidence.vector("gravity.centroid", "m", gravity.centroidMeters);
        evidence.vector("gravity.acceleration", "m/s^2", gravity.meanAccelerationMetersPerSecondSquared);
        evidence.vector("gravity.force", "N", gravity.forceNewtons);
        evidence.vector("gravity.torque", "N m", gravity.torqueAboutCentroidNewtonMeters);
        evidence.field("gravity.selfEnergy", "J", gravity.selfEnergyJoules);
    }
}
} // namespace derivean::engine::test::planetRestart
