#include "PlanetEvidence.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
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
    const auto& [identity, sample, material, mechanics, layerByPoint, surface, initializationVersion,
                 initialPointCount] = snapshot;
    const auto& [matter, time, continuation] = *sample;
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(continuation)>, std::monostate>);
    observeTime(evidence, time);
    // Restoration chooses a spatial index budget for its actual count. Compare the inventory and physical
    // reads separately from index buckets and capacities.
    observeMatter(evidence, *matter, false);
    const auto& [gravityField, gravityByPoint, potentialEnergy] = mechanics;
    const auto& [centerOfMass, radius, surfaceSource] = surface;
    require(material.belongsTo(matter->fields) && gravityField && surfaceSource == matter->fields,
            "restored S04, S05 or surface sources do not own this S01 revision");
    const auto& [gravitySource, masses] = *gravityField;
    const auto count = matter->fields->extents.size();
    require(gravitySource == matter->fields && material.size() == count && layerByPoint.size() == count &&
                gravityByPoint.size() == count && masses.size() == count,
            "incomplete, unrelated or misaligned physical columns");
    evidence.field("initialPointCount", "regions", initialPointCount);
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

void observePlanetSites(FieldEvidence& evidence, const planetRun::Snapshot& snapshot, bool reverse) {
    constexpr std::array halfWidthsMeters{100'000.0, 500'000.0};
    const auto& matter = snapshot.sample->matter;
    const auto fineOwner = matter->fields->extents.size() - 1;
    const std::array positions{world::volumeCentroid(matter->fields->extents.at(fineOwner)),
                               world::Vector3Double{2'496'000, -1'872'000, -2'340'000}};
    const planetView::Source source{matter, snapshot.material, snapshot.mechanics, snapshot.reference};
    std::array<planetView::Reading, positions.size()> readings;
    for (std::size_t visit = 0; visit < readings.size(); ++visit) {
        const auto site = reverse ? readings.size() - visit - 1 : visit;
        readings[site] = planetChecks::checked(planetView::inspect(source, {positions[site]}, halfWidthsMeters));
    }
    for (const auto& reading : readings) {
        require(reading.material && reading.state && reading.depthMeters &&
                    reading.neighborhoods.size() == halfWidthsMeters.size(),
                "planet replay lost an occupied point or one of its two neighborhoods");
        evidence.vector("site.position", "m", reading.positionMeters);
        evidence.field("site.owner", "index", reading.material->point);
        evidence.field("site.layer", "index", snapshot.layerByPoint.at(reading.material->point));
        evidence.field("site.depth", "m", *reading.depthMeters);
        evidence.field("site.gravityPotential", "J/kg", reading.gravity.potentialJoulesPerKilogram);
        evidence.vector("site.gravity", "m/s^2", reading.gravity.accelerationMetersPerSecondSquared);
        observeMaterial(evidence, *reading.state);
        for (const auto& neighborhood : reading.neighborhoods) {
            const auto& volume = neighborhood.volume;
            require(volume.fields == matter->fields && neighborhood.massWeightedTemperatureKelvin &&
                        neighborhood.occupiedVolumeWeightedPressurePascals && neighborhood.liquidMassKilograms,
                    "restored neighborhood returned stale or incomplete physical data");
            evidence.field("site.halfWidth", "m", neighborhood.halfWidthMeters);
            evidence.field("site.occupiedVolume", "m^3", volume.occupiedCubicMeters);
            evidence.field("site.energyIntegral", "J", volume.internalEnergyJoules);
            evidence.field("site.meanTemperature", "K", *neighborhood.massWeightedTemperatureKelvin);
            evidence.field("site.meanPressure", "Pa", *neighborhood.occupiedVolumeWeightedPressurePascals);
            evidence.field("site.liquidMass", "kg", *neighborhood.liquidMassKilograms);
            evidence.field("site.components", "entries", volume.components.size());
            for (const auto& [component, kilograms] : volume.components) {
                evidence.field("site.component", "key", component);
                evidence.field("site.componentMass", "kg", kilograms);
            }
        }
    }
    require(readings.front().material->point == fineOwner && readings.back().material->point != fineOwner,
            "planet replay failed to sample a fine owner and a distinct distant owner");
}
} // namespace derivean::engine::test::planetRestart
