#include "PlanetEvidence.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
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

std::array<world::Vector3Double, 2> planetSites(const planetRun::Snapshot& snapshot) {
    const auto& supports = snapshot.sample->matter->fields->extents;
    // Follow two interiors even when the previous world coordinates have become vacuum.
    return {world::volumeCentroid(supports.back()), world::volumeCentroid(supports.front())};
}
} // namespace

void observePlanet(FieldEvidence& evidence, const planetRun::Snapshot& snapshot) {
    const auto& [matter, time, continuation] = *snapshot.sample;
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(continuation)>, std::monostate>);
    observeTime(evidence, time);
    observeMatter(evidence, *matter);
    const auto& [gravityField, gravityByPoint, potentialEnergy] = snapshot.mechanics;
    const auto& [centerOfMass, radius, surfaceSource] = snapshot.reference;
    require(snapshot.material.belongsTo(matter->fields) && gravityField && surfaceSource == matter->fields,
            "restored S04, S05 or surface sources do not own this S01 revision");
    const auto& [gravitySource, masses] = *gravityField;
    const auto count = matter->fields->extents.size();
    require(gravitySource == matter->fields && snapshot.material.size() == count &&
                snapshot.layerByPoint.size() == count && gravityByPoint.size() == count && masses.size() == count,
            "incomplete, unrelated or misaligned physical columns");
    require(snapshot.hasBoundMotion() && snapshot.motion->acceleration.size() == count,
            "missing instantaneous accelerations for the confirmed inventory");
    evidence.field("initialPointCount", "regions", snapshot.initialPointCount);
    evidence.field("initializationVersion", "version", snapshot.version);
    evidence.vector("surface.centerOfMass", "m", centerOfMass);
    evidence.field("surface.radius", "m", radius);
    evidence.field("balance.gravitationalEnergy", "J", potentialEnergy);
    for (std::size_t region = 0; region < count; ++region) {
        evidence.region = region;
        evidence.field("material.layer", "index", snapshot.layerByPoint[region]);
        observeMaterial(evidence, snapshot.material.at(region));
        const auto& [pressure, gravity] = snapshot.motion->acceleration[region];
        evidence.vector("motion.pressureAcceleration", "m/s^2", pressure);
        evidence.vector("motion.gravityAcceleration", "m/s^2", gravity);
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

void observePlanetOwnership(FieldEvidence& evidence, const planetRun::Snapshot& snapshot, bool reverse) {
    const auto& matter = snapshot.sample->matter;
    const auto positions = planetSites(snapshot);
    std::array<world::PointReading, 2> points;
    for (std::size_t visit = 0; visit < points.size(); ++visit) {
        const auto site = reverse ? points.size() - visit - 1 : visit;
        points[site] = planetChecks::checked(world::readPosition(matter, positions[site]));
    }
    for (const auto& point : points) {
        require(point.fields == matter->fields && point.material && point.sample,
                "replay site lost its occupied material or points at stale matter");
        const auto owner = point.material->point;
        evidence.vector("ownership.position", "m", point.positionMeters);
        evidence.field("ownership.point", "index", owner);
        evidence.field("ownership.layer", "index", snapshot.layerByPoint.at(owner));
        evidence.field("ownership.energyDensity", "J/m^3", point.sample->internalEnergyJoulesPerCubicMeter);
        evidence.field("ownership.density", "kg/m^3", point.sample->densityKilogramsPerCubicMeter);
    }
    require(points.front().material->point == matter->fields->extents.size() - 1 && points.back().material->point == 0,
            "replay centroid resolved to the wrong moving owner");
}

void observePlanetSites(FieldEvidence& evidence, const planetRun::Snapshot& snapshot, bool reverse) {
    constexpr std::array halfWidthsMeters{100'000.0, 500'000.0};
    const auto lastOwner = snapshot.sample->matter->fields->extents.size() - 1;
    const auto positions = planetSites(snapshot);
    const planetView::Source source{snapshot};
    std::array<planetView::Reading, positions.size()> readings;
    for (std::size_t visit = 0; visit < readings.size(); ++visit) {
        const auto site = reverse ? readings.size() - visit - 1 : visit;
        readings[site] = planetChecks::checked(planetView::inspect(source, {positions[site]}, halfWidthsMeters));
    }
    for (const auto& reading : readings) {
        require(reading.material && reading.state && reading.depthMeters &&
                    reading.neighborhoods.size() == halfWidthsMeters.size(),
                "planet replay lost an occupied point or one of its two neighborhoods");
        require(reading.velocityMetersPerSecond && reading.acceleration && reading.resultantMetersPerSecondSquared,
                "planet replay lost its motion reading");
        evidence.vector("site.velocity", "m/s", *reading.velocityMetersPerSecond);
        evidence.vector("site.pressureAcceleration", "m/s^2", reading.acceleration->pressureMetersPerSecondSquared);
        evidence.vector("site.gravityAcceleration", "m/s^2", reading.acceleration->gravityMetersPerSecondSquared);
        evidence.vector("site.resultant", "m/s^2", *reading.resultantMetersPerSecondSquared);
        evidence.vector("site.position", "m", reading.positionMeters);
        evidence.field("site.owner", "index", reading.material->point);
        evidence.field("site.layer", "index", snapshot.layerByPoint.at(reading.material->point));
        evidence.field("site.depth", "m", *reading.depthMeters);
        evidence.field("site.gravityPotential", "J/kg", reading.gravity.potentialJoulesPerKilogram);
        evidence.vector("site.gravity", "m/s^2", reading.gravity.accelerationMetersPerSecondSquared);
        observeMaterial(evidence, *reading.state);
        for (const auto& neighborhood : reading.neighborhoods) {
            const auto& volume = neighborhood.volume;
            require(volume.fields == snapshot.sample->matter->fields && neighborhood.massWeightedTemperatureKelvin &&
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
    require(readings.front().material->point == lastOwner && readings.back().material->point == 0,
            "planet replay failed to sample the first and last moving owners");
}
} // namespace derivean::engine::test::planetRestart
