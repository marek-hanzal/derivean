#include "DirectReading.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::engine::test::planetChecks {
double ironPercent(const world::MaterialFields& fields, std::uint32_t point, double massKilograms) {
    for (const auto& component : world::pointComponents(fields, point)) {
        if (component.component == simulation::thermodynamics::ironComponent) {
            return 100 * component.kilograms / massKilograms;
        }
    }
    return 0;
}

double liquidPercent(const simulation::thermodynamics::ThermodynamicState& state, double massKilograms) {
    double liquidKilograms = 0;
    for (const auto& phase : state.components) {
        liquidKilograms += phase.liquidMassKilograms;
    }
    return 100 * liquidKilograms / massKilograms;
}

void checkTracking(const planetRun::Snapshot& snapshot, const planetView::Selection& selection,
                   const planetView::Reading& reading) {
    const auto& fields = *snapshot.sample->matter->fields;
    const auto& origin = selection.materialOrigin.value();
    const auto point = origin.point;
    const auto& current = reading.trackedMaterial;
    require(origin.runIdentity == snapshot.runIdentity && origin.revision <= fields.revision &&
                origin.siteMeters == selection.positionMeters && point < fields.extents.size(),
            "a moving cut lost the selected run, site or original slot");
    const auto components = world::pointComponents(fields, point);
    if (!std::ranges::equal(components, origin.components)) {
        require(!current, "a refined child replaced the tracked parent");
        return;
    }
    const auto& volume = fields.extents[point];
    require(current && current->runIdentity == origin.runIdentity && current->revision == fields.revision &&
                current->point == point && current->siteMeters == origin.siteMeters &&
                current->components == origin.components && current->centroidMeters == world::volumeCentroid(volume) &&
                current->volumeCubicMeters == world::materialVolumeCubicMeters(volume) &&
                current->temperatureKelvin == snapshot.material.at(point).temperatureKelvin,
            "a moving cut lost its original owner or the current S01 geometry and S04 temperature");
}

// Go directly to the S01, S04 and S05 owners. No projection, inspector or control protocol participates.
planetView::Reading directReading(const planetRun::Snapshot& snapshot, const planetView::Selection& selection) {
    const auto& matter = snapshot.sample->matter;
    const auto& fields = matter->fields;
    const auto position = selection.positionMeters;
    const auto& mechanics = snapshot.mechanics;
    require(snapshot.reference.fields == fields && mechanics.field && mechanics.field->fields == fields,
            "CPU reference and gravity must belong to the queried inventory");
    planetView::Reading result{};
    result.positionMeters = position;
    result.reference = snapshot.reference;
    result.signedHeightMeters = world::signedHeightMeters(result.reference, position);
    result.gravity = checked(simulation::gravity::gravityAt(mechanics.field, position));
    result.gravityMetersPerSecondSquared =
        world::computeVectorLength(result.gravity.accelerationMetersPerSecondSquared);
    if (selection.surfaceRay && selection.anchorMeters == position) {
        const auto& ray = *selection.surfaceRay;
        auto hits = checked(world::readSurfaceRay(matter, ray.originMeters, ray.direction));
        require(hits.fields == fields && !hits.crossings.empty() && hits.crossings.front().positionMeters == position,
                "surface selection is not anchored to the first S01 crossing");
        result.material = world::pointProperties(*fields, hits.crossings.front().point);
        result.depthMeters = 0;
        result.crossings = std::move(hits.crossings);
    }
    if (!result.material) {
        const auto reading = checked(world::readPosition(matter, position));
        require(reading.fields == fields, "S01 position returned an unrelated revision");
        result.material = reading.material;
        result.depthMeters =
            checked(world::readRadialDepth(matter, result.reference, position, selection.centerDirection));
    }
    if (result.material) {
        const auto point = result.material->point;
        const auto kilograms = result.material->massKilograms;
        result.velocityMetersPerSecond =
            checked(world::sampleMaterialField(*fields, point, position)).velocityMetersPerSecond;
        if (snapshot.motion) {
            result.acceleration = snapshot.motion->acceleration.at(point);
            const auto& [pressure, gravity] = *result.acceleration;
            result.resultantMetersPerSecondSquared = world::Vector3Double{pressure.coordinateX + gravity.coordinateX,
                                                                          pressure.coordinateY + gravity.coordinateY,
                                                                          pressure.coordinateZ + gravity.coordinateZ};
        }
        result.state = snapshot.material.at(point);
        compare(result.state->densityKilogramsPerCubicMeter, result.material->densityKilogramsPerCubicMeter,
                "S04 and S01 density kg/m^3");
        compare(result.state->internalEnergyJoules, fields->internalEnergyJoules.at(point), "S04 and S01 internal J");
        result.ironMassPercent = ironPercent(*fields, point, kilograms);
        result.liquidMassPercent = liquidPercent(*result.state, kilograms);
        result.meanGravityMetersPerSecondSquared =
            world::computeVectorLength(mechanics.volumes.at(point).meanAccelerationMetersPerSecondSquared);
    }
    return result;
}
} // namespace derivean::engine::test::planetChecks
