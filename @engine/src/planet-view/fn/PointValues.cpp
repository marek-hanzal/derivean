#include "planet-view/fn/PointValues.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::engine::planetView {
Source::Source(const planetRun::Snapshot& snapshot)
    : Source(snapshot.sample ? snapshot.sample->matter : nullptr, snapshot.material, snapshot.mechanics,
             snapshot.reference) {
    unboundMotion = snapshot.motion && !snapshot.hasBoundMotion();
    report = unboundMotion ? nullptr : snapshot.motion.get();
    identity = snapshot.runIdentity;
}

std::expected<void, std::string> validateSource(const Source& source) {
    if (!source.matter || !source.matter->fields || source.matter->fields->extents.empty()) {
        return std::unexpected("planet view requires committed matter");
    }
    const auto& fields = source.matter->fields;
    if (simulation::thermal::hasThermodynamicFieldGradients(fields->fieldGradients)) {
        return std::unexpected(
            "Planet inspection and projection require uniform component and internal energy densities");
    }
    const auto count = fields->extents.size();
    if (source.reference.fields != fields || !world::finitePosition(source.reference.centerOfMassMeters) ||
        !(source.reference.radiusMeters > 0) || !std::isfinite(source.reference.radiusMeters)) {
        return std::unexpected("missing or unrelated surface reference");
    }
    const auto& mechanics = source.mechanics;
    if (!mechanics.field || mechanics.field->fields != fields || mechanics.field->massesKilograms.size() != count ||
        mechanics.volumes.size() != count) {
        return std::unexpected("missing or unrelated gravity measurements");
    }
    if (source.hasUnboundMaterial() || (!source.material.empty() && source.material.size() != count)) {
        return std::unexpected("missing or unrelated thermodynamic measurements");
    }
    if (source.hasUnboundMotion()) {
        return std::unexpected("planet motion does not belong to this committed sample");
    }
    if (source.motion() && source.motion()->acceleration.size() != count) {
        return std::unexpected("planet motion needs one acceleration per committed volume");
    }
    return {};
}

Scale scaleFor(Layer layer) {
    switch (layer) {
    case Layer::iron:
        return {layer, 29.75, 30.25, "%"};
    case Layer::temperature:
        return {layer, 3000, 5200, "K"};
    case Layer::pressure:
        return {layer, 0, 160e9, "Pa"};
    case Layer::density:
        return {layer, 3500, 6500, "kg/m³"};
    case Layer::liquid:
        return {layer, 0, 100, "%"};
    case Layer::gravity:
    case Layer::pressureAcceleration:
    case Layer::gravityAcceleration:
    case Layer::resultantAcceleration:
        return {layer, 0, 10, "m/s²"};
    case Layer::speed:
        return {layer, 0, 1000, "m/s"};
    }
    throw std::invalid_argument("unknown planet layer");
}

double pointValue(const Source& source, std::size_t point, Layer layer) {
    const auto& masses = source.mechanics.field->massesKilograms;
    switch (layer) {
    case Layer::iron: {
        const auto components = world::pointComponents(*source.matter->fields, point);
        const auto iron =
            std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
        return iron == components.end() ? 0 : 100 * (iron->kilograms / masses[point]);
    }
    case Layer::temperature:
        return source.material[point].temperatureKelvin;
    case Layer::pressure:
        return source.material[point].pressurePascals;
    case Layer::density:
        return source.material[point].densityKilogramsPerCubicMeter;
    case Layer::liquid: {
        world::CompensatedSum liquid;
        for (const auto& phases : source.material[point].components) {
            world::accumulate(liquid, phases.liquidMassKilograms);
        }
        return 100 * (world::combined(liquid) / masses[point]);
    }
    case Layer::gravity:
        return world::computeVectorLength(source.mechanics.volumes[point].meanAccelerationMetersPerSecondSquared);
    case Layer::speed: {
        const auto velocity =
            world::pointProperties(*source.matter->fields, static_cast<std::uint32_t>(point)).velocityMetersPerSecond;
        return std::hypot(velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ);
    }
    case Layer::pressureAcceleration:
    case Layer::gravityAcceleration:
    case Layer::resultantAcceleration: {
        if (!source.motion()) {
            throw std::invalid_argument("no endpoint acceleration for this section");
        }
        const auto& acceleration = source.motion()->acceleration.at(point);
        const auto vector = layer == Layer::pressureAcceleration  ? acceleration.pressureMetersPerSecondSquared
                            : layer == Layer::gravityAcceleration ? acceleration.gravityMetersPerSecondSquared
                                                                  : resultantAcceleration(acceleration);
        return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
    }
    }
    throw std::invalid_argument("unknown planet layer");
}
} // namespace derivean::engine::planetView
