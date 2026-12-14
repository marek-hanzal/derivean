#include "planet-view/fn/PointValues.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::engine::planetView {
namespace {
bool matchesInventory(const world::MaterialFields& fields, std::size_t point,
                      const simulation::thermodynamics::ThermodynamicState& state) {
    if (state.purpose != simulation::thermodynamics::EvaluationPurpose::occupiedVolume ||
        state.internalEnergyJoules != fields.internalEnergyJoules[point] ||
        state.volumeCubicMeters != world::materialVolumeCubicMeters(fields.extents[point]) ||
        !std::isfinite(state.pressurePascals) || !std::isfinite(state.temperatureKelvin) ||
        !std::isfinite(state.densityKilogramsPerCubicMeter)) {
        return false;
    }
    // S04 omits zero-mass components. Allow rounding of the split and recombination in kilograms.
    auto phase = state.components.begin();
    for (const auto& component : world::pointComponents(fields, point)) {
        if (component.kilograms == 0) {
            continue;
        }
        if (phase == state.components.end() || phase->component != component.component ||
            !(phase->solidMassKilograms >= 0 && phase->liquidMassKilograms >= 0) ||
            std::abs(phase->liquidMassKilograms + phase->solidMassKilograms - component.kilograms) >
                2 * std::numeric_limits<double>::epsilon() * component.kilograms) {
            return false;
        }
        ++phase;
    }
    return phase == state.components.end();
}
} // namespace

std::expected<void, std::string> validateSource(const Source& source) {
    if (!source.matter || !source.matter->fields || source.matter->fields->extents.empty()) {
        return std::unexpected("planet view requires committed matter");
    }
    const auto& fields = source.matter->fields;
    if (world::hasMaterialFieldGradients(*fields)) {
        return std::unexpected("Planet inspection and projection require homogeneous material fields");
    }
    const auto count = fields->extents.size();
    if (source.reference.fields != fields || !world::finitePosition(source.reference.centerOfMassMeters) ||
        !(source.reference.radiusMeters > 0) || !std::isfinite(source.reference.radiusMeters)) {
        return std::unexpected("missing or unrelated surface reference");
    }
    const auto& mechanics = source.mechanics;
    if (!mechanics.field || mechanics.field->fields != fields || mechanics.volumes.size() != count) {
        return std::unexpected("missing or unrelated gravity measurements");
    }
    if (!source.material.empty() && source.material.size() != count) {
        return std::unexpected("incomplete thermodynamic measurements");
    }
    for (std::size_t point = 0; point < source.material.size(); ++point) {
        if (!matchesInventory(*fields, point, source.material[point])) {
            return std::unexpected("thermodynamic state differs from inventory at point " + std::to_string(point));
        }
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
        return {layer, 0, 10, "m/s²"};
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
    }
    throw std::invalid_argument("unknown planet layer");
}
} // namespace derivean::engine::planetView
