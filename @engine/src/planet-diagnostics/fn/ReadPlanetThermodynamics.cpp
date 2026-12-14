#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::planetDiagnostics::detail {
namespace {
struct RangeReduction {
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0;
    world::CompensatedSum massWeightedTotal;
};

void accumulateRange(RangeReduction& range, double value, double massShare) {
    range.minimum = std::min(range.minimum, value);
    range.maximum = std::max(range.maximum, value);
    world::accumulate(range.massWeightedTotal, massShare * value);
}

MassWeightedRange finishRange(const RangeReduction& range) {
    const auto mean = world::combined(range.massWeightedTotal);
    // Each positive normalized weight is rounded separately. The mean is confined by the observed endpoints.
    return {range.minimum, range.maximum, std::isfinite(mean) ? std::clamp(mean, range.minimum, range.maximum) : mean};
}
} // namespace

std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(const planetRun::Snapshot& snapshot,
                                                                               double coveredMassKilograms) {
    const auto& fields = snapshot.sample->matter->fields;
    if (fields->extents.empty() || !snapshot.material.belongsTo(fields) ||
        snapshot.material.size() != fields->extents.size()) {
        return std::unexpected("S04 material column does not belong to the committed S01 inventory");
    }
    if (!(coveredMassKilograms > 0) || !std::isfinite(coveredMassKilograms)) {
        return std::unexpected("S04 summary requires a positive finite S01 mass denominator");
    }

    RangeReduction temperatures;
    RangeReduction pressures;
    world::CompensatedSum liquidMass;
    std::size_t owner = 0;
    for (const auto& state : snapshot.material) {
        if (!(state.temperatureKelvin > 0) || !std::isfinite(state.temperatureKelvin) ||
            !(state.pressurePascals >= 0) || !std::isfinite(state.pressurePascals)) {
            return std::unexpected("S04 material owner has invalid absolute temperature or pressure");
        }
        const double mass = world::componentMassKilograms(world::pointComponents(*fields, owner++));
        const double massShare = mass / coveredMassKilograms;
        accumulateRange(temperatures, state.temperatureKelvin, massShare);
        accumulateRange(pressures, state.pressurePascals, massShare);
        for (const auto& phase : state.components) {
            if (!(phase.liquidMassKilograms >= 0) || !std::isfinite(phase.liquidMassKilograms)) {
                return std::unexpected("S04 component has invalid liquid mass");
            }
            world::accumulate(liquidMass, phase.liquidMassKilograms);
        }
    }

    const double liquidMassKilograms = world::combined(liquidMass);
    const auto temperature = finishRange(temperatures);
    const auto pressure = finishRange(pressures);
    if (!(liquidMassKilograms >= 0 && liquidMassKilograms <= coveredMassKilograms) ||
        !std::isfinite(temperature.massWeightedMean) || !std::isfinite(pressure.massWeightedMean)) {
        return std::unexpected("The S04 summary is outside the representable range");
    }
    return PlanetThermodynamics{temperature, pressure, liquidMassKilograms, coveredMassKilograms,
                                liquidMassKilograms / coveredMassKilograms};
}
} // namespace derivean::engine::planetDiagnostics::detail
