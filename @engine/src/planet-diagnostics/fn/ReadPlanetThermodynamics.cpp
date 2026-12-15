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
    double maximum = -std::numeric_limits<double>::infinity();
    world::CompensatedSum weightedMean{};
};

void accumulateRange(RangeReduction& reduction, double value, double weight) noexcept {
    reduction.minimum = std::min(reduction.minimum, value);
    reduction.maximum = std::max(reduction.maximum, value);
    world::accumulate(reduction.weightedMean, value * weight);
}

MassWeightedRange finishRange(const RangeReduction& reduction) noexcept {
    return MassWeightedRange{
        .minimum = reduction.minimum,
        .maximum = reduction.maximum,
        .massWeightedMean = world::combined(reduction.weightedMean),
    };
}

} // namespace

std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(const planetRun::Snapshot& snapshot,
                                                                               double coveredMassKilograms) try {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields ||
        !(coveredMassKilograms > 0.0) || !std::isfinite(coveredMassKilograms)) {
        return std::unexpected("Thermodynamic summary requires positive committed mass");
    }
    const auto& fields = snapshot.sample->matter->fields;
    const std::size_t count = world::cellCount(*fields);
    if (!snapshot.material.belongsTo(fields) || snapshot.material.size() != count) {
        return std::unexpected("Thermodynamic states do not belong to committed material fields");
    }

    RangeReduction temperatures{};
    RangeReduction pressures{};
    world::CompensatedSum liquidMass{};
    std::size_t cellIndex = 0U;
    for (const auto& state : snapshot.material) {
        if (!(state.temperatureKelvin > 0.0) || !std::isfinite(state.temperatureKelvin) ||
            !(state.pressurePascals >= 0.0) || !std::isfinite(state.pressurePascals)) {
            return std::unexpected("Material cell has invalid absolute temperature or pressure");
        }
        const double mass = world::cellMassKilograms(*fields, cellIndex++);
        const double massShare = mass / coveredMassKilograms;
        accumulateRange(temperatures, state.temperatureKelvin, massShare);
        accumulateRange(pressures, state.pressurePascals, massShare);
        for (const auto& phase : state.components) {
            if (!(phase.liquidMassKilograms >= 0.0) || !std::isfinite(phase.liquidMassKilograms)) {
                return std::unexpected("Component has invalid liquid mass");
            }
            world::accumulate(liquidMass, phase.liquidMassKilograms);
        }
    }

    const double liquidMassKilograms = world::combined(liquidMass);
    const auto temperature = finishRange(temperatures);
    const auto pressure = finishRange(pressures);
    if (!(liquidMassKilograms >= 0.0 && liquidMassKilograms <= coveredMassKilograms * (1.0 + 1.0e-12)) ||
        !std::isfinite(temperature.massWeightedMean) || !std::isfinite(pressure.massWeightedMean)) {
        return std::unexpected("Thermodynamic summary is outside the representable range");
    }
    return PlanetThermodynamics{temperature, pressure, liquidMassKilograms, coveredMassKilograms,
                                std::clamp(liquidMassKilograms / coveredMassKilograms, 0.0, 1.0)};
} catch (...) {
    return std::unexpected("Failed to summarize planet thermodynamics");
}

} // namespace derivean::engine::planetDiagnostics::detail
