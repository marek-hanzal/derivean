#include "silicate-equilibrium/fn/ThermalProperties.hpp"

#include "equilibrium/fn/Equilibrate.hpp"
#include "silicate-equilibrium/fn/OxideBalance.hpp"
#include "silicate-equilibrium/fn/OxidePotentials.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::silicate {

std::optional<ThermalProperties> thermalProperties(const equilibrium::State& state) {
    const auto& model = oxideModel();
    if (model.species.size() != state.speciesMoles.size() ||
        !(state.massKilograms > 0. && state.volumeCubicMeters > 0.)) {
        return {};
    }
    equilibrium::Amounts atoms{};
    for (std::size_t member = 0; member < model.species.size(); ++member) {
        const double quantity = state.speciesMoles[member];
        if (!(quantity >= 0.)) {
            return {};
        }
        for (std::size_t element = 0; element < atoms.size(); ++element) {
            atoms[element] += quantity * model.species[member].atomsPerMolecule[element];
        }
    }
    // Balance the O(step²) truncation error against ~1e-12 solver residuals.
    // Re-equilibrate at each point to include latent heat and redistribution.
    constexpr double relativeStep = 1.e-4;
    const double pressure = state.pressurePascals;
    const double temperature = state.temperatureKelvin;
    const double pressureStep = relativeStep * pressure;
    const double temperatureStep = relativeStep * temperature;
    if (state.speciesMoles[stishoviteMember] > 0. &&
        temperature - temperatureStep <= stishoviteTransitionKelvin(pressure + pressureStep) &&
        temperature + temperatureStep >= stishoviteTransitionKelvin(pressure - pressureStep)) {
        return {};
    }
    const auto sample = [&](double pressureOffset, double temperatureOffset) {
        return solveAtPressureTemperature(model, atoms, pressure + pressureOffset, temperature + temperatureOffset);
    };
    const auto samePhases = [&](const std::optional<equilibrium::State>& sampleState) {
        return sampleState && std::ranges::equal(sampleState->phases, state.phases, {}, &equilibrium::PhaseStock::phase,
                                                 &equilibrium::PhaseStock::phase);
    };
    const auto hot = sample(0., temperatureStep);
    const auto cold = sample(0., -temperatureStep);
    const auto compressed = sample(pressureStep, 0.);
    const auto expanded = sample(-pressureStep, 0.);
    if (!samePhases(hot) || !samePhases(cold) || !samePhases(compressed) || !samePhases(expanded)) {
        return {};
    }
    const double isobaric = (hot->enthalpyJoules - cold->enthalpyJoules) / (2. * temperatureStep * state.massKilograms);
    const double expansion =
        (hot->volumeCubicMeters - cold->volumeCubicMeters) / (2. * temperatureStep * state.volumeCubicMeters);
    const double compressibility =
        (expanded->volumeCubicMeters - compressed->volumeCubicMeters) / (2. * pressureStep * state.volumeCubicMeters);
    if (!(compressibility > 0.) || !std::isfinite(compressibility)) {
        return {};
    }
    const double isochoric = isobaric - temperature * expansion * expansion * state.volumeCubicMeters /
                                            (state.massKilograms * compressibility);
    if (!(isochoric > 0.) || !std::isfinite(isochoric)) {
        return {};
    }
    return ThermalProperties{isobaric, isochoric, expansion, compressibility};
}

} // namespace derivean::simulation::silicate
