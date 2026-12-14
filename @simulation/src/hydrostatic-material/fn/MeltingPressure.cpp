#include "hydrostatic-material/fn/MeltingPressure.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::hydrostatic {
namespace {
constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;

bool constrainsIronMelting(const MaterialRequest& request) {
    // A total energy alone cannot identify which constituent undergoes a transition in a mixture.
    const auto fractions = request.constraints.liquidMassFractions;
    if (fractions.empty()) {
        return request.constraints.internalEnergyJoules && request.components.size() == 1 &&
               request.components.front().component == thermodynamics::ironComponent;
    }
    return std::ranges::any_of(fractions, [](const auto& fraction) {
        return fraction.component == thermodynamics::ironComponent && fraction.fraction > 0 && fraction.fraction < 1;
    });
}

// Search budgets only. Every returned pressure still requires exact coexistence and the S04 balances.
constexpr unsigned localSearchSteps = 1024;
constexpr unsigned maximumNeighborSteps = 4096;

std::optional<double> exactNeighbor(const thermodynamics::ComponentLaw& law, MaterialRequest request, double pressure,
                                    double increment) {
    // At low pressure one temperature spacing corresponds to many representable pressures.
    // Probe both sides without widening coexistence in kelvin. See docs/hydrostatic-material.md.
    for (unsigned step = 0; step <= maximumNeighborSteps; ++step) {
        const double offset = step * increment;
        for (double candidate : {pressure - offset, pressure + offset}) {
            const auto range = law.temperatureRange(candidate, occupied);
            if (!range || range->transitionTemperaturesKelvin.empty() ||
                range->transitionTemperaturesKelvin.back() != request.temperatureKelvin) {
                continue;
            }
            // The first rounded crossing may still miss a redundant total-energy constraint.
            request.pressurePascals = candidate;
            if (evaluateMaterialState(request)) {
                return candidate;
            }
        }
    }
    return {};
}
} // namespace

std::optional<double> meltingPressurePascals(const MaterialRequest& request) {
    if (!constrainsIronMelting(request)) {
        return {};
    }
    const auto law = thermodynamics::ironLaw();
    const double temperature = request.temperatureKelvin;
    double pressure = request.pressurePascals;
    for (unsigned iteration = 0; iteration < std::numeric_limits<double>::digits; ++iteration) {
        const auto range = law.temperatureRange(pressure, occupied);
        if (!range || range->transitionTemperaturesKelvin.empty() ||
            !(temperature >= range->minimumTemperatureKelvin && temperature <= range->maximumTemperatureKelvin)) {
            return {};
        }
        const double melting = range->transitionTemperaturesKelvin.back();
        const auto phases = law.evaluate(pressure, melting, occupied);
        if (!phases || !phases->upper || phases->lower.liquidMassFraction != 0 ||
            phases->upper->liquidMassFraction != 1) {
            return {};
        }
        if (melting == temperature) {
            auto constrained = request;
            constrained.pressurePascals = pressure;
            if (iteration == 0 || evaluateMaterialState(constrained)) {
                return pressure;
            }
        }
        // Newton step on the increasing Fe melting boundary. Clapeyron gives dp/dT = Δs/Δv.
        // Benjelloun §5 (39)–(45), docs/credits.md#equilibrium-of-condensed-mixtures.
        const auto& solid = phases->lower;
        const auto& liquid = *phases->upper;
        const double entropy =
            liquid.specificEntropyJoulesPerKilogramKelvin - solid.specificEntropyJoulesPerKilogramKelvin;
        const double volume = liquid.liquidVolumeCubicMetersPerKilogram - solid.solidVolumeCubicMetersPerKilogram;
        if (!(entropy > 0 && volume > 0)) {
            return {};
        }
        const double slope = entropy / volume;
        const double next = pressure + (temperature - melting) * slope;
        if (!(next >= law.minimumPressurePascals && next <= law.maximumPressurePascals)) {
            return {};
        }
        const double pressureSpacing = next - std::nextafter(next, 0.);
        const double temperatureSpacing = temperature - std::nextafter(temperature, 0.);
        const double increment = std::max(pressureSpacing, temperatureSpacing * slope / 8);
        if (std::abs(next - pressure) <= localSearchSteps * increment) {
            if (auto match = exactNeighbor(law, request, next, increment)) {
                return match;
            }
            if (increment > pressureSpacing) {
                return exactNeighbor(law, request, next, std::max(pressureSpacing, increment / 4));
            }
            return {};
        }
        pressure = next;
    }
    return {};
}
} // namespace derivean::simulation::hydrostatic
