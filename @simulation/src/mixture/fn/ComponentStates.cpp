#include "mixture/fn/ComponentStates.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics::mixture {
namespace {
bool validProperties(const PhaseProperties& phase, double minimumEnergy) {
    const auto& [liquid, solidVolume, liquidVolume, energy, entropy] = phase;
    return liquid >= 0 && liquid <= 1 && std::isfinite(solidVolume + liquidVolume) &&
           (liquid < 1 ? solidVolume > 0 : solidVolume == 0) && (liquid > 0 ? liquidVolume > 0 : liquidVolume == 0) &&
           std::isfinite(energy) && energy >= minimumEnergy && std::isfinite(entropy);
}
} // namespace

Result<Equilibria> evaluateComponents(const Composition& composition, double pressurePascals, double temperatureKelvin,
                                      EvaluationPurpose purpose) {
    Equilibria equilibria;
    equilibria.reserve(composition.constituents.size());
    for (const auto& constituent : composition.constituents) {
        const auto& law = *constituent.law;
        auto equilibrium = law.evaluate(pressurePascals, temperatureKelvin, purpose);
        if (!equilibrium) {
            auto error = std::move(equilibrium.error());
            error.reason = std::format("At {} Pa and {} K, {}", pressurePascals, temperatureKelvin, error.reason);
            if (error.components.empty()) {
                error.components.push_back(law.component);
            }
            return std::unexpected(std::move(error));
        }
        const double minimumEnergy = law.minimumSpecificInternalEnergyJoulesPerKilogram;
        if (!validProperties(equilibrium->lower, minimumEnergy) ||
            (equilibrium->upper && !validProperties(*equilibrium->upper, minimumEnergy))) {
            return std::unexpected(
                ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                   std::format("Invalid component properties or energy below {} J/kg at {} Pa and {} K",
                                               minimumEnergy, pressurePascals, temperatureKelvin),
                                   {law.component}});
        }
        if (const auto& middle = equilibrium->intermediateSolid;
            middle && (!validProperties(*middle, minimumEnergy) || !equilibrium->upper ||
                       equilibrium->lower.liquidMassFraction != 0 || middle->liquidMassFraction != 0 ||
                       equilibrium->upper->liquidMassFraction <= 0 ||
                       !(equilibrium->lower.specificEntropyJoulesPerKilogramKelvin <
                             middle->specificEntropyJoulesPerKilogramKelvin &&
                         middle->specificEntropyJoulesPerKilogramKelvin <
                             equilibrium->upper->specificEntropyJoulesPerKilogramKelvin))) {
            return std::unexpected(ThermodynamicError{
                ThermodynamicFailure::numericalFailure,
                std::format("Invalid intermediate solid at {} Pa and {} K", pressurePascals, temperatureKelvin),
                {law.component}});
        }
        equilibria.push_back(*equilibrium);
    }
    return equilibria;
}

PhaseProperties combineEndpoints(const PhaseProperties& lower, const PhaseProperties& upper, double upperShare) {
    return {std::lerp(lower.liquidMassFraction, upper.liquidMassFraction, upperShare),
            std::lerp(lower.solidVolumeCubicMetersPerKilogram, upper.solidVolumeCubicMetersPerKilogram, upperShare),
            std::lerp(lower.liquidVolumeCubicMetersPerKilogram, upper.liquidVolumeCubicMetersPerKilogram, upperShare),
            std::lerp(lower.specificInternalEnergyJoulesPerKilogram, upper.specificInternalEnergyJoulesPerKilogram,
                      upperShare),
            std::lerp(lower.specificEntropyJoulesPerKilogramKelvin, upper.specificEntropyJoulesPerKilogramKelvin,
                      upperShare)};
}

// Round toward the admissible side. A rounded-up quotient at the melt endpoint
// would request more liquid than the law permits on the next query.
double intersectionLiquidKilograms(double kilograms, double fraction) {
    const double mass = kilograms * fraction;
    return mass / kilograms > fraction ? std::nextafter(mass, 0.) : mass;
}

ComponentEquilibrium atIntersectionFraction(const ComponentEquilibrium& endpoints, double fraction) {
    const auto& hot = *endpoints.upper;
    const auto mix = [&](const PhaseProperties& solid) {
        auto phase = combineEndpoints(solid, hot, fraction / hot.liquidMassFraction);
        phase.liquidMassFraction = fraction;
        return phase;
    };
    return {mix(endpoints.lower), mix(*endpoints.intermediateSolid)};
}

void selectShare(ComponentEquilibrium& equilibrium, double upperShare) {
    equilibrium.lower = combineEndpoints(equilibrium.lower, *equilibrium.upper, upperShare);
    equilibrium.upper.reset();
    // Only the two extremes are unique when a single enthalpy or entropy is specified.
    if (upperShare == 0 || upperShare == 1) {
        equilibrium.intermediateSolid.reset();
    }
}

Result<Balance> sumContributions(const Composition& composition, const Equilibria& equilibria, bool upper) {
    world::CompensatedSum volume, energy, magnitude, entropy;
    for (std::size_t index = 0; index < equilibria.size(); ++index) {
        const auto& equilibrium = equilibria[index];
        const auto& phase = upper && equilibrium.upper ? *equilibrium.upper : equilibrium.lower;
        const double kilograms = composition.constituents[index].kilograms;
        const double internalEnergyJoules = kilograms * phase.specificInternalEnergyJoulesPerKilogram;
        world::accumulate(volume, kilograms * phase.solidVolumeCubicMetersPerKilogram);
        world::accumulate(volume, kilograms * phase.liquidVolumeCubicMetersPerKilogram);
        world::accumulate(energy, internalEnergyJoules);
        world::accumulate(magnitude, std::abs(internalEnergyJoules));
        world::accumulate(entropy, kilograms * phase.specificEntropyJoulesPerKilogramKelvin);
    }
    const Balance balance{world::combined(volume), world::combined(energy), world::combined(magnitude),
                          world::combined(entropy)};
    if (!std::isfinite(balance.volumeCubicMeters) || balance.volumeCubicMeters <= 0 ||
        !std::isfinite(balance.internalEnergyJoules) || !std::isfinite(balance.absoluteContributionsJoules) ||
        !std::isfinite(balance.entropyJoulesPerKelvin)) {
        return std::unexpected(
            ThermodynamicError{ThermodynamicFailure::numericalFailure,
                               "Mixture sum outside representable volume (m³), energy (J) or entropy (J/K)"});
    }
    return balance;
}

Result<ThermodynamicState> reportState(const Composition& composition, double pressurePascals, double temperatureKelvin,
                                       const Equilibria& equilibria, const Balance& balance,
                                       EvaluationPurpose purpose) {
    ThermodynamicState state{purpose,
                             pressurePascals,
                             temperatureKelvin,
                             composition.kilograms / balance.volumeCubicMeters,
                             balance.volumeCubicMeters,
                             balance.internalEnergyJoules,
                             balance.entropyJoulesPerKelvin / composition.kilograms,
                             {}};
    if (!(state.densityKilogramsPerCubicMeter > 0) || !std::isfinite(state.densityKilogramsPerCubicMeter) ||
        !std::isfinite(state.specificEntropyJoulesPerKilogramKelvin)) {
        return std::unexpected(ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                                  "Unrepresentable density in kg/m³ or entropy in J/(kg K)"});
    }
    state.components.reserve(equilibria.size());
    for (std::size_t index = 0; index < equilibria.size(); ++index) {
        const auto& [law, kilograms] = composition.constituents[index];
        if (equilibria[index].intermediateSolid) {
            return std::unexpected(ThermodynamicError{
                ThermodynamicFailure::ambiguousState,
                std::format("Unresolved solid shares at {} Pa and {} K", pressurePascals, temperatureKelvin),
                {law->component}});
        }
        const auto& phase = equilibria[index].lower;
        const double liquid = phase.liquidMassFraction;
        double liquidMass = liquid <= 0.5 ? kilograms * liquid : kilograms - kilograms * (1 - liquid);
        double solidMass = liquid <= 0.5 ? kilograms - liquidMass : kilograms * (1 - liquid);
        if (law->solidusIntersectionPascals == pressurePascals && liquid > 0 && liquid < 1) {
            const auto endpoints = law->evaluate(pressurePascals, temperatureKelvin, purpose);
            if (!endpoints) {
                return std::unexpected(endpoints.error());
            }
            if (endpoints->intermediateSolid) {
                liquidMass = intersectionLiquidKilograms(kilograms, liquid);
                solidMass = kilograms - liquidMass;
            }
        }
        const double solidVolume = kilograms * phase.solidVolumeCubicMetersPerKilogram;
        const double liquidVolume = kilograms * phase.liquidVolumeCubicMetersPerKilogram;
        if ((liquid < 1 && (solidMass == 0 || solidVolume == 0)) ||
            (liquid > 0 && (liquidMass == 0 || liquidVolume == 0)) || (liquid == 1 && solidVolume != 0) ||
            (liquid == 0 && liquidVolume != 0)) {
            return std::unexpected(
                ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                   std::format("Unrepresentable phase split for {} kg at {} Pa and {} K", kilograms,
                                               pressurePascals, temperatureKelvin),
                                   {law->component}});
        }
        state.components.push_back({law->component, solidMass, liquidMass, solidVolume, liquidVolume,
                                    phase.specificInternalEnergyJoulesPerKilogram});
    }
    return state;
}
} // namespace derivean::simulation::thermodynamics::mixture
