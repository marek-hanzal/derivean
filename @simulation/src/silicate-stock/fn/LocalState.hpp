#pragma once
#include "atmosphere/constant/FormationEnthalpy.hpp"
#include "atmosphere/constant/MolarMass.hpp"
#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-energy/fn/SilicateEnergy.hpp"
#include "world-balance/fn/Quantities.hpp"

namespace derivean::simulation::magma {

// Fixed dissolved equivalents, using the same standard states as SurfaceContact.
// The dry matrix carries the heat capacity of the whole mass between reactions.
inline double formationOffset(const chemistry::ElementMasses& fractions) noexcept {
    return fractions[chemistry::hydrogen] / (2. * atmosphere::hydrogenMass) *
               atmosphere::formationEnthalpyJoulesPerMole[atmosphere::water] +
           fractions[chemistry::carbon] / atmosphere::carbonMass *
               atmosphere::formationEnthalpyJoulesPerMole[atmosphere::carbonDioxide];
}

// Inverse of the formation projection. This diagnostic is not advected.
inline double potentialTemperature(const SilicateState& state, const interior::MantleShell& shell,
                                   double referenceTemperature) noexcept {
    constexpr double latentTemperature = latentHeatJoulesPerKilogram / specificHeatJoulesPerKilogramKelvin;
    const double response = shell.temperatureResponseToPotentialTemperature;
    const double reduced = state.temperatureKelvin + latentTemperature * state.meltFraction -
                           shell.referenceTemperatureKelvin + response * referenceTemperature;
    const double fraction =
        std::clamp((reduced - response * referenceSolidusKelvin) /
                       (response * (referenceLiquidusKelvin - referenceSolidusKelvin) + latentTemperature),
                   0., 1.);
    return (reduced - latentTemperature * fraction) / response;
}

inline std::optional<SilicateState> localState(const world::MaterialBalance& balance, double volume, double offset,
                                               const interior::MantleShell& shell) {
    const double mass = world::massKilograms(balance);
    if (!(mass > 0. && volume > 0. && shell.temperatureResponseToPotentialTemperature > 0.)) {
        return {};
    }
    return silicateAtEnergy(mass / volume, world::internalEnergyJoules(balance) / mass - offset,
                            shell.samplePressurePascals, shell.referenceTemperatureKelvin);
}
} // namespace derivean::simulation::magma
