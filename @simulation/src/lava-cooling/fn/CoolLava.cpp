#include "lava-cooling/fn/CoolLava.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

constexpr double heatCapacity = silicateHeatCapacityJoulesPerKilogramKelvin;
constexpr double fusionKelvin = silicateFusionEnergyJoulesPerKilogram / heatCapacity;
constexpr double radiation = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;

// Express the energy change divided by heat capacity in K. The separated liquid
// freezes across its remaining interval (Nikolaou et al., 2019, equation 1,
// normalized as in magma outlets). At the solidus all fusion is isothermal.
double energyChangeKelvin(double change, double onset, double completion) noexcept {
    if (change <= onset) {
        return change;
    }
    const double fraction = change >= completion ? 1. : (change - onset) / (completion - onset);
    return change + fusionKelvin * fraction;
}

// For the radiating surface use the mean energy deficit across a linear
// temperature profile. Twice the integral of energyChangeKelvin from 0 to
// drop recovers the half-space square on a single phase. Its derivative
// stays continuous at both phase boundaries, unlike an endpoint secant.
double surfaceTransferKelvin(double drop, double onset, double completion) noexcept {
    if (drop <= onset) {
        return drop;
    }
    const double span = drop - onset;
    const double integratedFraction =
        drop < completion ? span * span / (completion - onset) : span + (drop - completion);
    return std::sqrt(drop * drop + fusionKelvin * integratedFraction);
}

// In both balances the lava-side heat increases with temperature drop and
// the receiving flux decreases. Retain the colder bound to adjacent doubles.
double solveDrop(double upper, const auto& insufficient) noexcept {
    double lower = 0.;
    for (;;) {
        const double trial = std::midpoint(lower, upper);
        if (trial == lower || trial == upper) {
            return upper;
        }
        (insufficient(trial) ? lower : upper) = trial;
    }
}

// Lienhard & Lienhard (2024), equation 1.28. S05 already accounts for
// emission from this footprint at ground temperature. Subtract the drop
// from the initial contrast to resolve nearly isothermal contacts.
double excessFlux(double initial, double ground, double drop) noexcept {
    const double temperature = initial - drop;
    return radiation * ((initial - ground) - drop) * (temperature + ground) *
           (temperature * temperature + ground * ground);
}

// Use a steady linear gradient from the boundary to the solidus for the
// instantaneous depth estimate (Lienhard & Lienhard, 2024, equation 1.9).
// All frozen mass must have lost its heat of fusion and cooled to the
// mean of that profile (Lebrun et al., 2013, Table 1).
double frozenDepth(const LavaContact& contact, double belowSolidus, double initialAboveSolidus,
                   double joulesPerSquareMeter, double wattsPerSquareMeter) noexcept {
    if (belowSolidus <= 0. || joulesPerSquareMeter == 0.) {
        return 0.;
    }
    const double lossPerKilogram = heatCapacity * (initialAboveSolidus + 0.5 * belowSolidus + fusionKelvin);
    return std::min(contact.conductivityWattsPerMeterKelvin * belowSolidus / wattsPerSquareMeter,
                    joulesPerSquareMeter / contact.densityKilogramsPerCubicMeter / lossPerKilogram);
}

} // namespace

std::optional<LavaCooling> coolLava(const LavaContact& contact, double seconds) noexcept {
    const auto [specificEnergy, ground, conductivity, density] = contact;
    static const auto interval = silicateMeltingInterval(0.);
    if (!interval) {
        return {};
    }
    const auto [solidus, liquidus] = *interval;
    if (!(specificEnergy > heatCapacity * solidus && std::isfinite(specificEnergy) && ground >= 0. &&
          ground <= solidus && conductivity > 0. && std::isfinite(conductivity) && density > 0. &&
          std::isfinite(density) && seconds >= 0. && std::isfinite(seconds))) {
        return {};
    }

    // Only the liquid reaches this contact (Spencer et al., 2020, equation 5).
    // As in S14, rounding a tiny liquid stock can put its inferred temperature below onset.
    const double initial = std::max(solidus, (specificEnergy - silicateFusionEnergyJoulesPerKilogram) / heatCapacity);
    const double contrast = initial - ground;
    const double superheat = std::max(0., initial - liquidus);
    const double initialAboveSolidus = initial - solidus;
    const double initialFlux = excessFlux(initial, ground, 0.);
    if (!std::isfinite(initialFlux)) {
        return {};
    }

    // Georgiadis, Barber & Ben Ammar (1991), equations 1–3, extended
    // with secant capacities. Both half-spaces share k and density.
    // After cancelling k * density * heat capacity, compare squared fluxes.
    const auto liquidLoss = [&](double drop) {
        return energyChangeKelvin(drop, superheat, initialAboveSolidus);
    };
    const auto groundTransferSquared = [&](double drop) {
        const double rise = contrast - drop;
        return rise * energyChangeKelvin(rise, solidus - ground, liquidus - ground);
    };
    const double contactDrop = solveDrop(contrast, [&](double drop) {
        return drop * liquidLoss(drop) < groundTransferSquared(drop);
    });
    LavaCooling cooling{.skinTemperatureKelvin = initial, .contactTemperatureKelvin = initial - contactDrop};
    if (seconds == 0. || contrast == 0.) {
        return cooling;
    }

    const double rootSeconds = std::sqrt(seconds);
    const double coefficient =
        2. * std::numbers::inv_sqrtpi * std::sqrt(conductivity) * std::sqrt(density) * std::sqrt(heatCapacity);
    const double fluxScale = coefficient / rootSeconds;
    if (!(fluxScale > 0. && std::isfinite(fluxScale))) {
        return {};
    }
    const double contactTransfer = std::sqrt(groundTransferSquared(contactDrop));
    cooling.conductedJoulesPerSquareMeter = coefficient * rootSeconds * contactTransfer;
    cooling.floorMeters = frozenDepth(contact, solidus - cooling.contactTemperatureKelvin, initialAboveSolidus,
                                      cooling.conductedJoulesPerSquareMeter, 0.5 * fluxScale * contactTransfer);

    // Independent early thermal layers as in Hyman et al. (2022), sections
    // 2.2.1–2.2.2. Match mean radiation to the integrated half-space loss.
    // Solve for the drop itself so brief exposures retain the initial flux.
    const double drop = solveDrop(std::min(contrast, initialFlux / fluxScale), [&](double trial) {
        return fluxScale * surfaceTransferKelvin(trial, superheat, initialAboveSolidus) <
               excessFlux(initial, ground, trial);
    });
    const double temperature = initial - drop;
    const double loss = liquidLoss(drop);
    const double transfer = surfaceTransferKelvin(drop, superheat, initialAboveSolidus);
    // Evaluate the equal fluxes on the side with the larger temperature
    // difference to avoid cancellation at either end of the bracket.
    const double meanFlux = drop <= 0.5 * contrast ? excessFlux(initial, ground, drop) : fluxScale * transfer;
    cooling.emittedJoulesPerSquareMeter = seconds * meanFlux;

    // Differentiate Q = t R(T) = coefficient sqrt(t) H(drop), H' = loss / H.
    // The instantaneous flux is R times (1 + ratio/2)/(1 + ratio), where
    // ratio = R'(T) / (fluxScale H'). A vanishing drop has the initial flux.
    const double radiationSlope = 4. * radiation * temperature * temperature * temperature;
    const double ratio = drop == 0. ? 0. : radiationSlope / fluxScale * (transfer / loss);
    const double skinFlux = meanFlux * (0.5 + 0.5 / (1. + ratio));
    const double groundSquared = ground * ground;
    const double skin = std::sqrt(std::sqrt(groundSquared * groundSquared + skinFlux / radiation));
    if (!std::isfinite(skin)) {
        return {};
    }
    cooling.skinTemperatureKelvin = std::clamp(skin, ground, initial);
    cooling.roofMeters = frozenDepth(contact, solidus - cooling.skinTemperatureKelvin, initialAboveSolidus,
                                     cooling.emittedJoulesPerSquareMeter, skinFlux);
    if (!std::isfinite(cooling.conductedJoulesPerSquareMeter) || !std::isfinite(cooling.emittedJoulesPerSquareMeter) ||
        !std::isfinite(cooling.floorMeters) || !std::isfinite(cooling.roofMeters)) {
        return {};
    }
    return cooling;
}

} // namespace derivean::simulation::planet
