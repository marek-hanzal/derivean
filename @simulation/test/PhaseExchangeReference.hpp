#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <optional>

namespace derivean::simulation::test::phaseReference {

// Test-only differential model for two motionless, well-mixed reservoirs at standard gravity.
// The surface temperature and energy available for freezing are prescribed. No transport,
// external heating or radiogenic decay occurs during this local phase exchange.
inline constexpr double density = crustEvolution::oceanicBasaltDensityKilogramsPerCubicMeter;
inline constexpr double gravityAcceleration = gravity::standardGravityMetersPerSecondSquared;
inline constexpr double mantleTemperatureKelvin = 2039.49422;
inline constexpr double durationSeconds = 608.3093 * chronology::secondsPerJulianYear;
inline constexpr double heatCapacity = secularThermal::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double latentHeat = secularThermal::mantleSilicateLatentHeatJoulesPerKilogram;
inline constexpr double columnMassPerSquareMeter =
    secularThermal::upperMantleMassFraction * secularThermal::mantleTotalMassKilograms /
    (4.0 * std::numbers::pi * secularThermal::planetReferenceRadiusMeters *
     secularThermal::planetReferenceRadiusMeters);
inline constexpr double initialRadiogenicRatio = 1.5;

inline constexpr double modelLiquidusKelvin = crustEvolution::maficRootDryAnatexisSolidusAtOneGigapascalKelvin +
                                              crustEvolution::maficRootDryAnatexisSolidusLiquidusIntervalKelvin;

struct Column {
    double thicknessMeters;
    double crustKelvin;
    double surfaceKelvin;
    double interfaceFluxWattsPerSquareMeter;
    double liquidusKelvin = modelLiquidusKelvin;
};

inline constexpr Column transient{472.796, 970.403, 259.987, 8.93793};

struct Exchange {
    double thicknessMeters;
    double frozenMeters;
    double remeltedMeters;
    double radiogenicRatio;
    double crustKelvin;
    double mantleKelvin;
};

// Cubic interpolation only inside the mush and magma-coupling intervals.
inline double cubicFraction(double value, double lower, double upper) {
    const double position = (value - lower) / (upper - lower);
    return 3.0 * position * position - 2.0 * position * position * position;
}

inline double meltFraction(double temperatureKelvin) {
    return cubicFraction(temperatureKelvin, secularThermal::mantleEffectiveSolidusTemperatureKelvin,
                         secularThermal::mantleEffectiveLiquidusTemperatureKelvin);
}

inline double mantleSpecificEnthalpy(double temperatureKelvin) {
    return heatCapacity * temperatureKelvin + latentHeat * meltFraction(temperatureKelvin);
}

// Bracket the monotone enthalpy cubic independently of the production inversion.
inline double mantleTemperature(double specificEnthalpy) {
    double lower = secularThermal::mantleEffectiveSolidusTemperatureKelvin;
    double upper = secularThermal::mantleEffectiveLiquidusTemperatureKelvin;
    for (int iteration = 0; iteration < 52; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        if (mantleSpecificEnthalpy(middle) < specificEnthalpy) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return std::midpoint(lower, upper);
}

inline double productKelvin(double surfaceKelvin) {
    return std::midpoint(secularThermal::mantleEffectiveSolidusTemperatureKelvin, surfaceKelvin);
}

struct InterfaceRates {
    double stefanFluxWattsPerSquareMeter;
    double heatReleasedJoulesPerKilogram;
    double basalKilogramsPerSquareMeterSecond;
};

// The fixture stays on one continuous branch: solid basalt with a superheated base below
// 1 GPa, partially molten mantle below lockup, thickness below both conductive limits.
// Reject a trajectory outside this domain instead of extrapolating these reduced laws.
inline std::optional<InterfaceRates> interfaceRates(double thicknessMeters, double crustKelvin, double mantleKelvin,
                                                    double surfaceKelvin, double liquidusKelvin) {
    using namespace crustEvolution;
    using namespace secularThermal;
    const double melt = meltFraction(mantleKelvin);
    if (!(surfaceKelvin >= minimumPhysicalTemperatureKelvin && surfaceKelvin < crustKelvin &&
          crustKelvin < liquidusKelvin && liquidusKelvin < mantleEffectiveSolidusTemperatureKelvin &&
          mantleKelvin > modernMidOceanRidgePotentialTemperatureKelvin &&
          mantleKelvin > mantleEffectiveSolidusTemperatureKelvin &&
          mantleKelvin < mantleEffectiveLiquidusTemperatureKelvin && melt > magmaOceanCouplingLowerMeltFraction &&
          melt < magmaOceanCouplingUpperMeltFraction && melt < magmaOceanRheologicalLockupMeltFraction &&
          thicknessMeters > crustVolatileSealingThicknessMeters &&
          thicknessMeters * density * gravityAcceleration < arclogiteTransitionPressurePascals)) {
        return std::nullopt;
    }

    // Bare conductance at standard gravity, with solid convection relative to its reference state.
    constexpr double referenceSpan =
        solidMantleReferencePotentialTemperatureKelvin - solidMantleReferenceSurfaceTemperatureKelvin;
    constexpr double conductiveFloor =
        lithosphereThermalConductivityWattsPerMeterKelvin / maximumThermalLithosphereThicknessMeters;
    const double span = mantleKelvin - surfaceKelvin;
    const double activation = mantleActivationTemperatureKelvin *
                              (mantleKelvin - solidMantleReferencePotentialTemperatureKelvin) /
                              (mantleKelvin * solidMantleReferencePotentialTemperatureKelvin);
    const double solidConductance =
        (solidMantleReferenceHeatFluxWattsPerSquareMeter / referenceSpan - conductiveFloor) *
        std::exp(solidMantleViscosityNusseltExponent * (activation + std::log(span / referenceSpan)));
    const double magmaConductance =
        magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin *
        cubicFraction(melt, magmaOceanCouplingLowerMeltFraction, magmaOceanCouplingUpperMeltFraction);
    const double convection = solidConductance + magmaConductance;
    const double bareResistance = 1.0 / (conductiveFloor + convection);
    const double mantleResistance =
        bareResistance - thicknessMeters / lithosphereThermalConductivityWattsPerMeterKelvin;
    const double crustResistance = thicknessMeters / (2.0 * oceanicBasaltThermalConductivityWattsPerMeterKelvin);
    const double mohoKelvin =
        (mantleKelvin * crustResistance + crustKelvin * mantleResistance) / (crustResistance + mantleResistance);
    const double rheologicalSpan = subLithosphericConvectiveRheologicalScaleFactor * mantleKelvin * mantleKelvin /
                                   mantleActivationTemperatureKelvin;
    const double skinMeters = oceanicBasaltThermalConductivityWattsPerMeterKelvin *
                              (mantleEffectiveSolidusTemperatureKelvin - surfaceKelvin) * bareResistance / span;
    if (!(mantleResistance > 0.0 && mohoKelvin > liquidusKelvin && span > rheologicalSpan &&
          thicknessMeters < skinMeters && skinMeters < modernMidOceanRidgeCrustThicknessMeters)) {
        return std::nullopt;
    }

    // Basal power is superheat times parallel conductance. Differentiating the Stefan law
    // for squared thickness gives the instantaneous surface power before the heat budget.
    const double activeResistance = 1.0 / (conductiveFloor + convection * span / rheologicalSpan);
    const double basalFlux =
        (mohoKelvin - liquidusKelvin) * (1.0 / crustResistance + 1.0 / (mantleResistance + activeResistance));
    const double stefanFlux = melt / magmaOceanRheologicalLockupMeltFraction * span / bareResistance *
                              (skinMeters / thicknessMeters - thicknessMeters / skinMeters);
    return InterfaceRates{stefanFlux,
                          mantleSpecificEnthalpy(mantleKelvin) - heatCapacity * productKelvin(surfaceKelvin),
                          basalFlux / latentHeat};
}

// Cumulative transfers per square meter (kg, kg, J, kg). Positive net transfers enter the crust.
// The upper mantle receives exactly the opposite changes in mass, enthalpy and tracer.
struct Transfers {
    double frozen;
    double remelted;
    double netEnthalpy;
    double netRadiogenic;
};

inline Transfers advance(Transfers state, Transfers rate, double seconds) {
    return {state.frozen + seconds * rate.frozen, state.remelted + seconds * rate.remelted,
            state.netEnthalpy + seconds * rate.netEnthalpy, state.netRadiogenic + seconds * rate.netRadiogenic};
}

inline std::optional<Exchange> solve(Column initial, int divisions) {
    if (divisions <= 0 || !std::isfinite(initial.interfaceFluxWattsPerSquareMeter) ||
        initial.interfaceFluxWattsPerSquareMeter < 0.0 ||
        !interfaceRates(initial.thicknessMeters, initial.crustKelvin, mantleTemperatureKelvin, initial.surfaceKelvin,
                        initial.liquidusKelvin)) {
        return std::nullopt;
    }
    const double initialCrustMass = initial.thicknessMeters * density;
    const double initialMantleMass = columnMassPerSquareMeter - initialCrustMass;
    const double initialCrustEnthalpy = initialCrustMass * heatCapacity * initial.crustKelvin;
    const double initialMantleEnthalpy = initialMantleMass * mantleSpecificEnthalpy(mantleTemperatureKelvin);
    const double productEnthalpy = heatCapacity * productKelvin(initial.surfaceKelvin);
    const auto observe = [&](Transfers state) {
        const double mass = initialCrustMass + state.frozen - state.remelted;
        const double mantleEnthalpy = (initialMantleEnthalpy - state.netEnthalpy) / (columnMassPerSquareMeter - mass);
        return Exchange{mass / density,
                        state.frozen / density,
                        state.remelted / density,
                        (initialCrustMass * initialRadiogenicRatio + state.netRadiogenic) / mass,
                        (initialCrustEnthalpy + state.netEnthalpy) / (heatCapacity * mass),
                        mantleTemperature(mantleEnthalpy)};
    };
    const auto derivative = [&](Transfers state) -> std::optional<Transfers> {
        const auto column = observe(state);
        const auto rates = interfaceRates(column.thicknessMeters, column.crustKelvin, column.mantleKelvin,
                                          initial.surfaceKelvin, initial.liquidusKelvin);
        if (!rates) {
            return std::nullopt;
        }
        const double mass = density * column.thicknessMeters;
        const double mantleRatio =
            (columnMassPerSquareMeter - mass * column.radiogenicRatio) / (columnMassPerSquareMeter - mass);
        const double freezing =
            std::min(initial.interfaceFluxWattsPerSquareMeter, rates->stefanFluxWattsPerSquareMeter) /
            rates->heatReleasedJoulesPerKilogram;
        const double melting = rates->basalKilogramsPerSquareMeterSecond;
        return Transfers{freezing, melting, freezing * productEnthalpy - melting * heatCapacity * column.crustKelvin,
                         freezing * mantleRatio - melting * column.radiogenicRatio};
    };

    // Classical fourth-order Runge–Kutta (Driscoll & Braun, §6.4, eq. 6.4.15, docs/credits.md).
    // Both rates use the same stage state. No intermediate freeze-only or melt-only step.
    Transfers cumulative{};
    const double seconds = durationSeconds / divisions;
    for (int index = 0; index < divisions; ++index) {
        const auto first = derivative(cumulative);
        if (!first) {
            return std::nullopt;
        }
        const auto second = derivative(advance(cumulative, *first, 0.5 * seconds));
        if (!second) {
            return std::nullopt;
        }
        const auto third = derivative(advance(cumulative, *second, 0.5 * seconds));
        if (!third) {
            return std::nullopt;
        }
        const auto fourth = derivative(advance(cumulative, *third, seconds));
        if (!fourth) {
            return std::nullopt;
        }
        cumulative = advance(cumulative, *first, seconds / 6.0);
        cumulative = advance(cumulative, *second, seconds / 3.0);
        cumulative = advance(cumulative, *third, seconds / 3.0);
        cumulative = advance(cumulative, *fourth, seconds / 6.0);
    }
    if (!derivative(cumulative)) {
        return std::nullopt;
    }
    return observe(cumulative);
}

} // namespace derivean::simulation::test::phaseReference
