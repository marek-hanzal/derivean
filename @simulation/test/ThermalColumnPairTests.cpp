#include "conductive-heat-exchange/fn/ExchangeConductiveHeat.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "thermal-column/fn/AdvanceThermalColumn.hpp"
#include "thermal-column-pair/fn/EvaluateThermalColumnPair.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runThermalColumnPairTests() {
    using conductiveHeatExchange::exchangeConductiveHeat;
    using namespace thermalColumnPair;
    const auto& reference = thermalSphere::referenceThermalSphere;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Thermal column pair: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected, double tolerance) {
        return std::abs(actual - expected) <= tolerance;
    };

    // A radiating cell starting just above the liquidus must accept a step into the melting interval.
    for (double slope : std::array{0.8, 0.9, 12.0}) {
        auto material = reference;
        const auto meltingRange = material.phaseChange.liquidusKelvin - material.phaseChange.solidusKelvin;
        material.phaseChange.fusionEnthalpyJoulesPerKilogram = slope * material.specificHeatCapacityJoulesPerKilogramKelvin * meltingRange;
        constexpr double cellThicknessMeters = 10.0;
        constexpr double stepSeconds = 30000.0;
        const double startingTemperature = material.phaseChange.liquidusKelvin + 0.01;
        const double arealCapacity = material.densityKilogramsPerCubicMeter *
            material.specificHeatCapacityJoulesPerKilogramKelvin * cellThicknessMeters;
        const double resistance = 0.5 * cellThicknessMeters / material.thermalConductivityWattsPerMeterKelvin;
        std::array shells{radialCooling::RadialThermalShell{
            .midpointDepthMeters = 0.5 * cellThicknessMeters,
            .heatCapacityJoulesPerSquareMeterKelvin = arealCapacity,
            .temperatureDropKelvin = material.initialTemperatureKelvin - startingTemperature,
        }};
        const auto surfaceTemperature = thermalColumn::advanceThermalColumn(shells, material, resistance, stepSeconds);
        const double finalTemperature = material.initialTemperatureKelvin - shells.front().temperatureDropKelvin;
        const double measuredLoss = arealCapacity *
            (startingTemperature - finalTemperature + slope * (material.phaseChange.liquidusKelvin - finalTemperature));
        check(surfaceTemperature && finalTemperature > material.phaseChange.solidusKelvin &&
            finalTemperature < material.phaseChange.liquidusKelvin && near(measuredLoss,
                stepSeconds * material::computeRadiativeHeatFluxWattsPerSquareMeter(material.emissivity, *surfaceTemperature, 0.0), 0.02),
            "radiating phase crossings converge and conserve sensible and latent energy at stronger latent slopes");
    }

    // Both cells are above the liquidus. The implicit Fourier step divides the 1000 K gap by three.
    const auto sensible = exchangeConductiveHeat(reference, 0.0, 1000.0, 10.0, 2.0, 5.0);
    check(sensible && near(sensible->firstTemperatureDropKelvin, 1000.0 / 3.0, 1e-10) &&
        near(sensible->secondTemperatureDropKelvin, 2000.0 / 3.0, 1e-10) &&
        near(sensible->firstToSecondJoulesPerSquareMeter, 10000.0 / 3.0, 1e-10),
        "same-phase exchange matches the analytic implicit Fourier step");

    const auto melting = exchangeConductiveHeat(reference, 1900.0, 2700.0, 10.0, 2.0, 10.0);
    const auto reverse = exchangeConductiveHeat(reference, 2700.0, 1900.0, 10.0, 2.0, 10.0);
    const auto enthalpyInEquivalentKelvin = [&](double temperature) {
        const auto& phase = reference.phaseChange;
        const double meltFraction = std::clamp(
            (temperature - phase.solidusKelvin) / (phase.liquidusKelvin - phase.solidusKelvin), 0.0, 1.0);
        return temperature + meltFraction * phase.fusionEnthalpyJoulesPerKilogram /
            reference.specificHeatCapacityJoulesPerKilogramKelvin;
    };
    if (melting && reverse) {
        const double hot = reference.initialTemperatureKelvin - melting->firstTemperatureDropKelvin;
        const double cold = reference.initialTemperatureKelvin - melting->secondTemperatureDropKelvin;
        const double transferred = melting->firstToSecondJoulesPerSquareMeter;
        check(hot < reference.phaseChange.liquidusKelvin && cold > reference.phaseChange.solidusKelvin && hot > cold &&
            near(10.0 * (enthalpyInEquivalentKelvin(2100.0) - enthalpyInEquivalentKelvin(hot)), transferred, 1e-8) &&
            near(10.0 * (enthalpyInEquivalentKelvin(cold) - enthalpyInEquivalentKelvin(1300.0)), transferred, 1e-8) &&
            near(20.0 * (hot - cold), transferred, 1e-8) &&
            melting->firstTemperatureDropKelvin == reverse->secondTemperatureDropKelvin &&
            melting->secondTemperatureDropKelvin == reverse->firstTemperatureDropKelvin &&
            transferred == -reverse->firstToSecondJoulesPerSquareMeter,
            "phase crossings conserve enthalpy through both cells, enforce Fourier work, and reflect under reversal");
    } else {
        check(false, "phase-crossing exchange returns finite states");
    }

    // One year of sensible diffusion defines the scale of the native shallow columns.
    constexpr double yearSeconds = 365.25 * 24.0 * 60.0 * 60.0;
    const double diffusivity = reference.thermalConductivityWattsPerMeterKelvin /
        (reference.densityKilogramsPerCubicMeter * reference.specificHeatCapacityJoulesPerKilogramKelvin);
    const ThermalColumnPairConfiguration configuration{
        reference, std::sqrt(diffusivity * yearSeconds), reference.initialTemperatureKelvin,
        reference.phaseChange.liquidusKelvin, yearSeconds / 64.0,
    };
    const auto initial = evaluateThermalColumnPair(configuration, 0.0);
    const auto evolved = evaluateThermalColumnPair(configuration, yearSeconds);
    auto refined = configuration;
    refined.maximumStepSeconds *= 0.5;
    const auto fine = evaluateThermalColumnPair(refined, yearSeconds);
    if (initial && evolved && fine) {
        const double lateral = evolved->firstToSecondJoulesPerSquareMeter;
        const double firstLoss = initial->first.storedEnergyJoulesPerSquareMeter - evolved->first.storedEnergyJoulesPerSquareMeter;
        const double secondLoss = initial->second.storedEnergyJoulesPerSquareMeter - evolved->second.storedEnergyJoulesPerSquareMeter;
        const double initialEnergy = initial->first.storedEnergyJoulesPerSquareMeter + initial->second.storedEnergyJoulesPerSquareMeter;
        const double energyTolerance = initialEnergy * 1e-12;
        check(lateral > 0.0 && evolved->first.emittedEnergyJoulesPerSquareMeter > 0.0 &&
            evolved->second.emittedEnergyJoulesPerSquareMeter > 0.0 &&
            near(firstLoss, evolved->first.emittedEnergyJoulesPerSquareMeter + lateral, energyTolerance) &&
            near(secondLoss, evolved->second.emittedEnergyJoulesPerSquareMeter - lateral, energyTolerance) &&
            near(evolved->energyResidualJoulesPerSquareMeter, 0.0, energyTolerance),
            "each column's ledger closes independently with its radiation and its sign of the lateral exchange");
        check(near(evolved->first.upperTemperatureKelvin, fine->first.upperTemperatureKelvin, 0.005 * fine->first.upperTemperatureKelvin) &&
            near(evolved->second.lowerTemperatureKelvin, fine->second.lowerTemperatureKelvin, 0.005 * fine->second.lowerTemperatureKelvin) &&
            near(lateral, fine->firstToSecondJoulesPerSquareMeter, 0.005 * fine->firstToSecondJoulesPerSquareMeter),
            "halving the laboratory substep keeps the temperatures and lateral transfer within half a percent");
    } else {
        check(false, "the native pair and its refined run reach the one-year checkpoint");
    }
    auto equal = configuration;
    equal.secondInitialTemperatureKelvin = equal.firstInitialTemperatureKelvin;
    const auto uniform = evaluateThermalColumnPair(equal, yearSeconds);
    check(uniform && uniform->firstToSecondJoulesPerSquareMeter == 0.0 &&
        uniform->first.upperTemperatureKelvin == uniform->second.upperTemperatureKelvin,
        "identical radiating columns exchange no lateral heat");
    auto insulated = configuration;
    insulated.materialReference.emissivity = 0.0;
    const auto closed = evaluateThermalColumnPair(insulated, yearSeconds);
    check(closed && closed->first.emittedEnergyJoulesPerSquareMeter == 0.0 &&
        closed->second.emittedEnergyJoulesPerSquareMeter == 0.0 && closed->firstToSecondJoulesPerSquareMeter > 0.0 &&
        closed->second.upperTemperatureKelvin > insulated.secondInitialTemperatureKelvin,
        "insulating the top leaves only the exchange between the columns");
    return failures;
}

} // namespace derivean::simulation::test
