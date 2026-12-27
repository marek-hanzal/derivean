#include "SimulationTestSupport.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

void checkMeltingAndMonotonicity(int& failures) {
    for (const auto& equation : defaultMaterialEquationsOfState) {
        for (const double pressurePascals : {0.0, 1.0e9, 50.0e9, 150.0e9, 400.0e9}) {
            const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
            const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
            const double midpointKelvin = 0.5 * (solidusKelvin + liquidusKelvin);
            const double solidLiquidFraction = liquidMassFraction(solidusKelvin - 1.0, solidusKelvin, liquidusKelvin);
            const double halfLiquidFraction = liquidMassFraction(midpointKelvin, solidusKelvin, liquidusKelvin);
            const double fullLiquidFraction = liquidMassFraction(liquidusKelvin + 1.0, solidusKelvin, liquidusKelvin);

            requireSimulationCondition(failures, solidusKelvin < liquidusKelvin, "Liquidus exceeds solidus");
            requireSimulationCondition(failures, solidLiquidFraction == 0.0, "below solidus liquid fraction is zero");
            requireSimulationNear(failures, "midpoint melting fraction", halfLiquidFraction, 0.5, 1.0e-14, "kg/kg");
            requireSimulationCondition(failures, fullLiquidFraction == 1.0, "above liquidus liquid fraction is one");

            const double solidDensity =
                densityKilogramsPerCubicMeter(equation, pressurePascals, solidusKelvin - 1.0, solidLiquidFraction);
            const double liquidDensity =
                densityKilogramsPerCubicMeter(equation, pressurePascals, liquidusKelvin + 1.0, fullLiquidFraction);
            if (equation.meltingExpansionFraction < 0.0) {
                requireSimulationCondition(failures, liquidDensity > solidDensity,
                                           "Negative melting expansion contracts specific volume on melting (Ice Ih)");
            } else {
                requireSimulationCondition(failures, liquidDensity < solidDensity,
                                           "Melting and heating expand specific volume");
            }

            const double solidEnergy =
                specificInternalEnergyJoulesPerKilogram(equation, solidusKelvin - 1.0, solidLiquidFraction);
            const double halfEnergy =
                specificInternalEnergyJoulesPerKilogram(equation, midpointKelvin, halfLiquidFraction);
            const double liquidEnergy =
                specificInternalEnergyJoulesPerKilogram(equation, liquidusKelvin + 1.0, fullLiquidFraction);
            requireSimulationCondition(failures, liquidEnergy > halfEnergy && halfEnergy > solidEnergy,
                                       "Internal energy increases strictly across melting");
            requireSimulationCondition(failures, specificInternalEnergyJoulesPerKilogram(equation, 0.0, 0.0) == 0.0,
                                       "0 K ground state specific internal energy is zero");
        }

        double previousDensity = 0.0;
        for (const double pressurePascals : {0.0, 1.0e6, 1.0e9, 25.0e9, 100.0e9, 400.0e9, 1000.0e9}) {
            const auto [solidusKelvin, liquidusKelvin] =
                solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
            const double liquidFraction = liquidMassFraction(2000.0, solidusKelvin, liquidusKelvin);
            const double density = densityKilogramsPerCubicMeter(equation, pressurePascals, 2000.0, liquidFraction);
            requireSimulationCondition(failures, density > previousDensity,
                                       "Density increases strictly with pressure at fixed temperature");
            previousDensity = density;
        }

        double previousHotDensity = std::numeric_limits<double>::infinity();
        for (const double temperatureKelvin : {0.0, 300.0, 1000.0, 2000.0, 4000.0, 8000.0, 12000.0}) {
            const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, 50.0e9);
            const double liquidFraction = liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
            const double density = densityKilogramsPerCubicMeter(equation, 50.0e9, temperatureKelvin, liquidFraction);
            requireSimulationCondition(failures, density < previousHotDensity,
                                       "Density decreases strictly with temperature at fixed pressure");
            previousHotDensity = density;
        }
    }
}

void checkEquationOfStateCatalogAndHydrousDepression(int& failures) {
    const auto laws = defaultComponentLaws();
    requireSimulationCondition(failures, laws.size() == 7U, "Default planetary EOS catalog contains 7 species");

    // Verify Anderson-Gruneisen thermal expansion integral matches d/dP [integral(P)] == c(P)^2 across all species.
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        constexpr double probePressurePascals = 50.0e9;
        constexpr double deltaPressurePascals = 1.0e5;
        const double lowerIntegral =
            thermalExpansionPressureIntegralPascals(equation, probePressurePascals - deltaPressurePascals);
        const double upperIntegral =
            thermalExpansionPressureIntegralPascals(equation, probePressurePascals + deltaPressurePascals);
        const double numericalDerivative = (upperIntegral - lowerIntegral) / (2.0 * deltaPressurePascals);
        const double analyticFactor = thermalExpansionPressureFactor(equation, probePressurePascals);
        requireSimulationNear(failures, "d/dP thermalExpansionPressureIntegral matches c(P)^2", numericalDerivative,
                              analyticFactor, 1.0e-8 * analyticFactor, "dimensionless");
    }

    // Physical EOS bounds: sulfur T_melt < T_boil, water Ice Ih floats, basalt Q = 485 kJ/mol, peridotite solidus,
    // and T_liquidus(P) >= T_solidus(P) + meltingBand across 0..1000 GPa without crossing.
    requireSimulationCondition(failures,
                               sulfurEquationOfState.solidus.referenceTemperatureKelvin <
                                       sulfurEquationOfState.volatileCondensationTemperatureKelvin &&
                                   sulfurEquationOfState.solidus.referenceTemperatureKelvin < 400.0 &&
                                   sulfurEquationOfState.volatileCondensationTemperatureKelvin > 700.0,
                               "Elemental sulfur obeys T_melt (388.36 K) < T_boil (717.76 K)");
    requireSimulationCondition(
        failures,
        waterEquationOfState.component == waterComponent &&
            waterEquationOfState.conservedChemicalFamily == hydrousChemicalFamily &&
            waterEquationOfState.solidus.referenceTemperatureKelvin <
                waterEquationOfState.volatileCondensationTemperatureKelvin &&
            std::abs(waterEquationOfState.solidus.referenceTemperatureKelvin - 273.15) < 1.0e-9 &&
            std::abs(waterEquationOfState.volatileCondensationTemperatureKelvin - 373.15) < 1.0e-9 &&
            std::abs(waterEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin - 4184.0) < 1.0e-9 &&
            std::abs(waterEquationOfState.referenceDensityKilogramsPerCubicMeter - 916.7) < 1.0e-9,
        "Water (H2O) EOS registers hydrousChemicalFamily = 4U and obeys T_melt (273.15 K) < T_boil (373.15 K)");

    // Verify Katz, Spiegelman & Langmuir (2003, Eq. 16-17) & Grove et al. (2006) hydrous solidus depression law:
    // exact 0.0 K at 0 wt%, strict monotonicity, ~150-350 K depression across 0.5-3.0 wt% H2O, and 380 K cap.
    const double dryDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(0.0);
    const double halfPercentDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(0.5);
    const double onePercentDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(1.0);
    const double twoPercentDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(2.0);
    const double threePercentDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(3.0);
    const double saturatedDepressionKelvin = evaluateBulkRockHydrousSolidusDepressionKelvin(10.0);
    requireSimulationCondition(
        failures,
        dryDepressionKelvin == 0.0 && evaluateMeltHydrousSolidusDepressionKelvin(0.0) == 0.0 &&
            halfPercentDepressionKelvin > 80.0 && onePercentDepressionKelvin > 150.0 &&
            onePercentDepressionKelvin < 250.0 && twoPercentDepressionKelvin > 200.0 &&
            twoPercentDepressionKelvin < 350.0 && halfPercentDepressionKelvin < onePercentDepressionKelvin &&
            onePercentDepressionKelvin < twoPercentDepressionKelvin &&
            twoPercentDepressionKelvin <= threePercentDepressionKelvin &&
            threePercentDepressionKelvin <= maximumHydrousSolidusDepressionKelvin &&
            saturatedDepressionKelvin == maximumHydrousSolidusDepressionKelvin,
        "Katz et al. (2003) hydrous solidus depression gives 0.0 K dry, monotonic ~150-350 K across 1-2.5 wt%, "
        "and caps cleanly at 380 K");

    requireSimulationNear(failures, "Basalt dry diabase creep activation energy (Mackwell et al. 1998)",
                          basaltEquationOfState.solidActivationEnergyJoulesPerMole, 4.85e5, 1.0, "J/mol");
    const double peridotiteSolidusThreeGigapascals = solidusTemperatureKelvin(forsteriteEquationOfState, 3.0e9);
    requireSimulationCondition(failures,
                               peridotiteSolidusThreeGigapascals > 1680.0 && peridotiteSolidusThreeGigapascals < 1740.0,
                               "Dry peridotite solidus at 3 GPa aligns with Katz et al. (2003) (~1703-1712 K)");
    const double peridotiteLiquidusCoreMantleBoundary = liquidusTemperatureKelvin(forsteriteEquationOfState, 135.0e9);
    requireSimulationCondition(
        failures, peridotiteLiquidusCoreMantleBoundary >= 5250.0 && peridotiteLiquidusCoreMantleBoundary <= 5550.0,
        "Dry peridotite liquidus at 135 GPa aligns with Fiquet et al. (2010) (5400 +/- 150 K)");
    const double basaltSolidusTenGigapascals = solidusTemperatureKelvin(basaltEquationOfState, 10.0e9);
    requireSimulationCondition(
        failures, basaltSolidusTenGigapascals >= 1980.0 && basaltSolidusTenGigapascals <= 2120.0,
        "Anhydrous MORB basalt solidus at 10 GPa aligns with Yasuda et al. (1994) (~2020-2050 K)");
    requireSimulationNear(failures, "Basalt plagioclase-out eclogite boundary (Ito & Kennedy 1971)",
                          basaltEquationOfState.metamorphicTransitionPressurePascals, 1.85e9, 1.0, "Pa");
    requireSimulationNear(failures, "Basalt plagioclase-out eclogite Clapeyron slope (Ito & Kennedy 1971)",
                          basaltEquationOfState.metamorphicClapeyronSlopePascalsPerKelvin, 2.0e6, 1.0, "Pa/K");

    // Ice Ih floats on liquid H2O at 1 bar / 273 K (IAPWS R10-06 / Feistel & Wagner 2006: -8.3% melting contraction).
    constexpr double oneBarPascals = 1.0e5;
    const auto [waterSolidusKelvin, waterLiquidusKelvin] =
        solidusAndLiquidusTemperaturesKelvin(waterEquationOfState, oneBarPascals);
    const double iceLiquidFraction = liquidMassFraction(273.0, waterSolidusKelvin, waterLiquidusKelvin);
    const double liquidWaterFraction = liquidMassFraction(294.0, waterSolidusKelvin, waterLiquidusKelvin);
    const double iceDensity =
        densityKilogramsPerCubicMeter(waterEquationOfState, oneBarPascals, 273.0, iceLiquidFraction);
    const double liquidWaterDensity =
        densityKilogramsPerCubicMeter(waterEquationOfState, oneBarPascals, 294.0, liquidWaterFraction);
    requireSimulationCondition(
        failures,
        waterEquationOfState.meltingExpansionFraction < -0.07 && iceLiquidFraction == 0.0 &&
            liquidWaterFraction == 1.0 && iceDensity < 0.95 * liquidWaterDensity &&
            std::abs(iceDensity - 916.7) < 10.0 && std::abs(liquidWaterDensity - 999.7) < 10.0,
        "Solid H2O ice (~916.7 kg/m^3) has lower density than liquid H2O (~999.7 kg/m^3) at 1 bar / 273 K "
        "(ice floats)");

    bool allLiquidusAboveSolidus = true;
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (!equation.liquidus) {
            continue;
        }
        for (const double pressure : {0.0, 3.0e9, 25.0e9, 136.0e9, 400.0e9, 1000.0e9}) {
            const double rawSolidus = evaluateSimonGlatzelCurveKelvin(equation.solidus, pressure);
            const double rawLiquidus = evaluateSimonGlatzelCurveKelvin(*equation.liquidus, pressure);
            allLiquidusAboveSolidus &= (rawLiquidus >= rawSolidus + equation.meltingBandKelvin * (1.0 - 1.0e-12));
        }
    }
    requireSimulationCondition(failures, allLiquidusAboveSolidus,
                               "Raw Simon-Glatzel T_liquidus(P) >= T_solidus(P) + meltingBand across 0..1000 GPa");
}
} // namespace

int runThermodynamicsTests() {
    int failures = 0;
    checkMeltingAndMonotonicity(failures);
    checkEquationOfStateCatalogAndHydrousDepression(failures);
    return failures;
}
} // namespace derivean::simulation::test
