#include "SimulationTestSupport.hpp"

#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/schema/PlanetInteriorConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runRadiogenicHeatingTests() {
    int failureCount = 0;
    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    const interior::PlanetInteriorConfiguration interiorConfiguration{};

    const double powerYear0 = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, 0.0);
    const double powerPresent = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
        interiorConfiguration, interiorConfiguration.radiogenicReferenceAgeSeconds);
    const double bulkSilicateEarthMass = secularThermal::mantleTotalMassKilograms;
    const double powerYear0Terawatts = (powerYear0 * bulkSilicateEarthMass) * 1.0e-12;
    const double powerPresentTerawatts = (powerPresent * bulkSilicateEarthMass) * 1.0e-12;
    const double energyFirstHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 0.0, 100.0e6 * secondsPerJulianYear);
    const double energySecondHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 100.0e6 * secondsPerJulianYear, 100.0e6 * secondsPerJulianYear);
    const double energyFullTwoHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 0.0, 200.0e6 * secondsPerJulianYear);
    const double radiogenicSemigroupError =
        std::abs((energyFirstHundredMillionYears + energySecondHundredMillionYears) -
                 energyFullTwoHundredMillionYears) /
        energyFullTwoHundredMillionYears;

    interior::PlanetInteriorConfiguration singleIsotopeConfiguration{};
    singleIsotopeConfiguration.uranium238PresentPowerWattsPerKilogram = 0.0;
    singleIsotopeConfiguration.uranium235PresentPowerWattsPerKilogram = 0.0;
    singleIsotopeConfiguration.thorium232PresentPowerWattsPerKilogram = 0.0;
    singleIsotopeConfiguration.potassium40PresentPowerWattsPerKilogram = 1.0e-12;
    const double oneHalfLifeEarlier = singleIsotopeConfiguration.radiogenicReferenceAgeSeconds -
                                      singleIsotopeConfiguration.potassium40HalfLifeSeconds;
    const double doubledPower =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(singleIsotopeConfiguration, oneHalfLifeEarlier);
    const double decayConstant = std::numbers::ln2 / singleIsotopeConfiguration.potassium40HalfLifeSeconds;
    const double crossoverDeltaBelow = 0.99e-7 / decayConstant;
    const double crossoverDeltaAbove = 1.01e-7 / decayConstant;
    const double integralBelow = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        singleIsotopeConfiguration, 0.0, crossoverDeltaBelow);
    const double integralAbove = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        singleIsotopeConfiguration, 0.0, crossoverDeltaAbove);
    const double analyticBelow =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(singleIsotopeConfiguration, 0.0) *
        (-std::expm1(-decayConstant * crossoverDeltaBelow) / decayConstant);
    const double analyticAbove =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(singleIsotopeConfiguration, 0.0) *
        (-std::expm1(-decayConstant * crossoverDeltaAbove) / decayConstant);

    interior::PlanetInteriorConfiguration disabledRadiogenicConfiguration = interiorConfiguration;
    disabledRadiogenicConfiguration.enableRadiogenicDecay = false;
    const double quietNan = std::numeric_limits<double>::quiet_NaN();
    const bool lowLevelRadiogenicValid =
        std::abs(doubledPower - 2.0e-12) < 1.0e-26 &&
        std::abs(integralBelow - analyticBelow) < 1.0e-12 * analyticBelow &&
        std::abs(integralAbove - analyticAbove) < 1.0e-12 * analyticAbove &&
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(disabledRadiogenicConfiguration, 0.0) == 0.0 &&
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, quietNan) == 0.0 &&
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfiguration, 0.0, 0.0) == 0.0 &&
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfiguration, 0.0, -10.0) == 0.0 &&
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfiguration, quietNan, 10.0) ==
            0.0 &&
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfiguration, 0.0, quietNan) == 0.0;
    requireSimulationCondition(failureCount,
                               powerYear0Terawatts > 90.0 && powerYear0Terawatts < 130.0 &&
                                   powerPresentTerawatts > 18.0 && powerPresentTerawatts < 24.0 &&
                                   radiogenicSemigroupError < 1.0e-14 && lowLevelRadiogenicValid,
                               "4-isotope BSE radiogenic power (~105 TW -> ~20.9 TW), half-life law, Taylor/expm1 "
                               "continuity, and non-finite guards hold");
    return failureCount;
}

} // namespace derivean::simulation::test
