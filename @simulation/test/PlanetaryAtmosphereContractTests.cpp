#include "PlanetaryAtmosphereContractTests.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"
#include "planet/type/PlanetConfiguration.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runPlanetaryAtmosphereStateContractTests();
int runPlanetaryAtmosphereDynamicsContractTests();
int runPlanetaryAtmosphereTracerContractTests();

namespace {

int localFailureCount = 0;

void requireCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++localFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void testThermodynamicsSensibleHeatAndConvectiveContract() {
    const planet::PlanetConfiguration defaultConfiguration{};
    const planet::PlanetAtmosphereConfiguration& atmosphereConfiguration = defaultConfiguration.atmosphereConfiguration;
    const double gravity = defaultConfiguration.surfaceGravityMetersPerSecondSquared;
    const double specificGasConstant =
        planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double poissonExponent = planet::computeAtmospherePoissonExponent(atmosphereConfiguration);
    const double referenceColumnMass =
        planet::computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(atmosphereConfiguration, gravity);
    const double halfColumnMass = 0.5 * referenceColumnMass;
    const double equalSplitExnerRatio =
        planet::computeAtmosphereExnerPressureRatio(halfColumnMass, halfColumnMass, poissonExponent);
    const double expectedEqualSplitExnerRatio = std::pow(1.0 / 3.0, poissonExponent);

    requireCondition(
        !defaultConfiguration.physicsToggles.enablePlanetaryAtmosphere &&
            std::abs(specificGasConstant - 287.055022774) < 1.0e-6 &&
            std::abs(poissonExponent - (specificGasConstant / 1004.0)) < 1.0e-12 &&
            std::abs(referenceColumnMass - (101325.0 / 9.80665)) < 1.0e-9 &&
            std::abs(equalSplitExnerRatio - expectedEqualSplitExnerRatio) < 1.0e-14,
        "#383: Default atmosphere toggle is false and dry-gas constants / Exner ratio match SI 2019 definitions"
    );

    const double vacuumConductance = planet::computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
        atmosphereConfiguration, 0.0, 0.0, gravity, 288.0, 5.0
    );
    planet::PlanetAtmosphereConfiguration zeroSensibleConfiguration = atmosphereConfiguration;
    zeroSensibleConfiguration.sensibleHeatTransferCoefficient = 0.0;
    const double disabledConductance = planet::computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
        zeroSensibleConfiguration, halfColumnMass, halfColumnMass, gravity, 288.0, 5.0
    );
    const double seaLevelConductance = planet::computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
        atmosphereConfiguration, halfColumnMass, halfColumnMass, gravity, 288.0, 0.0
    );
    const double expectedSeaLevelDensity = 101325.0 / (specificGasConstant * 288.0);
    const double expectedSeaLevelConductance =
        expectedSeaLevelDensity * 1004.0 * atmosphereConfiguration.sensibleHeatTransferCoefficient *
        atmosphereConfiguration.minimumSurfaceWindSpeedMetersPerSecond;
    requireCondition(
        vacuumConductance == 0.0 && disabledConductance == 0.0 &&
            std::abs(seaLevelConductance - expectedSeaLevelConductance) / expectedSeaLevelConductance < 1.0e-14,
        "#383: Bulk aerodynamic sensible heat conductance vanishes at mass==0 or C_H==0 and matches Garratt (1992)"
    );

    const planet::DryConvectiveNeutralState stableState = planet::computeDryConvectiveNeutralState(
        halfColumnMass, halfColumnMass, 300.0, 260.0, 1004.0, poissonExponent
    );
    const planet::DryConvectiveNeutralState unstableState = planet::computeDryConvectiveNeutralState(
        halfColumnMass, halfColumnMass, 400.0, 220.0, 1004.0, poissonExponent
    );
    const double initialColumnEnthalpy = halfColumnMass * 1004.0 * (400.0 + 220.0);
    const double neutralColumnEnthalpy =
        halfColumnMass * 1004.0 *
        (unstableState.neutralLowerLayerTemperatureKelvin + unstableState.neutralUpperLayerTemperatureKelvin);
    const double lowerDeltaEnthalpy =
        halfColumnMass * 1004.0 * (unstableState.neutralLowerLayerTemperatureKelvin - 400.0);
    const double upperDeltaEnthalpy =
        halfColumnMass * 1004.0 * (unstableState.neutralUpperLayerTemperatureKelvin - 220.0);
    requireCondition(
        !stableState.isConvectivelyUnstable &&
            stableState.equilibriumEnergyTransferLowerToUpperJoulesPerSquareMeter == 0.0 &&
            unstableState.isConvectivelyUnstable &&
            unstableState.equilibriumEnergyTransferLowerToUpperJoulesPerSquareMeter > 0.0 &&
            std::abs(unstableState.neutralUpperLayerTemperatureKelvin -
                     unstableState.exnerPressureRatio * unstableState.neutralLowerLayerTemperatureKelvin) < 1.0e-12 &&
            std::abs(neutralColumnEnthalpy - initialColumnEnthalpy) / initialColumnEnthalpy < 1.0e-14 &&
            std::abs(lowerDeltaEnthalpy + upperDeltaEnthalpy) / initialColumnEnthalpy < 1.0e-14 &&
            std::abs(upperDeltaEnthalpy - unstableState.equilibriumEnergyTransferLowerToUpperJoulesPerSquareMeter) /
                upperDeltaEnthalpy < 1.0e-14,
        "#383: Dry adiabatic convective neutral state is one-sided, satisfies theta_1 == theta_2, and conserves enthalpy"
    );
}

void testTwoLayerGreyRadiationAndAnalyticEquilibrium() {
    const double gravity = 9.80665;
    planet::PlanetAtmosphereConfiguration atmosphereConfiguration{};
    const double referenceColumnMass =
        planet::computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(atmosphereConfiguration, gravity);
    const double halfColumnMass = 0.5 * referenceColumnMass;
    const double spaceTemperature = material::cosmicMicrowaveBackgroundTemperatureKelvin;

    // 1. Vacuum reduction (mass == 0).
    const planet::TwoLayerOpticalProperties vacuumOptics =
        planet::evaluateTwoLayerOpticalProperties(atmosphereConfiguration, 0.0, 0.0, gravity);
    const planet::TwoLayerRadiativeFluxes vacuumFluxes = planet::evaluateTwoLayerGreyRadiativeFluxes(
        vacuumOptics, 0.96, 0.30, 340.0, 288.0, 250.0, 210.0, spaceTemperature
    );
    const double expectedVacuumLongwave =
        material::computeRadiativeHeatFluxWattsPerSquareMeter(0.96, 288.0, spaceTemperature);
    requireCondition(
        vacuumOptics.lowerLayerLongwaveEmissivity == 0.0 &&
            vacuumOptics.upperLayerLongwaveEmissivity == 0.0 &&
            std::abs(vacuumFluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter - expectedVacuumLongwave) < 1.0e-12 &&
            std::abs(vacuumFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter + expectedVacuumLongwave) < 1.0e-12 &&
            vacuumFluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter == 0.0 &&
            vacuumFluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter == 0.0 &&
            std::abs(vacuumFluxes.surfaceAbsorbedShortwaveWattsPerSquareMeter - (0.70 * 340.0)) < 1.0e-12,
        "#383: Two-stream grey radiation reduces identically to vacuum Stefan-Boltzmann when mass == 0"
    );

    // 2. Isothermal Second-Law equilibrium and exact telescoping conservation.
    const planet::TwoLayerOpticalProperties earthOptics =
        planet::evaluateTwoLayerOpticalProperties(atmosphereConfiguration, halfColumnMass, halfColumnMass, gravity);
    const planet::TwoLayerRadiativeFluxes isothermalFluxes = planet::evaluateTwoLayerGreyRadiativeFluxes(
        earthOptics, 0.92, 0.25, 0.0, spaceTemperature, spaceTemperature, spaceTemperature, spaceTemperature
    );
    const planet::TwoLayerRadiativeFluxes generalFluxes = planet::evaluateTwoLayerGreyRadiativeFluxes(
        earthOptics, 0.92, 0.25, 340.0, 310.0, 270.0, 225.0, spaceTemperature
    );
    const double longwaveSumResidual =
        generalFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter +
        generalFluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter +
        generalFluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter +
        generalFluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter;
    const double shortwaveSumResidual =
        (generalFluxes.topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter +
         generalFluxes.topOfAtmosphereReflectedShortwaveWattsPerSquareMeter) -
        340.0;
    requireCondition(
        isothermalFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter == 0.0 &&
            isothermalFluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter == 0.0 &&
            isothermalFluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter == 0.0 &&
            isothermalFluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter == 0.0 &&
            std::abs(longwaveSumResidual) < 1.0e-11 &&
            std::abs(shortwaveSumResidual) < 1.0e-11,
        "#383: Two-stream grey fluxes satisfy exact Second-Law isothermal equilibrium and telescoping conservation"
    );

    // 3. Closed-form Pierrehumbert (2010) radiative equilibrium across optical depth sweep + opaque limit B_s = 3*S.
    constexpr double opticalDepthSweep[] = {0.0, 0.5, 1.8, 5.0, 20.0};
    double previousSurfaceEquilibrium = 0.0;
    bool equilibriumClosureValid = true;
    for (const double opticalDepth : opticalDepthSweep) {
        planet::PlanetAtmosphereConfiguration sweepConfiguration = atmosphereConfiguration;
        sweepConfiguration.longwaveOpticalDepth = opticalDepth;
        sweepConfiguration.shortwaveOpticalDepth = (opticalDepth > 0.0) ? 0.06 : 0.0;
        const planet::TwoLayerOpticalProperties optics =
            planet::evaluateTwoLayerOpticalProperties(sweepConfiguration, halfColumnMass, halfColumnMass, gravity);
        const planet::TwoLayerRadiativeEquilibrium equilibrium = planet::computeAnalyticTwoLayerRadiativeEquilibrium(
            optics, 0.94, 0.20, 340.0, spaceTemperature
        );
        const planet::TwoLayerRadiativeFluxes checkFluxes = planet::evaluateTwoLayerGreyRadiativeFluxes(
            optics,
            0.94,
            0.20,
            340.0,
            equilibrium.surfaceTemperatureKelvin,
            equilibrium.lowerLayerTemperatureKelvin,
            equilibrium.upperLayerTemperatureKelvin,
            spaceTemperature
        );
        const double surfaceNet =
            checkFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter +
            checkFluxes.surfaceAbsorbedShortwaveWattsPerSquareMeter;
        const double lowerNet =
            checkFluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter +
            checkFluxes.lowerLayerAbsorbedShortwaveWattsPerSquareMeter;
        const double upperNet =
            checkFluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter +
            checkFluxes.upperLayerAbsorbedShortwaveWattsPerSquareMeter;
        if (std::abs(surfaceNet) > 1.0e-10 || std::abs(lowerNet) > 1.0e-10 || std::abs(upperNet) > 1.0e-10 ||
            equilibrium.surfaceTemperatureKelvin <= previousSurfaceEquilibrium) {
            equilibriumClosureValid = false;
        }
        previousSurfaceEquilibrium = equilibrium.surfaceTemperatureKelvin;
    }

    planet::PlanetAtmosphereConfiguration opaqueConfiguration = atmosphereConfiguration;
    opaqueConfiguration.longwaveOpticalDepth = 60.0;
    opaqueConfiguration.shortwaveOpticalDepth = 0.0;
    const planet::TwoLayerOpticalProperties opaqueOptics =
        planet::evaluateTwoLayerOpticalProperties(opaqueConfiguration, halfColumnMass, halfColumnMass, gravity);
    const planet::TwoLayerRadiativeEquilibrium opaqueEquilibrium = planet::computeAnalyticTwoLayerRadiativeEquilibrium(
        opaqueOptics, 1.0, 0.0, 240.0, 0.0
    );
    const double opaqueSurfaceEmissionRatio =
        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        std::pow(opaqueEquilibrium.surfaceTemperatureKelvin, 4.0) / 240.0;
    requireCondition(
        equilibriumClosureValid && std::abs(opaqueSurfaceEmissionRatio - 3.0) < 1.0e-10,
        "#383: Analytic Pierrehumbert (2010) 2-layer equilibrium closes fluxes (<1e-10 W/m^2), warms monotonically, and hits B_s=3*S"
    );
}

} // namespace

int runPlanetaryAtmosphereContractTests() {
    localFailureCount = 0;
    testThermodynamicsSensibleHeatAndConvectiveContract();
    testTwoLayerGreyRadiationAndAnalyticEquilibrium();
    localFailureCount += runPlanetaryAtmosphereStateContractTests();
    localFailureCount += runPlanetaryAtmosphereDynamicsContractTests();
    localFailureCount += runPlanetaryAtmosphereTracerContractTests();
    return localFailureCount;
}

} // namespace derivean::simulation::test
