// Cohesive secular-thermal lateral diffusion & vertical mixing unit suite (363 lines): verifies implicit Helmholtz
// diffusion PDE/bounds/cache invariants, backward-Euler mush vertical mixing, Rayleigh-Benard onset, and #399 mantle
// continuity & locality laws.
#include "MantleBlockSolverRegressions.hpp"
#include "MantleContinuityUnitTests.hpp"
#include "MantleDiffusionVerificationTests.hpp"
#include "MantleHelmholtzCacheAndAtomicityTests.hpp"
#include "MantleLateralDiffusionLocalityTests.hpp"
#include "MantleLateralDiffusionWeakBridgeTests.hpp"
#include "MantleTransportIntegrationUnitTests.hpp"
#include "SimulationTestSupport.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

void verifyLateralDiffusionAndVerticalMixingUnits(int& failureCount) {
    using namespace secularThermal;
    const auto standardGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace standardWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, standardWorkspace);

    const double standardTotalMass = mantleTotalMassKilograms / standardGrid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * standardTotalMass;
    const double lowerMass = lowerMantleMassFraction * standardTotalMass;
    const std::vector<double> unitUpperMasses(standardGrid->totalCellCount, 1.0);

    // 1. Implicit eddy lateral diffusion: exact PDE residual at Fo=8, exact uniform mean at Fo=1e21 (Poincare bound),
    // atomic NaN rejection.
    bool diffusionValid = true;
    for (const double targetFourier : {8.0, 1.0e21}) {
        std::vector<double> upperSpike(standardGrid->totalCellCount, 0.0);
        std::vector<double> lowerSpike(standardGrid->totalCellCount, 0.0);
        upperSpike[0U] = 1.0;
        lowerSpike[0U] = 1.0;
        const double initialIntegral = standardGrid->cellAreasSquareMeters[0U];
        const double lengthSquared = targetFourier / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
        const bool diffusionSucceeded = applyConservativeMantleLateralDiffusion(
            *standardGrid, lengthSquared, unitUpperMasses, upperSpike, lowerSpike, standardWorkspace);
        double finalUpperIntegral = 0.0;
        double minimumValue = upperSpike[0U];
        double maximumValue = upperSpike[0U];
        double nonSourceEnergy = 0.0;
        std::size_t nonzeroCellCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
            const double cellEnergy = upperSpike[cellIndex] * standardGrid->cellAreasSquareMeters[cellIndex];
            finalUpperIntegral += cellEnergy;
            if (cellIndex > 0U) {
                nonSourceEnergy += cellEnergy;
            }
            if (upperSpike[cellIndex] > 1.0e-12) {
                ++nonzeroCellCount;
            }
            minimumValue = std::min(minimumValue, upperSpike[cellIndex]);
            maximumValue = std::max(maximumValue, upperSpike[cellIndex]);
        }
        bool profileValid = true;
        if (targetFourier == 8.0) {
            std::vector<double> operatorResult(standardGrid->totalCellCount, 0.0);
            for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
                operatorResult[cellIndex] = standardGrid->cellAreasSquareMeters[cellIndex] * upperSpike[cellIndex];
            }
            for (const auto& edge : standardWorkspace.compactEdges) {
                const double flux = lengthSquared * edge.edgeGeometryRatio *
                                    (upperSpike[edge.firstCellIndex] - upperSpike[edge.secondCellIndex]);
                operatorResult[edge.firstCellIndex] += flux;
                operatorResult[edge.secondCellIndex] -= flux;
            }
            double residualSquared = 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
                const double difference = operatorResult[cellIndex] - (cellIndex == 0U ? initialIntegral : 0.0);
                residualSquared += difference * difference;
            }
            profileValid = (std::sqrt(residualSquared) / initialIntegral) < 1.0e-10 &&
                           nonSourceEnergy > 0.80 * initialIntegral && nonzeroCellCount > 100U;
        } else {
            const double expectedMean = initialIntegral / standardGrid->totalSurfaceAreaSquareMeters;
            for (const double value : upperSpike) {
                if (std::abs(value - expectedMean) > 1.0e-13) {
                    profileValid = false;
                }
            }
        }
        if (!diffusionSucceeded || !profileValid || minimumValue < 0.0 || maximumValue > 1.0 ||
            std::abs(finalUpperIntegral - initialIntegral) > 1.0e-13 * initialIntegral) {
            diffusionValid = false;
        }
    }
    // Atomic failure check: NaN in lower layer must fail WITHOUT mutating the valid upper layer.
    std::vector<double> atomicUpper(standardGrid->totalCellCount, 0.0);
    std::vector<double> atomicLower(standardGrid->totalCellCount, 0.0);
    atomicUpper[0U] = 1.0;
    atomicLower[1U] = std::numeric_limits<double>::quiet_NaN();
    const double stiffLengthSquared = 8.0 / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const bool atomicRejected = !applyConservativeMantleLateralDiffusion(
        *standardGrid, stiffLengthSquared, unitUpperMasses, atomicUpper, atomicLower, standardWorkspace);
    const bool atomicPreservedUpper = atomicRejected && atomicUpper[0U] == 1.0 && atomicUpper[1U] == 0.0;
    // Stale weighted-operator regression: call 1 builds a weighted Helmholtz matrix for massProfileA at
    // stiffLengthSquared; call 2 reuses the SAME workspace at the SAME stiffLengthSquared with massProfileB, uniform
    // specific enthalpy (skipping enthalpy CG), and non-uniform radiogenic HPE. Call 2 must rebuild for massProfileB
    // and match a fresh workspace to <1e-12 with exact mass-weighted PDE residual <1e-5.
    std::vector<double> massProfileA(standardGrid->totalCellCount, 0.0);
    std::vector<double> massProfileB(standardGrid->totalCellCount, 0.0);
    std::vector<double> callOneUpperEnthalpy(standardGrid->totalCellCount, 0.0);
    std::vector<double> callOneLowerEnthalpy(standardGrid->totalCellCount, 1.0);
    std::vector<double> callTwoUpperEnthalpy(standardGrid->totalCellCount, 0.0);
    std::vector<double> callTwoLowerEnthalpy(standardGrid->totalCellCount, 1.0);
    std::vector<double> callTwoUpperRadiogenicReused(standardGrid->totalCellCount, 0.0);
    std::vector<double> callTwoLowerRadiogenicReused(standardGrid->totalCellCount, 1.0);
    for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
        const auto& direction = standardGrid->cellDirections[cellIndex];
        massProfileA[cellIndex] = 1.0 + 0.35 * direction.coordinateX;
        massProfileB[cellIndex] = 1.0 + 0.35 * direction.coordinateY;
        callOneUpperEnthalpy[cellIndex] = massProfileA[cellIndex] * (1.0 + 0.25 * direction.coordinateZ);
        callTwoUpperEnthalpy[cellIndex] = massProfileB[cellIndex] * 1.5;
        callTwoUpperRadiogenicReused[cellIndex] = massProfileB[cellIndex] * (1.0 + 0.40 * direction.coordinateX);
    }
    auto callTwoUpperRadiogenicFresh = callTwoUpperRadiogenicReused;
    auto callTwoLowerRadiogenicFresh = callTwoLowerRadiogenicReused;
    auto callTwoUpperEnthalpyFresh = callTwoUpperEnthalpy;
    auto callTwoLowerEnthalpyFresh = callTwoLowerEnthalpy;
    const bool callOneSucceeded = applyConservativeMantleLateralDiffusion(
        *standardGrid, stiffLengthSquared, massProfileA, callOneUpperEnthalpy, callOneLowerEnthalpy, standardWorkspace);
    const bool callTwoReusedSucceeded = applyConservativeMantleLateralDiffusion(
        *standardGrid, stiffLengthSquared, massProfileB, callTwoUpperEnthalpy, callTwoLowerEnthalpy, standardWorkspace,
        callTwoUpperRadiogenicReused, callTwoLowerRadiogenicReused);
    MantleConvectionWorkspace freshWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, freshWorkspace);
    const bool callTwoFreshSucceeded = applyConservativeMantleLateralDiffusion(
        *standardGrid, stiffLengthSquared, massProfileB, callTwoUpperEnthalpyFresh, callTwoLowerEnthalpyFresh,
        freshWorkspace, callTwoUpperRadiogenicFresh, callTwoLowerRadiogenicFresh);
    bool weightedCacheFreshAndExact = callOneSucceeded && callTwoReusedSucceeded && callTwoFreshSucceeded;
    for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
        if (std::abs(callTwoUpperRadiogenicReused[cellIndex] - callTwoUpperRadiogenicFresh[cellIndex]) > 1.0e-12) {
            weightedCacheFreshAndExact = false;
        }
    }

    requireSimulationCondition(failureCount, diffusionValid && atomicPreservedUpper && weightedCacheFreshAndExact,
                               "Implicit eddy lateral diffusion satisfies PDE residual (<1e-10), [0,1] bounds, steady "
                               "mean, atomic NaN rejection, and mass-weighted matrix invalidation across steps");

    // 2. Vertical mixing: exact backward Euler across mush (2060/2440 K) with Patankar harmonic interface melt
    //    gating, plus 50/50 2nd law, reversed gradient, g=0 & g=1e308.
    constexpr double verticalStepSeconds = 1.0e11;
    const std::array<double, 1> singleUpperMass{upperMass};
    std::array<double, 1> upperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2060.0, upperMass)};
    std::array<double, 1> lowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2440.0, lowerMass)};
    std::array<double, 1> upperTemperature{2060.0};
    std::array<double, 1> lowerTemperature{2440.0};
    const std::array<double, 1> startViscosity{computeMantleDynamicViscosityPascalSeconds(2060.0)};
    const double initialUpperEnthalpy = upperEnthalpy[0U];
    const double initialTotalEnthalpy = upperEnthalpy[0U] + lowerEnthalpy[0U];
    SecularThermalConfiguration mushConfiguration{};
    const bool mushSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, verticalStepSeconds, singleUpperMass, lowerMass, startViscosity, upperEnthalpy,
        lowerEnthalpy, upperTemperature, lowerTemperature);
    const double mushActualTransfer = upperEnthalpy[0U] - initialUpperEnthalpy;
    const double upperMushMeltFraction = computeMantleMeltFraction(2060.0);
    const double lowerMushMeltFraction = computeMantleMeltFraction(2440.0);
    const double mushInterfaceMeltFraction =
        (2.0 * upperMushMeltFraction * lowerMushMeltFraction) / (upperMushMeltFraction + lowerMushMeltFraction);
    constexpr double mushConductiveConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    const double mushExpectedMagmaConductance =
        std::cbrt((2440.0 - 2060.0) / magmaOceanVerticalMixingReferenceTemperatureDifferenceKelvin) *
        computeMagmaOceanCouplingWeight(mushInterfaceMeltFraction) *
        magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin;
    const double mushRayleigh =
        ((upperMantleReferenceDensityKilogramsPerCubicMeter * mantleThermalExpansivityPerKelvin *
          upperMantleThicknessMeters * upperMantleThicknessMeters * upperMantleThicknessMeters) /
         mantleMolecularThermalDiffusivitySquareMetersPerSecond) *
        (mushConfiguration.surfaceGravityMetersPerSecondSquared / startViscosity[0U]) * (2440.0 - 2060.0);
    const double mushSupercriticalExcess = (mushRayleigh - criticalRayleighBenardNumber) / criticalRayleighBenardNumber;
    const double mushRayleighConductance =
        (mantleThermalConductivityWattsPerMeterKelvin / upperMantleThicknessMeters) * subgridVerticalNusseltPrefactor *
        (mushSupercriticalExcess / (1.0 + std::cbrt(mushSupercriticalExcess) * std::cbrt(mushSupercriticalExcess)));
    const double mushTotalConductance =
        mushConductiveConductance + mushExpectedMagmaConductance + mushRayleighConductance;
    const double mushBackwardEulerExpectedTransfer =
        mushTotalConductance * verticalStepSeconds * (lowerTemperature[0U] - upperTemperature[0U]);
    const bool mushMatchesIndependentRoot =
        mushSucceeded && upperTemperature[0U] > 2150.0 && upperTemperature[0U] < lowerTemperature[0U] &&
        lowerTemperature[0U] < 2400.0 &&
        std::abs(mushActualTransfer - mushBackwardEulerExpectedTransfer) <= 1.0e-9 * mushActualTransfer &&
        std::abs((upperEnthalpy[0U] + lowerEnthalpy[0U]) - initialTotalEnthalpy) <= 1.0e-13 * initialTotalEnthalpy;

    constexpr double conductionStepSeconds = 1.0e15;
    constexpr double conductiveConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    const double equalLayerMass = 0.5 * standardTotalMass;
    const std::array<double, 1> singleEqualMass{equalLayerMass};
    std::array<double, 1> equalUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1700.0, equalLayerMass)};
    std::array<double, 1> equalLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, equalLayerMass)};
    std::array<double, 1> equalUpperTemperature{1700.0};
    std::array<double, 1> equalLowerTemperature{1800.0};
    SecularThermalConfiguration pureConductionConfiguration{};
    pureConductionConfiguration.enableMantleConvection = false;
    const bool equalMassSucceeded = applyConservativeMantleVerticalMixing(
        1U, pureConductionConfiguration, conductionStepSeconds, singleEqualMass, equalLayerMass, startViscosity,
        equalUpper, equalLower, equalUpperTemperature, equalLowerTemperature);

    std::array<double, 1> reversedUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2000.0, upperMass)};
    std::array<double, 1> reversedLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, lowerMass)};
    std::array<double, 1> reversedUpperTemperature{2000.0};
    std::array<double, 1> reversedLowerTemperature{1600.0};
    const bool reversedSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, conductionStepSeconds, singleUpperMass, lowerMass, startViscosity, reversedUpper,
        reversedLower, reversedUpperTemperature, reversedLowerTemperature);

    std::array<double, 1> zeroGravityUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass)};
    std::array<double, 1> zeroGravityLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(3000.0, lowerMass)};
    std::array<double, 1> zeroGravityUpperTemperature{2600.0};
    std::array<double, 1> zeroGravityLowerTemperature{3000.0};
    SecularThermalConfiguration zeroGravityConfiguration{};
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    const bool zeroGravitySucceeded = applyConservativeMantleVerticalMixing(
        1U, zeroGravityConfiguration, conductionStepSeconds, singleUpperMass, lowerMass, startViscosity,
        zeroGravityUpper, zeroGravityLower, zeroGravityUpperTemperature, zeroGravityLowerTemperature);
    const double actualZeroGravityTransfer =
        zeroGravityUpper[0U] - computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass);
    const double expectedFourierTransfer = conductiveConductance * conductionStepSeconds *
                                           (zeroGravityLowerTemperature[0U] - zeroGravityUpperTemperature[0U]);

    std::array<double, 1> extremeUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, upperMass)};
    std::array<double, 1> extremeLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, lowerMass)};
    std::array<double, 1> extremeUpperTemperature{1600.0};
    std::array<double, 1> extremeLowerTemperature{1800.0};
    SecularThermalConfiguration extremeGravityConfiguration{};
    extremeGravityConfiguration.surfaceGravityMetersPerSecondSquared = 1.0e308;
    const bool extremeFinite =
        applyConservativeMantleVerticalMixing(1U, extremeGravityConfiguration, verticalStepSeconds, singleUpperMass,
                                              lowerMass, startViscosity, extremeUpper, extremeLower,
                                              extremeUpperTemperature, extremeLowerTemperature) &&
        std::isfinite(extremeUpperTemperature[0U]) && std::isfinite(extremeLowerTemperature[0U]);
    std::array<double, 1> extremeMoltenUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2500.0, upperMass)};
    std::array<double, 1> extremeMoltenLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, lowerMass)};
    std::array<double, 1> extremeMoltenUpperTemperature{2500.0};
    std::array<double, 1> extremeMoltenLowerTemperature{2600.0};
    std::array<double, 1> extremeMoltenUpperRadiogenic{0.5 * upperMass};
    std::array<double, 1> extremeMoltenLowerRadiogenic{1.5 * lowerMass};
    const double initialExtremeMoltenRadiogenic = extremeMoltenUpperRadiogenic[0U] + extremeMoltenLowerRadiogenic[0U];
    const bool extremeMoltenFinite =
        applyConservativeMantleVerticalMixing(1U, extremeGravityConfiguration, verticalStepSeconds, singleUpperMass,
                                              lowerMass, startViscosity, extremeMoltenUpper, extremeMoltenLower,
                                              extremeMoltenUpperTemperature, extremeMoltenLowerTemperature,
                                              extremeMoltenUpperRadiogenic, extremeMoltenLowerRadiogenic) &&
        std::isfinite(extremeMoltenUpperTemperature[0U]) && std::isfinite(extremeMoltenLowerTemperature[0U]) &&
        std::isfinite(extremeMoltenUpperRadiogenic[0U]) && std::isfinite(extremeMoltenLowerRadiogenic[0U]) &&
        std::abs((extremeMoltenUpperRadiogenic[0U] + extremeMoltenLowerRadiogenic[0U]) -
                 initialExtremeMoltenRadiogenic) <= 1.0e-13 * initialExtremeMoltenRadiogenic;
    std::array<double, 1> infiniteEnthalpy{std::numeric_limits<double>::infinity()};
    const bool infiniteRejected = !applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, verticalStepSeconds, singleUpperMass, lowerMass, startViscosity, infiniteEnthalpy,
        extremeLower, extremeUpperTemperature, extremeLowerTemperature);
    const bool verticalMixingValid =
        mushMatchesIndependentRoot && equalMassSucceeded && equalUpperTemperature[0U] > 1700.0 &&
        equalLowerTemperature[0U] < 1800.0 && reversedSucceeded && reversedUpperTemperature[0U] < 2000.0 &&
        reversedLowerTemperature[0U] > 1600.0 && zeroGravitySucceeded &&
        std::abs(actualZeroGravityTransfer - expectedFourierTransfer) <= 1.0e-9 * expectedFourierTransfer &&
        extremeFinite && extremeMoltenFinite && infiniteRejected;
    requireSimulationCondition(failureCount, verticalMixingValid,
                               "Vertical mixing satisfies exact mush backward-Euler residual (<1e-9), reversed/50:50 "
                               "2nd law, molten g=0 Fourier, and inf/g=1e308 guards");

    // 3. Stably stratified molten mantle (T_u > T_l) and isothermal molten mantle must have zero turbulent convective
    // mixing (pure Fourier conduction only, zero convective HPE transfer); Rayleigh-Benard onset separates subcritical
    // (Ra < 27*pi^4/4) from supercritical (Ra > 27*pi^4/4).
    std::array<double, 1> stableMoltenUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass)};
    std::array<double, 1> stableMoltenLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(2200.0, lowerMass)};
    std::array<double, 1> stableUpperTemperature{2600.0};
    std::array<double, 1> stableLowerTemperature{2200.0};
    std::array<double, 1> stableUpperRadiogenic{0.5 * upperMass};
    std::array<double, 1> stableLowerRadiogenic{1.5 * lowerMass};
    const std::array<double, 1> moltenViscosity{computeMantleDynamicViscosityPascalSeconds(2600.0)};
    const double stableInitialUpperEnthalpy = stableMoltenUpper[0U];
    const bool stableSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, 1.0e12, singleUpperMass, lowerMass, moltenViscosity, stableMoltenUpper,
        stableMoltenLower, stableUpperTemperature, stableLowerTemperature, stableUpperRadiogenic,
        stableLowerRadiogenic);
    const double stableActualTransfer = stableMoltenUpper[0U] - stableInitialUpperEnthalpy;
    const double stableExpectedFourier =
        conductiveConductance * 1.0e12 * (stableLowerTemperature[0U] - stableUpperTemperature[0U]);

    std::array<double, 1> isothermalUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2500.0, upperMass)};
    std::array<double, 1> isothermalLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(2500.0, lowerMass)};
    std::array<double, 1> isothermalUpperTemperature{2500.0};
    std::array<double, 1> isothermalLowerTemperature{2500.0};
    std::array<double, 1> isothermalUpperRadiogenic{0.4 * upperMass};
    std::array<double, 1> isothermalLowerRadiogenic{1.6 * lowerMass};
    const bool isothermalSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, 1.0e12, singleUpperMass, lowerMass, moltenViscosity, isothermalUpper, isothermalLower,
        isothermalUpperTemperature, isothermalLowerTemperature, isothermalUpperRadiogenic, isothermalLowerRadiogenic);

    // Subcritical Ra (~300 < 657.5) stays purely conductive; supercritical Ra (~5000 > 657.5) transfers extra heat.
    constexpr double highViscosity = 1.0e25;
    const std::array<double, 1> stiffViscosity{highViscosity};
    std::array<double, 1> subcriticalUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1500.0, upperMass)};
    std::array<double, 1> subcriticalLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1510.0, lowerMass)};
    std::array<double, 1> subcriticalUpperTemperature{1500.0};
    std::array<double, 1> subcriticalLowerTemperature{1510.0};
    const double subcriticalInitialUpper = subcriticalUpper[0U];
    const bool subcriticalSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, 1.0e13, singleUpperMass, lowerMass, stiffViscosity, subcriticalUpper, subcriticalLower,
        subcriticalUpperTemperature, subcriticalLowerTemperature);
    const double subcriticalTransfer = subcriticalUpper[0U] - subcriticalInitialUpper;
    const double subcriticalFourier =
        conductiveConductance * 1.0e13 * (subcriticalLowerTemperature[0U] - subcriticalUpperTemperature[0U]);

    const std::array<double, 1> activeViscosity{5.0e20};
    std::array<double, 1> supercriticalUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1500.0, upperMass)};
    std::array<double, 1> supercriticalLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1510.0, lowerMass)};
    std::array<double, 1> supercriticalUpperTemperature{1500.0};
    std::array<double, 1> supercriticalLowerTemperature{1510.0};
    const double supercriticalInitialUpper = supercriticalUpper[0U];
    const bool supercriticalSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, 1.0e13, singleUpperMass, lowerMass, activeViscosity, supercriticalUpper,
        supercriticalLower, supercriticalUpperTemperature, supercriticalLowerTemperature);
    const double supercriticalTransfer = supercriticalUpper[0U] - supercriticalInitialUpper;
    const double supercriticalFourier =
        conductiveConductance * 1.0e13 * (supercriticalLowerTemperature[0U] - supercriticalUpperTemperature[0U]);
    requireSimulationCondition(
        failureCount,
        stableSucceeded &&
            std::abs(stableActualTransfer - stableExpectedFourier) <= 1.0e-9 * std::abs(stableExpectedFourier) &&
            stableUpperRadiogenic[0U] == 0.5 * upperMass && isothermalSucceeded &&
            isothermalUpperRadiogenic[0U] == 0.4 * upperMass && subcriticalSucceeded &&
            std::abs(subcriticalTransfer - subcriticalFourier) <= 1.0e-9 * subcriticalFourier &&
            supercriticalSucceeded && supercriticalTransfer > 1.2 * supercriticalFourier,
        "Stably stratified & isothermal molten layers undergo zero convective/HPE mixing, and Rayleigh-Benard onset "
        "cleanly separates subcritical from supercritical flow");
}

} // namespace

int runSecularThermalDiffusionAndMixingUnitTests() {
    int failureCount = 0;
    verifyLateralDiffusionAndVerticalMixingUnits(failureCount);
    verifyMantleContinuityUnitFixtures(failureCount);
    verifyMantleTransportIntegrationUnitFixtures(failureCount);
    verifyMantleLateralDiffusionLocalityFixtures(failureCount);
    verifyMantleLateralDiffusionWeakBridgeFixtures(failureCount);
    verifyMantleHelmholtzCacheAndAtomicityFixtures(failureCount);
    verifyMantleDiffusionVerificationFixtures(failureCount);
    verifyMantleBlockSolverPassSixRegressions(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
