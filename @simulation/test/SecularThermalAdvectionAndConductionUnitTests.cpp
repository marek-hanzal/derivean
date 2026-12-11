// Cohesive secular-thermal advection & molecular-conduction unit suite (304 lines): validates multi-ratio Boussinesq
// upwind transport, variable-mass conservation, and spherical Fourier molecular lateral conduction.
#include "SimulationTestSupport.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"
#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <vector>

namespace derivean::simulation::test {
namespace {

void verifyBoussinesqAdvectionAndMolecularConductionUnits(int& failureCount) {
    using namespace secularThermal;
    const auto coarseGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const auto standardGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace coarseWorkspace{};
    prepareMantleConvectionWorkspace(*coarseGrid, coarseWorkspace);
    MantleConvectionWorkspace standardWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, standardWorkspace);

    // 1. Isolated Boussinesq transport: free-stream preservation & positivity for mass ratios 27:73, 1:1, and 9:1.
    const double totalColumnMass = mantleTotalMassKilograms / coarseGrid->totalSurfaceAreaSquareMeters;
    bool advectionRatiosValid = true;
    for (const double upperFraction : {0.27, 0.50, 0.90}) {
        const double upperMass = upperFraction * totalColumnMass;
        const double lowerMass = (1.0 - upperFraction) * totalColumnMass;
        std::vector<double> potentials(coarseGrid->totalCellCount, 0.0);
        std::vector<double> viscosities(coarseGrid->totalCellCount, mantleReferenceDynamicViscosityPascalSeconds);
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            potentials[cellIndex] = 2.0e8 * coarseGrid->cellDirections[cellIndex].coordinateZ;
        }
        // Free-stream preservation: identical specific enthalpy in both layers must stay strictly constant.
        constexpr double constantSpecific = 2.0e6;
        std::vector<double> upperMasses(coarseGrid->totalCellCount, upperMass);
        std::vector<double> constantUpper(coarseGrid->totalCellCount, constantSpecific * upperMass);
        std::vector<double> constantLower(coarseGrid->totalCellCount, constantSpecific * lowerMass);
        std::vector<double> constantUpperTemperature(coarseGrid->totalCellCount, 1600.0);
        std::vector<double> constantLowerTemperature(coarseGrid->totalCellCount, 1600.0);
        SecularThermalConfiguration transportConfiguration{.subdivisionLevel =
                                                               sphere::coarsePostImpactSubdivisionLevel};
        const bool freeStreamSucceeded = applyConservativeMantleTransport(
            *coarseGrid, transportConfiguration, 5.0e13, upperMasses, upperMass, lowerMass, potentials, viscosities,
            constantUpper, constantLower, constantUpperTemperature, constantLowerTemperature, coarseWorkspace);
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            if (std::abs(constantUpper[cellIndex] - constantSpecific * upperMass) >
                    1.0e-12 * constantSpecific * upperMass ||
                std::abs(constantLower[cellIndex] - constantSpecific * lowerMass) >
                    1.0e-12 * constantSpecific * lowerMass) {
                advectionRatiosValid = false;
            }
        }
        // Positive spike in lower layer (even at extreme 9:1 mass ratio) must never become negative and must conserve
        // energy.
        std::vector<double> spikeUpper(coarseGrid->totalCellCount, 1.0e6 * upperMass);
        std::vector<double> spikeLower(coarseGrid->totalCellCount, 1.0e6 * lowerMass);
        spikeLower[0U] = 3.0e6 * lowerMass;
        std::vector<double> spikeUpperTemperature(coarseGrid->totalCellCount, 1500.0);
        std::vector<double> spikeLowerTemperature(coarseGrid->totalCellCount, 1500.0);
        double initialTotalEnergy = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            initialTotalEnergy +=
                (spikeUpper[cellIndex] + spikeLower[cellIndex]) * coarseGrid->cellAreasSquareMeters[cellIndex];
        }
        const bool spikeSucceeded = applyConservativeMantleTransport(
            *coarseGrid, transportConfiguration, 5.0e13, upperMasses, upperMass, lowerMass, potentials, viscosities,
            spikeUpper, spikeLower, spikeUpperTemperature, spikeLowerTemperature, coarseWorkspace);
        double finalTotalEnergy = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            finalTotalEnergy +=
                (spikeUpper[cellIndex] + spikeLower[cellIndex]) * coarseGrid->cellAreasSquareMeters[cellIndex];
            if (spikeUpper[cellIndex] < 0.999999e6 * upperMass || spikeLower[cellIndex] < 0.999999e6 * lowerMass) {
                advectionRatiosValid = false;
            }
        }
        if (!freeStreamSucceeded || !spikeSucceeded ||
            std::abs(finalTotalEnergy - initialTotalEnergy) > 1.0e-13 * initialTotalEnergy) {
            advectionRatiosValid = false;
        }
    }
    requireSimulationCondition(failureCount, advectionRatiosValid,
                               "Boussinesq 2-layer transport preserves constant specific enthalpy, positivity, and "
                               "energy for 27:73, 1:1, and 9:1 mass ratios");

    // 2. Pure Fourier molecular lateral conduction obeys exact k_m = 4.0 W/(m*K) * H_layer in both upper (670 km)
    // and lower (2,221 km) shells, identically in solid and mid-mush without latent-heat inflation.
    const double standardTotalMass = mantleTotalMassKilograms / standardGrid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * standardTotalMass;
    const double lowerMass = lowerMantleMassFraction * standardTotalMass;
    constexpr double molecularStepSeconds = 1.0e13;
    constexpr double temperatureJumpKelvin = 20.0;
    std::vector<double> solidUpper(standardGrid->totalCellCount,
                                   computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, upperMass));
    std::vector<double> solidLower(standardGrid->totalCellCount,
                                   computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, lowerMass));
    std::vector<double> solidUpperTemperature(standardGrid->totalCellCount, 1600.0);
    std::vector<double> solidLowerTemperature(standardGrid->totalCellCount, 1600.0);
    solidUpper[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0 + temperatureJumpKelvin, upperMass);
    solidUpperTemperature[0U] = 1600.0 + temperatureJumpKelvin;
    solidLower[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0 + temperatureJumpKelvin, lowerMass);
    solidLowerTemperature[0U] = 1600.0 + temperatureJumpKelvin;

    std::vector<double> mushUpper(standardGrid->totalCellCount,
                                  computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0, upperMass));
    std::vector<double> mushLower(standardGrid->totalCellCount,
                                  computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0, lowerMass));
    std::vector<double> mushUpperTemperature(standardGrid->totalCellCount, 2110.0);
    std::vector<double> mushLowerTemperature(standardGrid->totalCellCount, 2110.0);
    mushUpper[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0 + temperatureJumpKelvin, upperMass);
    mushUpperTemperature[0U] = 2110.0 + temperatureJumpKelvin;
    mushLower[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0 + temperatureJumpKelvin, lowerMass);
    mushLowerTemperature[0U] = 2110.0 + temperatureJumpKelvin;

    double cellZeroGeometryRatioSum = 0.0;
    for (const auto& edge : standardGrid->edges) {
        if (edge.firstCellIndex == 0U || edge.secondCellIndex == 0U) {
            cellZeroGeometryRatioSum += edge.edgeLengthMeters / edge.centerDistanceMeters;
        }
    }
    // Independent literature reference literals (Turcotte & Schubert 2014 k_m = 4.0 W/(m*K); PREM 670 / 2,221 km)
    // so changing production constants cannot pass by tautology.
    constexpr double referenceConductivityWattsPerMeterKelvin = 4.0;
    constexpr double referenceUpperThicknessMeters = 670'000.0;
    constexpr double referenceLowerThicknessMeters = 2'221'000.0;
    const double analyticUpperLoss = (referenceConductivityWattsPerMeterKelvin * referenceUpperThicknessMeters *
                                      molecularStepSeconds * cellZeroGeometryRatioSum * temperatureJumpKelvin) /
                                     standardGrid->cellAreasSquareMeters[0U];
    const double analyticLowerLoss = (referenceConductivityWattsPerMeterKelvin * referenceLowerThicknessMeters *
                                      molecularStepSeconds * cellZeroGeometryRatioSum * temperatureJumpKelvin) /
                                     standardGrid->cellAreasSquareMeters[0U];

    const double solidStartUpperCell0 = solidUpper[0U];
    const double solidStartLowerCell0 = solidLower[0U];
    const double mushStartUpperCell0 = mushUpper[0U];
    const double mushStartLowerCell0 = mushLower[0U];
    std::vector<double> standardUpperMasses(standardGrid->totalCellCount, upperMass);
    const bool solidConductionSucceeded = applyConservativeMantleMolecularLateralConduction(
        *standardGrid, molecularStepSeconds, standardUpperMasses, upperMass, lowerMass, solidUpper, solidLower,
        solidUpperTemperature, solidLowerTemperature, standardWorkspace);
    const bool mushConductionSucceeded = applyConservativeMantleMolecularLateralConduction(
        *standardGrid, molecularStepSeconds, standardUpperMasses, upperMass, lowerMass, mushUpper, mushLower,
        mushUpperTemperature, mushLowerTemperature, standardWorkspace);
    const double solidUpperLoss = solidStartUpperCell0 - solidUpper[0U];
    const double solidLowerLoss = solidStartLowerCell0 - solidLower[0U];
    const double mushUpperLoss = mushStartUpperCell0 - mushUpper[0U];
    const double mushLowerLoss = mushStartLowerCell0 - mushLower[0U];
    // Enthalpy drop is ~2e-6 of column enthalpy (1 FP64 ULP ~ 7e-11 relative), so 1e-9 checks exact Fourier k=4
    // W/(m*K).
    const bool molecularFourierMatchesAnalytic =
        solidConductionSucceeded && mushConductionSucceeded && solidUpperLoss > 0.0 && solidLowerLoss > 0.0 &&
        std::abs(solidUpperLoss - analyticUpperLoss) <= 1.0e-9 * analyticUpperLoss &&
        std::abs(mushUpperLoss - analyticUpperLoss) <= 1.0e-9 * analyticUpperLoss &&
        std::abs(solidLowerLoss - analyticLowerLoss) <= 1.0e-9 * analyticLowerLoss &&
        std::abs(mushLowerLoss - analyticLowerLoss) <= 1.0e-9 * analyticLowerLoss;
    requireSimulationCondition(failureCount, molecularFourierMatchesAnalytic,
                               "Molecular lateral conduction matches analytic Fourier k=4 W/(m*K) * H_layer in upper "
                               "and lower shells across solid and mid-mush");

    // 3. Summary immutability of integrator-owned RMS speed and closed energy balance.
    auto summaryState = initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    const double rootMeanSquareBeforeSummary = summaryState.rootMeanSquareMantleSpeedMetersPerSecond;
    summarizeSecularThermalPlanet(summaryState, false);
    const bool summaryPreservedRootMeanSquare =
        summaryState.rootMeanSquareMantleSpeedMetersPerSecond == rootMeanSquareBeforeSummary &&
        summaryState.ledger.energyBalanceWithinTolerance && summaryState.cells.size() == 42U;
    requireSimulationCondition(failureCount, summaryPreservedRootMeanSquare,
                               "Diagnostic planet summary never mutates integrator-owned RMS mantle speed and "
                               "preserves closed energy balance");

    // 4. Variable upper-mantle column mass (0.85x under 70 km continent vs 1.0x under bare ocean): exact 2nd-law
    // preservation of constant temperature & constant HPE concentration plus exact total conservation across all 4
    // mantle transport stages (advection, molecular conduction, eddy diffusion, and vertical mixing).
    std::vector<double> variableUpperMasses(coarseGrid->totalCellCount, 0.0);
    std::vector<double> variablePotentials(coarseGrid->totalCellCount, 0.0);
    std::vector<double> variableViscosities(coarseGrid->totalCellCount, mantleReferenceDynamicViscosityPascalSeconds);
    const double coarseBaseUpper = upperMantleMassFraction * totalColumnMass;
    const double coarseBaseLower = lowerMantleMassFraction * totalColumnMass;
    std::vector<double> isothermalUpperEnthalpy(coarseGrid->totalCellCount, 0.0);
    std::vector<double> isothermalLowerEnthalpy(
        coarseGrid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, coarseBaseLower));
    std::vector<double> isothermalUpperTemperature(coarseGrid->totalCellCount, 1600.0);
    std::vector<double> isothermalLowerTemperature(coarseGrid->totalCellCount, 1600.0);
    std::vector<double> isothermalUpperRadiogenic(coarseGrid->totalCellCount, 0.0);
    std::vector<double> isothermalLowerRadiogenic(coarseGrid->totalCellCount, coarseBaseLower);
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const bool thickCrustHemisphere = coarseGrid->cellDirections[cellIndex].coordinateY >= 0.0;
        const double cellUpperMass = (thickCrustHemisphere ? 0.85 : 1.0) * coarseBaseUpper;
        variableUpperMasses[cellIndex] = cellUpperMass;
        variablePotentials[cellIndex] = 2.0e8 * coarseGrid->cellDirections[cellIndex].coordinateX;
        isothermalUpperEnthalpy[cellIndex] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, cellUpperMass);
        isothermalUpperRadiogenic[cellIndex] = cellUpperMass;
    }
    SecularThermalConfiguration variableMassConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    const bool isothermalTransportSucceeded = applyConservativeMantleTransport(
        *coarseGrid, variableMassConfiguration, 5.0e13, variableUpperMasses, coarseBaseUpper, coarseBaseLower,
        variablePotentials, variableViscosities, isothermalUpperEnthalpy, isothermalLowerEnthalpy,
        isothermalUpperTemperature, isothermalLowerTemperature, coarseWorkspace, isothermalUpperRadiogenic,
        isothermalLowerRadiogenic);
    bool variableMassIsothermalExact = isothermalTransportSucceeded;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const double expectedUpperEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, variableUpperMasses[cellIndex]);
        if (std::abs(isothermalUpperEnthalpy[cellIndex] - expectedUpperEnthalpy) > 1.0e-12 * expectedUpperEnthalpy ||
            std::abs(isothermalUpperRadiogenic[cellIndex] - variableUpperMasses[cellIndex]) >
                1.0e-12 * variableUpperMasses[cellIndex] ||
            std::abs(isothermalLowerRadiogenic[cellIndex] - coarseBaseLower) > 1.0e-12 * coarseBaseLower) {
            variableMassIsothermalExact = false;
        }
    }
    // Non-uniform HPE & temperature under variable upper-mantle mass conserves total enthalpy & total HPE to <1e-13.
    std::vector<double> mixedUpperEnthalpy = isothermalUpperEnthalpy;
    std::vector<double> mixedLowerEnthalpy = isothermalLowerEnthalpy;
    std::vector<double> mixedUpperRadiogenic = isothermalUpperRadiogenic;
    std::vector<double> mixedLowerRadiogenic = isothermalLowerRadiogenic;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        if (coarseGrid->cellDirections[cellIndex].coordinateZ > 0.0) {
            mixedUpperEnthalpy[cellIndex] =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(1720.0, variableUpperMasses[cellIndex]);
            mixedUpperRadiogenic[cellIndex] = 0.45 * variableUpperMasses[cellIndex];
        }
    }
    double startMixedEnergy = 0.0;
    double startMixedRadiogenic = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const double area = coarseGrid->cellAreasSquareMeters[cellIndex];
        startMixedEnergy += (mixedUpperEnthalpy[cellIndex] + mixedLowerEnthalpy[cellIndex]) * area;
        startMixedRadiogenic += (mixedUpperRadiogenic[cellIndex] + mixedLowerRadiogenic[cellIndex]) * area;
    }
    const bool mixedTransportSucceeded = applyConservativeMantleTransport(
        *coarseGrid, variableMassConfiguration, 5.0e13, variableUpperMasses, coarseBaseUpper, coarseBaseLower,
        variablePotentials, variableViscosities, mixedUpperEnthalpy, mixedLowerEnthalpy, isothermalUpperTemperature,
        isothermalLowerTemperature, coarseWorkspace, mixedUpperRadiogenic, mixedLowerRadiogenic);
    double endMixedEnergy = 0.0;
    double endMixedRadiogenic = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const double area = coarseGrid->cellAreasSquareMeters[cellIndex];
        endMixedEnergy += (mixedUpperEnthalpy[cellIndex] + mixedLowerEnthalpy[cellIndex]) * area;
        endMixedRadiogenic += (mixedUpperRadiogenic[cellIndex] + mixedLowerRadiogenic[cellIndex]) * area;
    }

    // Verify reconstructed mantleUpwellingVelocityMetersPerSecond matches advection's exact mass-weighted divergence
    // on uneven column masses (identical sign and magnitude to <1e-13 across every cell).
    std::vector<SecularThermalCellState> divergenceCells(coarseGrid->totalCellCount);
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        divergenceCells[cellIndex].mantlePotentialTemperatureKelvin = solidMantleReferencePotentialTemperatureKelvin;
        divergenceCells[cellIndex].upperMantleColumnMassKilogramsPerSquareMeter = variableUpperMasses[cellIndex];
        coarseWorkspace.helmholtzSolution[cellIndex] = variablePotentials[cellIndex];
    }
    double rootMeanSquareDivergenceSpeed = 0.0;
    double maximumDivergenceSpeed = 0.0;
    reconstructMantleConvectionVelocityField(*coarseGrid, coarseWorkspace, true, divergenceCells,
                                             rootMeanSquareDivergenceSpeed, maximumDivergenceSpeed);
    std::vector<double> advectionUpwellingEnthalpy = isothermalUpperEnthalpy;
    std::vector<double> advectionLowerEnthalpy = isothermalLowerEnthalpy;
    const bool advectionCheckSucceeded = applyConservativeMantleUpwindAdvection(
        *coarseGrid, 1.0e11, variableUpperMasses, coarseBaseLower, variablePotentials, variableViscosities,
        advectionUpwellingEnthalpy, advectionLowerEnthalpy, coarseWorkspace);
    double maximumExpectedUpwellingMagnitude = 1.0e-18;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const double expectedUpwelling =
            (coarseWorkspace.netUpperDivergenceMassRateKilogramsPerSecond[cellIndex] / coarseBaseUpper) *
            upperMantleThicknessMeters * coarseGrid->cellInverseAreasPerSquareMeter[cellIndex];
        maximumExpectedUpwellingMagnitude = std::max(maximumExpectedUpwellingMagnitude, std::abs(expectedUpwelling));
    }
    bool massWeightedDivergenceMatches = advectionCheckSucceeded && maximumExpectedUpwellingMagnitude > 1.0e-12;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
        const double expectedUpwelling =
            (coarseWorkspace.netUpperDivergenceMassRateKilogramsPerSecond[cellIndex] / coarseBaseUpper) *
            upperMantleThicknessMeters * coarseGrid->cellInverseAreasPerSquareMeter[cellIndex];
        const double actualUpwelling = divergenceCells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
        if (std::abs(actualUpwelling - expectedUpwelling) > 1.0e-12 * maximumExpectedUpwellingMagnitude) {
            massWeightedDivergenceMatches = false;
        }
    }

    requireSimulationCondition(
        failureCount,
        variableMassIsothermalExact && mixedTransportSucceeded && massWeightedDivergenceMatches &&
            std::abs(endMixedEnergy - startMixedEnergy) <= 1.0e-13 * startMixedEnergy &&
            std::abs(endMixedRadiogenic - startMixedRadiogenic) <= 1.0e-13 * startMixedRadiogenic,
        "Variable upper-mantle mass preserves constant T & HPE (2nd law), matches mass-weighted divergence, and "
        "conserves enthalpy & HPE (<1e-13)");
}

} // namespace

int runSecularThermalAdvectionAndConductionUnitTests() {
    int failureCount = 0;
    verifyBoussinesqAdvectionAndMolecularConductionUnits(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
