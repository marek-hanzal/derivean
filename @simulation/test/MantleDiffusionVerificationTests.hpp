#pragma once

#include "MantleDiffusionTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleDiffusionVerificationFixtures(int& failureCount) {
    using namespace secularThermal;
    const auto standardGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t standardCellCount = standardGrid->totalCellCount;
    MantleConvectionWorkspace standardWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, standardWorkspace);
    const double standardBaseLengthUnit = 1.0 / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double standardTotalMass = mantleTotalMassKilograms / standardGrid->totalSurfaceAreaSquareMeters;
    const double standardUpperMass = upperMantleMassFraction * standardTotalMass;
    const double standardLowerMass = lowerMantleMassFraction * standardTotalMass;

    // 1. L=4 single-ULP localized speck at small Fourier (Fo = 6.28e-4, ASan step-350 regression): L2 PCG converges
    //    cleanly without stalling on Fo^48 far-field tails and conserves total inventory to < 1e-14.
    const std::vector<double> standardUnitMasses(standardCellCount, 1.0);
    std::vector<double> speckUpper(standardCellCount, 1.0);
    std::vector<double> speckLower(standardCellCount, 1.0);
    speckUpper[0U] = 1.0 + std::numeric_limits<double>::epsilon();
    double initialSpeckIntegral = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < standardCellCount; ++cellIndex) {
        initialSpeckIntegral += speckUpper[cellIndex] * standardGrid->cellAreasSquareMeters[cellIndex];
    }
    const bool speckSolved = applyConservativeMantleLateralDiffusion(
        *standardGrid, 6.28e-4 * standardBaseLengthUnit, standardUnitMasses, speckUpper, speckLower, standardWorkspace);
    double finalSpeckIntegral = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < standardCellCount; ++cellIndex) {
        finalSpeckIntegral += speckUpper[cellIndex] * standardGrid->cellAreasSquareMeters[cellIndex];
    }
    const bool speckConserved =
        speckSolved && std::abs(finalSpeckIntegral - initialSpeckIntegral) <= 1.0e-14 * initialSpeckIntegral;

    // 2. Exact isothermal 1,600 K variable-mass mantle and realistic 1,600 K +/- 1 mK mantle at Fo = 1e3 and Fo = 1e6:
    //    operator-weighted FP64 storage quantization floor avoids false verifier rejections on realistic baselines.
    std::vector<double> standardVariableMasses(standardCellCount, standardUpperMass);
    std::vector<double> isothermalUpper(standardCellCount, 0.0);
    std::vector<double> isothermalLower(standardCellCount, 0.0);
    std::vector<double> millikelvinUpper(standardCellCount, 0.0);
    std::vector<double> millikelvinLower(standardCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < standardCellCount; ++cellIndex) {
        const auto& direction = standardGrid->cellDirections[cellIndex];
        standardVariableMasses[cellIndex] = (1.0 + 0.15 * direction.coordinateZ) * standardUpperMass;
        isothermalUpper[cellIndex] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(1'600.0, standardVariableMasses[cellIndex]);
        isothermalLower[cellIndex] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1'600.0, standardLowerMass);
        const double temperature = 1'600.0 + 1.0e-3 * direction.coordinateX;
        millikelvinUpper[cellIndex] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature, standardVariableMasses[cellIndex]);
        millikelvinLower[cellIndex] = computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature, standardLowerMass);
    }
    bool realisticBaselinesValid = true;
    for (const double targetFourier : {1.0e3, 1.0e6}) {
        auto trialUpper = isothermalUpper;
        auto trialLower = isothermalLower;
        const bool solved =
            applyConservativeMantleLateralDiffusion(*standardGrid, targetFourier * standardBaseLengthUnit,
                                                    standardVariableMasses, trialUpper, trialLower, standardWorkspace);
        double maximumTemperatureError = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < standardCellCount; ++cellIndex) {
            const double temperature =
                invertMantleTemperatureFromEnthalpyKelvin(trialUpper[cellIndex], standardVariableMasses[cellIndex]);
            maximumTemperatureError = std::max(maximumTemperatureError, std::abs(temperature - 1'600.0) / 1'600.0);
        }
        if (!solved || maximumTemperatureError > 1.0e-12) {
            realisticBaselinesValid = false;
        }
    }
    const bool millikelvinSolved =
        applyConservativeMantleLateralDiffusion(*standardGrid, 1.0e6 * standardBaseLengthUnit, standardVariableMasses,
                                                millikelvinUpper, millikelvinLower, standardWorkspace);

    // 3. Realistic 2e6-baseline weak bridge with stiff Fo_south = 1e8 AND weak-bridge-hidden mixed-stiffness rejection:
    //    Block Gauss-Seidel + per-subcomponent verification succeeds on well-conditioned 2e6-baseline Fo_south=1e8
    //    while atomically rejecting Fo=(1e15, 0.4) even when bridged to a 1e6-contrast south cap.
    const auto coarseGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t coarseCellCount = coarseGrid->totalCellCount;
    const std::size_t coarseEdgeCount = coarseGrid->edges.size();
    MantleConvectionWorkspace coarseWorkspace{};
    prepareMantleConvectionWorkspace(*coarseGrid, coarseWorkspace);
    const double coarseBaseLengthUnit = 1.0 / coarseWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const std::vector<double> coarseUnitMasses(coarseCellCount, 1.0);

    std::vector<double> highBaselineZeroEdges(coarseEdgeCount, 0.0);
    std::vector<double> highBaselineBridgedEdges(coarseEdgeCount, 1.0e-24 * coarseBaseLengthUnit);
    std::vector<double> hiddenMixedStiffnessEdges(coarseEdgeCount, 1.0e-24 * coarseBaseLengthUnit);
    std::vector<std::uint32_t> northCapCells{};
    std::vector<double> highBaselineUpper(coarseCellCount, 2.0e6);
    std::vector<double> highBaselineLower(coarseCellCount, 2.0e6);
    std::vector<double> hiddenMixedUpper(coarseCellCount, 0.0);
    std::vector<double> hiddenMixedLower(coarseCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < coarseCellCount; ++cellIndex) {
        const auto& direction = coarseGrid->cellDirections[cellIndex];
        if (direction.coordinateY > 0.35) {
            northCapCells.push_back(static_cast<std::uint32_t>(cellIndex));
            highBaselineUpper[cellIndex] = direction.coordinateX > 0.0 ? (2.0e6 + 1.0e-6) : 2.0e6;
            hiddenMixedUpper[cellIndex] = direction.coordinateX > 0.0 ? 1.0 : 0.0;
        } else if (direction.coordinateY < -0.35) {
            highBaselineUpper[cellIndex] = direction.coordinateX > 0.0 ? (2.0e6 + 1'000.0) : 2.0e6;
            hiddenMixedUpper[cellIndex] = direction.coordinateX > 0.0 ? 1.0e6 : 0.0;
        }
        highBaselineLower[cellIndex] = highBaselineUpper[cellIndex];
        hiddenMixedLower[cellIndex] = hiddenMixedUpper[cellIndex];
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < coarseEdgeCount; ++edgeIndex) {
        const auto& edge = coarseWorkspace.compactEdges[edgeIndex];
        const double firstCoordinateY = coarseGrid->cellDirections[edge.firstCellIndex].coordinateY;
        const double secondCoordinateY = coarseGrid->cellDirections[edge.secondCellIndex].coordinateY;
        if (firstCoordinateY > 0.35 && secondCoordinateY > 0.35) {
            highBaselineZeroEdges[edgeIndex] = 0.4 * coarseBaseLengthUnit;
            highBaselineBridgedEdges[edgeIndex] = 0.4 * coarseBaseLengthUnit;
            const bool bothEast = coarseGrid->cellDirections[edge.firstCellIndex].coordinateX > 0.0 &&
                                  coarseGrid->cellDirections[edge.secondCellIndex].coordinateX > 0.0;
            hiddenMixedStiffnessEdges[edgeIndex] = (bothEast ? 1.0e15 : 0.4) * coarseBaseLengthUnit;
        } else if (firstCoordinateY < -0.35 && secondCoordinateY < -0.35) {
            highBaselineZeroEdges[edgeIndex] = 1.0e8 * coarseBaseLengthUnit;
            highBaselineBridgedEdges[edgeIndex] = 1.0e8 * coarseBaseLengthUnit;
            hiddenMixedStiffnessEdges[edgeIndex] = 0.4 * coarseBaseLengthUnit;
        }
    }

    auto highBaselineZeroUpper = highBaselineUpper;
    auto highBaselineZeroLower = highBaselineLower;
    auto highBaselineBridgedUpper = highBaselineUpper;
    auto highBaselineBridgedLower = highBaselineLower;
    const bool highBaselineSolved =
        applyConservativeMantleLateralDiffusion(*coarseGrid, highBaselineZeroEdges, coarseUnitMasses,
                                                highBaselineZeroUpper, highBaselineZeroLower, coarseWorkspace) &&
        applyConservativeMantleLateralDiffusion(*coarseGrid, highBaselineBridgedEdges, coarseUnitMasses,
                                                highBaselineBridgedUpper, highBaselineBridgedLower, coarseWorkspace);
    double highBaselineNorthError = 0.0;
    for (const std::uint32_t cellIndex : northCapCells) {
        highBaselineNorthError =
            std::max(highBaselineNorthError,
                     std::abs(highBaselineBridgedUpper[cellIndex] - highBaselineZeroUpper[cellIndex]) / 1.0e-6);
    }

    const auto hiddenMixedUpperStart = hiddenMixedUpper;
    const auto hiddenMixedLowerStart = hiddenMixedLower;
    const bool hiddenMixedRejectedAtomically =
        !applyConservativeMantleLateralDiffusion(*coarseGrid, hiddenMixedStiffnessEdges, coarseUnitMasses,
                                                 hiddenMixedUpper, hiddenMixedLower, coarseWorkspace) &&
        hiddenMixedUpper == hiddenMixedUpperStart && hiddenMixedLower == hiddenMixedLowerStart;

    // 4. Vertical mixing independent backward-Euler heat-HPE coupling (2,060/2,440 K @ 1e11 s & 2,060/2,700 K @
    //    1e12 s) and isothermal zero-leak + guess-invariance (2,559 K exact, 2,120 K +1e-10 K guess, +1e-12 K jump).
    const SecularThermalConfiguration defaultConfiguration{};
    const double conductiveVerticalConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    bool verticalCouplingAndIsothermalValid = true;
    for (const auto& couplingCase :
         std::array<std::array<double, 3>, 2>{{{2'060.0, 2'440.0, 1.0e11}, {2'060.0, 2'700.0, 1.0e12}}}) {
        const std::array<double, 1> singleUpperMass{standardUpperMass};
        const double startUpperEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(couplingCase[0U], standardUpperMass);
        std::array<double, 1> upperEnthalpy{startUpperEnthalpy};
        std::array<double, 1> lowerEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(couplingCase[1U], standardLowerMass)};
        std::array<double, 1> upperTemperature{couplingCase[0U]};
        std::array<double, 1> lowerTemperature{couplingCase[1U]};
        std::array<double, 1> upperRadiogenic{0.5 * standardUpperMass};
        std::array<double, 1> lowerRadiogenic{1.5 * standardLowerMass};
        const std::array<double, 1> viscosity{computeMantleDynamicViscosityPascalSeconds(couplingCase[0U])};
        const bool succeeded = applyConservativeMantleVerticalMixing(
            1U, defaultConfiguration, couplingCase[2U], singleUpperMass, standardLowerMass, viscosity, upperEnthalpy,
            lowerEnthalpy, upperTemperature, lowerTemperature, upperRadiogenic, lowerRadiogenic);
        const double convectiveHeat =
            (upperEnthalpy[0U] - startUpperEnthalpy) -
            conductiveVerticalConductance * couplingCase[2U] * (lowerTemperature[0U] - upperTemperature[0U]);
        const double endConcentrationGap =
            (lowerRadiogenic[0U] / standardLowerMass) - (upperRadiogenic[0U] / standardUpperMass);
        const double reconstructedMass = (upperRadiogenic[0U] - 0.5 * standardUpperMass) / endConcentrationGap;
        const double reconstructedHeat =
            reconstructedMass * ((lowerEnthalpy[0U] / standardLowerMass) - (upperEnthalpy[0U] / standardUpperMass));
        if (!succeeded || convectiveHeat <= 0.0 ||
            std::abs(reconstructedHeat - convectiveHeat) > 1.0e-10 * convectiveHeat) {
            verticalCouplingAndIsothermalValid = false;
        }
    }
    for (const auto& isothermalCase : std::array<std::array<double, 4>, 3>{
             {{2'559.0, 0.0, 0.0, 0.0}, {2'120.0, 0.0, 1.0e-10, 0.0}, {2'559.0, 1.0e-12, 0.0, 1.0}}}) {
        const std::array<double, 1> singleUpperMass{standardUpperMass};
        std::array<double, 1> upperEnthalpy{
            computeMantleColumnEnthalpyJoulesPerSquareMeter(isothermalCase[0U], standardUpperMass)};
        std::array<double, 1> lowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(
            isothermalCase[0U] + isothermalCase[1U], standardLowerMass)};
        std::array<double, 1> upperTemperature{isothermalCase[0U]};
        std::array<double, 1> lowerTemperature{isothermalCase[0U] + isothermalCase[1U] + isothermalCase[2U]};
        std::array<double, 1> upperRadiogenic{0.4 * standardUpperMass};
        std::array<double, 1> lowerRadiogenic{1.6 * standardLowerMass};
        const std::array<double, 1> viscosity{computeMantleDynamicViscosityPascalSeconds(isothermalCase[0U])};
        const bool succeeded = applyConservativeMantleVerticalMixing(
            1U, defaultConfiguration, 1.0e12, singleUpperMass, standardLowerMass, viscosity, upperEnthalpy,
            lowerEnthalpy, upperTemperature, lowerTemperature, upperRadiogenic, lowerRadiogenic);
        const bool expectPositive = isothermalCase[3U] > 0.5;
        const bool matched = expectPositive ? (upperRadiogenic[0U] > 0.4 * standardUpperMass)
                                            : (upperRadiogenic[0U] == 0.4 * standardUpperMass);
        verticalCouplingAndIsothermalValid = verticalCouplingAndIsothermalValid && succeeded && matched;
    }

    requireSimulationCondition(
        failureCount,
        speckConserved && realisticBaselinesValid && millikelvinSolved && highBaselineSolved &&
            highBaselineNorthError < 1.0e-3 && hiddenMixedRejectedAtomically && verticalCouplingAndIsothermalValid,
        "L=4 single-ULP speck, isothermal/1mK 1,600 K high-Fo baselines, 2e6-baseline Fo_south=1e8 weak bridge, "
        "weak-bridge-hidden mixed-stiffness rejection, isothermal HPE zero-leak, and exact finite-step heat-HPE "
        "coupling all pass");
}

} // namespace derivean::simulation::test
