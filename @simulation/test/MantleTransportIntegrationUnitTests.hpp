#pragma once

#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"
#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleTransportIntegrationUnitFixtures(int& failureCount) {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto productionGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t productionCellCount = productionGrid->totalCellCount;
    const double productionTotalMass = mantleTotalMassKilograms / productionGrid->totalSurfaceAreaSquareMeters;
    const double productionUpperMass = upperMantleMassFraction * productionTotalMass;
    const double productionLowerMass = lowerMantleMassFraction * productionTotalMass;
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*productionGrid, workspace);

    std::vector<double> variableUpperMasses(productionCellCount, productionUpperMass);
    std::vector<double> potentials(productionCellCount, 0.0);
    std::vector<double> viscosities(productionCellCount, mantleReferenceDynamicViscosityPascalSeconds);
    std::vector<double> upperEnthalpy(productionCellCount, 0.0);
    std::vector<double> lowerEnthalpy(productionCellCount,
                                      computeMantleColumnEnthalpyJoulesPerSquareMeter(1'600.0, productionLowerMass));
    std::vector<double> upperTemperature(productionCellCount, 1'600.0);
    std::vector<double> lowerTemperature(productionCellCount, 1'600.0);
    std::vector<double> upperRadiogenic(productionCellCount, 0.0);
    std::vector<double> lowerRadiogenic(productionCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < productionCellCount; ++cellIndex) {
        const auto& direction = productionGrid->cellDirections[cellIndex];
        const double cellUpperMass = (1.0 + 0.12 * direction.coordinateZ) * productionUpperMass;
        variableUpperMasses[cellIndex] = cellUpperMass;
        upperEnthalpy[cellIndex] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1'600.0, cellUpperMass);
        const double radiogenicSpecific = 1.5 + 0.5 * std::sin(12.0 * direction.coordinateX);
        upperRadiogenic[cellIndex] = radiogenicSpecific * cellUpperMass;
        lowerRadiogenic[cellIndex] = radiogenicSpecific * productionLowerMass;
        if (direction.coordinateY > 0.35) {
            potentials[cellIndex] = 4.0e9 * direction.coordinateX * (direction.coordinateY - 0.35);
        }
    }
    const auto initialUpperEnthalpy = upperEnthalpy;
    const auto initialLowerEnthalpy = lowerEnthalpy;
    const auto initialUpperTemperature = upperTemperature;
    const auto initialLowerTemperature = lowerTemperature;
    const auto initialUpperRadiogenic = upperRadiogenic;
    const auto initialLowerRadiogenic = lowerRadiogenic;

    // 1. Positive control vs advection + molecular conduction + vertical mixing without eddy diffusion on L=4:
    //    proves local Prandtl eddy diffusion itself smooths the convecting north while leaving quiescent south
    //    bit-identical and conserving energy & HPE to < 1e-13.
    auto controlUpperEnthalpy = initialUpperEnthalpy;
    auto controlLowerEnthalpy = initialLowerEnthalpy;
    auto controlUpperTemperature = initialUpperTemperature;
    auto controlLowerTemperature = initialLowerTemperature;
    auto controlUpperRadiogenic = initialUpperRadiogenic;
    auto controlLowerRadiogenic = initialLowerRadiogenic;
    const SecularThermalConfiguration productionConfiguration{.subdivisionLevel =
                                                                  sphere::standardPlanetarySubdivisionLevel};
    const double transportStepSeconds = 5.0e6 * secondsPerYear;
    const bool controlSucceeded =
        applyConservativeMantleUpwindAdvection(
            *productionGrid, transportStepSeconds, variableUpperMasses, productionLowerMass, potentials, viscosities,
            controlUpperEnthalpy, controlLowerEnthalpy, workspace, controlUpperRadiogenic, controlLowerRadiogenic) &&
        applyConservativeMantleMolecularLateralConduction(
            *productionGrid, transportStepSeconds, variableUpperMasses, productionUpperMass, productionLowerMass,
            controlUpperEnthalpy, controlLowerEnthalpy, controlUpperTemperature, controlLowerTemperature, workspace) &&
        applyConservativeMantleVerticalMixing(productionCellCount, productionConfiguration, transportStepSeconds,
                                              variableUpperMasses, productionLowerMass, viscosities,
                                              controlUpperEnthalpy, controlLowerEnthalpy, controlUpperTemperature,
                                              controlLowerTemperature, controlUpperRadiogenic, controlLowerRadiogenic);
    const bool fullTransportSucceeded = applyConservativeMantleTransport(
        *productionGrid, productionConfiguration, transportStepSeconds, variableUpperMasses, productionUpperMass,
        productionLowerMass, potentials, viscosities, upperEnthalpy, lowerEnthalpy, upperTemperature, lowerTemperature,
        workspace, upperRadiogenic, lowerRadiogenic);

    double initialEnergy = 0.0;
    double initialRadiogenic = 0.0;
    double finalEnergy = 0.0;
    double finalRadiogenic = 0.0;
    double maximumNorthernEddyDifference = 0.0;
    double fullNorthVariance = 0.0;
    double controlNorthVariance = 0.0;
    bool southernQuiescentBitExact = true;
    for (std::size_t cellIndex = 0U; cellIndex < productionCellCount; ++cellIndex) {
        const double area = productionGrid->cellAreasSquareMeters[cellIndex];
        initialEnergy += (initialUpperEnthalpy[cellIndex] + initialLowerEnthalpy[cellIndex]) * area;
        initialRadiogenic += (initialUpperRadiogenic[cellIndex] + initialLowerRadiogenic[cellIndex]) * area;
        finalEnergy += (upperEnthalpy[cellIndex] + lowerEnthalpy[cellIndex]) * area;
        finalRadiogenic += (upperRadiogenic[cellIndex] + lowerRadiogenic[cellIndex]) * area;
        const auto& direction = productionGrid->cellDirections[cellIndex];
        if (direction.coordinateY > 0.45) {
            const double fullSpecific = upperRadiogenic[cellIndex] / variableUpperMasses[cellIndex];
            const double controlSpecific = controlUpperRadiogenic[cellIndex] / variableUpperMasses[cellIndex];
            maximumNorthernEddyDifference =
                std::max(maximumNorthernEddyDifference, std::abs(fullSpecific - controlSpecific));
            fullNorthVariance += (fullSpecific - 1.5) * (fullSpecific - 1.5);
            controlNorthVariance += (controlSpecific - 1.5) * (controlSpecific - 1.5);
        } else if (direction.coordinateY < -0.5) {
            if (upperEnthalpy[cellIndex] != initialUpperEnthalpy[cellIndex] ||
                upperRadiogenic[cellIndex] != initialUpperRadiogenic[cellIndex] ||
                lowerRadiogenic[cellIndex] != initialLowerRadiogenic[cellIndex]) {
                southernQuiescentBitExact = false;
            }
        }
    }

    // 2. Early pre-mutation overflow rejection (dt = 1e-290 -> CFL << 0.45 so advection alone would accept) AND
    //    true late-stage Field-#4 norm-squaring overflow rollback: strictly non-negative 1e146 lower radiogenic stays
    //    finite through pre-validation, upwind advection (~1e145 lifted into upper HPE), molecular conduction, and
    //    lateral diffusion Fields #1, #2 (upper HPE), and #3 (lower column enthalpy ~1e16 >> upwind's ~2e6 specific
    //    enthalpy in workspace.lowerSpecificEnthalpies) before Field #4 overflows capacityAnomalyNormSquared (~4e314),
    //    restoring all 6 caller InOut spans bit-identically.
    std::vector<double> overflowingPotentials(productionCellCount, 0.0);
    overflowingPotentials[0U] = 1.0e305;
    auto atomicUpperEnthalpy = initialUpperEnthalpy;
    auto atomicLowerEnthalpy = initialLowerEnthalpy;
    auto atomicUpperTemperature = initialUpperTemperature;
    auto atomicLowerTemperature = initialLowerTemperature;
    auto atomicUpperRadiogenic = initialUpperRadiogenic;
    auto atomicLowerRadiogenic = initialLowerRadiogenic;
    const bool overflowRejectedAtomically =
        !applyConservativeMantleTransport(
            *productionGrid, productionConfiguration, 1.0e-290, variableUpperMasses, productionUpperMass,
            productionLowerMass, overflowingPotentials, viscosities, atomicUpperEnthalpy, atomicLowerEnthalpy,
            atomicUpperTemperature, atomicLowerTemperature, workspace, atomicUpperRadiogenic, atomicLowerRadiogenic) &&
        atomicUpperEnthalpy == initialUpperEnthalpy && atomicLowerEnthalpy == initialLowerEnthalpy &&
        atomicUpperTemperature == initialUpperTemperature && atomicLowerTemperature == initialLowerTemperature &&
        atomicUpperRadiogenic == initialUpperRadiogenic && atomicLowerRadiogenic == initialLowerRadiogenic;

    std::vector<double> normOverflowLowerRadiogenic(productionCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < productionCellCount; cellIndex += 2U) {
        normOverflowLowerRadiogenic[cellIndex] = 1.0e146;
    }
    const auto normOverflowLowerRadiogenicStart = normOverflowLowerRadiogenic;
    auto rollbackUpperEnthalpy = initialUpperEnthalpy;
    auto rollbackLowerEnthalpy = initialLowerEnthalpy;
    auto rollbackUpperTemperature = initialUpperTemperature;
    auto rollbackLowerTemperature = initialLowerTemperature;
    auto rollbackUpperRadiogenic = initialUpperRadiogenic;
    std::fill(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end(), 0.0);
    const bool lateStageTransportFailed = !applyConservativeMantleTransport(
        *productionGrid, productionConfiguration, 5.0e6 * secondsPerYear, variableUpperMasses, productionUpperMass,
        productionLowerMass, potentials, viscosities, rollbackUpperEnthalpy, rollbackLowerEnthalpy,
        rollbackUpperTemperature, rollbackLowerTemperature, workspace, rollbackUpperRadiogenic,
        normOverflowLowerRadiogenic);
    const double fieldThreeLowerColumnEnthalpyPeak =
        *std::max_element(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end());
    const bool lateStageTransportRollbackAtomic =
        lateStageTransportFailed && fieldThreeLowerColumnEnthalpyPeak > 1.0e12 &&
        rollbackUpperEnthalpy == initialUpperEnthalpy && rollbackLowerEnthalpy == initialLowerEnthalpy &&
        rollbackUpperTemperature == initialUpperTemperature && rollbackLowerTemperature == initialLowerTemperature &&
        rollbackUpperRadiogenic == initialUpperRadiogenic &&
        normOverflowLowerRadiogenic == normOverflowLowerRadiogenicStart;

    requireSimulationCondition(
        failureCount,
        controlSucceeded && fullTransportSucceeded && maximumNorthernEddyDifference > 0.05 &&
            fullNorthVariance < 0.85 * controlNorthVariance && southernQuiescentBitExact &&
            std::abs(finalEnergy - initialEnergy) <= 1.0e-13 * initialEnergy &&
            std::abs(finalRadiogenic - initialRadiogenic) <= 1.0e-13 * initialRadiogenic &&
            overflowRejectedAtomically && lateStageTransportRollbackAtomic,
        "Integrated local Prandtl eddy transport provides verified extra northern smoothing over advection-only "
        "control, keeps quiescent south bit-identical, conserves <1e-13, and rolls back all 6 spans atomically on "
        "early or mid-solve field-#4 norm overflow");
}

} // namespace derivean::simulation::test
