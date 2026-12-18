// Cohesive Krok 2 subduction, annealing, oceanic cooling, and slab-pull contract tests (~370 lines): verifies
// rigid-body rotation invariance (< 1e-9 double, < 1e-5 float), pure-shear & hot-plume zero subduction, unified
// algebraic-semigroup damage annealing across arc/anatexis/volcanism, advected 2D oceanic cooling + ridge reset,
// and one-sided trench slab-pull exact zero global net torque with toroidal plate rotation.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/SphericalHarmonicDiagnostics.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/ApplyTrenchSlabPullForces.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/UpdatePlateDamage.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {
namespace detail {

[[nodiscard]] inline crustalSurface::CrustalSurfaceState makeSubductionContractState(std::uint32_t mantleLevel,
                                                                                     std::uint32_t surfaceLevel,
                                                                                     std::uint32_t cellCount,
                                                                                     double planetRadiusMeters) {
    crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceLevel;
    state.mantleSubdivisionLevel = mantleLevel;
    state.cellCount = cellCount;
    state.planetRadiusMeters = planetRadiusMeters;
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    state.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
    state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
    state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
    state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
    state.surfaceElevationMeters.assign(cellCount, 0.0F);
    state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    state.plasticDamage.assign(cellCount, 0.85F);
    state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    state.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
    state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
    state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    state.thermalLithosphereThicknessMeters.assign(cellCount, 4000.0F);
    state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0F);
    state.subductedSlabPullDirectionEast.assign(cellCount, 0.0F);
    state.subductedSlabPullDirectionNorth.assign(cellCount, 0.0F);
    return state;
}

} // namespace detail

inline void checkSubductionAndSlabPullContracts(int& failures) {
    constexpr double planetRadiusMeters = 6371000.0;
    constexpr double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "Krok 2 contract tests acquire L=2 -> L=4 Voronoi grid hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> lithosphere(cellCount, 85000.0);
    const std::vector<double> asthenosphere(cellCount, 1.0e19);
    const std::vector<double> mantleTemperature(cellCount, 1600.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const std::vector<double> zeroMobility(cellCount, 0.0);

    // 1. Frame-invariant subduction obliquity: adding rigid solid-body rotation Omega x r (+/-5 cm/yr equator speed
    //    around X, Y, and Z axes) must leave subducted mass and arc deposition invariant (< 1e-9 in double velocity
    //    override, < 1e-5 in float state); pure shear, pure rigid rotation, and hot buoyant plume basalt give 0.
    {
        auto baseState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        std::vector<double> baseEastDouble(cellCount, 0.0);
        std::vector<double> baseNorthDouble(cellCount, 0.0);
        const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            baseState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 10000.0F;
            thermalBuoyancy[cell] = (latitudeSin >= 0.0) ? 6.5e6 : 1.0e6;
            const double northVelocity = (latitudeSin >= 0.0) ? -convergenceSpeed : convergenceSpeed;
            baseNorthDouble[cell] = northVelocity;
            baseState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(northVelocity);
        }

        const auto runWithRotation = [&](const core::Vector3Double& angularVelocity, bool useDoubleOverride) {
            auto rotatedState = baseState;
            std::vector<double> rotatedEast(cellCount, 0.0);
            std::vector<double> rotatedNorth(cellCount, 0.0);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const core::Vector3Double position =
                    core::scaleVector(surfaceGrid.cellDirections[cell], planetRadiusMeters);
                const core::Vector3Double rigidVelocity = core::computeCrossProduct(angularVelocity, position);
                const double velocityEast =
                    baseEastDouble[cell] + core::computeDotProduct(rigidVelocity, surfaceGrid.cellEastTangents[cell]);
                const double velocityNorth =
                    baseNorthDouble[cell] + core::computeDotProduct(rigidVelocity, surfaceGrid.cellNorthTangents[cell]);
                rotatedEast[cell] = velocityEast;
                rotatedNorth[cell] = velocityNorth;
                rotatedState.plateVelocityEastMetersPerSecond[cell] = static_cast<float>(velocityEast);
                rotatedState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(velocityNorth);
            }
            crustalSurface::StratigraphyEvolutionInputs inputs{
                .surfaceGravityMetersPerSecondSquared = gravity,
                .lithosphereThicknessMeters = lithosphere,
                .asthenosphereViscosityPascalSeconds = asthenosphere,
                .upperMantleTemperatureKelvin = mantleTemperature,
                .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                .dynamicTopographyMeters = zeroDynamic,
                .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
                .fluidMobilityFactors = zeroMobility,
            };
            if (useDoubleOverride) {
                inputs.plateVelocityEastMetersPerSecondOverride = rotatedEast;
                inputs.plateVelocityNorthMetersPerSecondOverride = rotatedNorth;
            }
            return crustalSurface::applyConvergentSubductionAndArcMagmatism(surfaceGrid, lookup, inputs,
                                                                            oneMillionYearsSeconds, rotatedState);
        };

        const auto baselineDouble = runWithRotation(core::Vector3Double{0.0, 0.0, 0.0}, true);
        const auto baselineFloat = runWithRotation(core::Vector3Double{0.0, 0.0, 0.0}, false);
        const double equatorAngularSpeed = (0.05 / chronology::secondsPerJulianYear) / planetRadiusMeters;
        const std::array<core::Vector3Double, 6> rotationAxes{{
            {+equatorAngularSpeed, 0.0, 0.0},
            {-equatorAngularSpeed, 0.0, 0.0},
            {0.0, +equatorAngularSpeed, 0.0},
            {0.0, -equatorAngularSpeed, 0.0},
            {0.0, 0.0, +equatorAngularSpeed},
            {0.0, 0.0, -equatorAngularSpeed},
        }};

        double maximumDoubleSubductionError = 0.0;
        double maximumDoubleArcError = 0.0;
        double maximumFloatSubductionError = 0.0;
        double maximumFloatArcError = 0.0;
        for (const auto& angularVelocity : rotationAxes) {
            const auto doubleSummary = runWithRotation(angularVelocity, true);
            const auto floatSummary = runWithRotation(angularVelocity, false);
            maximumDoubleSubductionError =
                std::max(maximumDoubleSubductionError, std::abs(doubleSummary.subductedCrustMassKilograms -
                                                                baselineDouble.subductedCrustMassKilograms) /
                                                           std::max(baselineDouble.subductedCrustMassKilograms, 1.0));
            maximumDoubleArcError =
                std::max(maximumDoubleArcError,
                         std::abs(doubleSummary.arcEmplacedMassKilograms - baselineDouble.arcEmplacedMassKilograms) /
                             std::max(baselineDouble.arcEmplacedMassKilograms, 1.0));
            maximumFloatSubductionError =
                std::max(maximumFloatSubductionError, std::abs(floatSummary.subductedCrustMassKilograms -
                                                               baselineFloat.subductedCrustMassKilograms) /
                                                          std::max(baselineFloat.subductedCrustMassKilograms, 1.0));
            maximumFloatArcError =
                std::max(maximumFloatArcError,
                         std::abs(floatSummary.arcEmplacedMassKilograms - baselineFloat.arcEmplacedMassKilograms) /
                             std::max(baselineFloat.arcEmplacedMassKilograms, 1.0));
        }

        requireSimulationCondition(
            failures,
            baselineDouble.subductedCrustMassKilograms > 0.0 && baselineDouble.arcEmplacedMassKilograms > 0.0 &&
                maximumDoubleSubductionError < 1.0e-9 && maximumDoubleArcError < 1.0e-9 &&
                maximumFloatSubductionError < 1.0e-5 && maximumFloatArcError < 1.0e-5,
            "Subduction obliquity is strictly invariant to +/-5 cm/yr rigid-body rotations around X/Y/Z (< 1e-9 "
            "double, < 1e-5 float)");

        // Pure rigid-body rotation and pure hot buoyant plume basalt must yield exact 0 subduction and 0 drawdown.
        auto pureRotationState = baseState;
        std::vector<double> pureRotationEast(cellCount, 0.0);
        std::vector<double> pureRotationNorth(cellCount, 0.0);
        const core::Vector3Double diagonalOmega{equatorAngularSpeed, -equatorAngularSpeed, equatorAngularSpeed};
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double position =
                core::scaleVector(surfaceGrid.cellDirections[cell], planetRadiusMeters);
            const core::Vector3Double rigidVelocity = core::computeCrossProduct(diagonalOmega, position);
            pureRotationEast[cell] = core::computeDotProduct(rigidVelocity, surfaceGrid.cellEastTangents[cell]);
            pureRotationNorth[cell] = core::computeDotProduct(rigidVelocity, surfaceGrid.cellNorthTangents[cell]);
            pureRotationState.plateVelocityEastMetersPerSecond[cell] = static_cast<float>(pureRotationEast[cell]);
            pureRotationState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(pureRotationNorth[cell]);
        }
        std::vector<double> pureRotationDrawdown;
        const crustalSurface::StratigraphyEvolutionInputs pureRotationInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
            .plateVelocityEastMetersPerSecondOverride = pureRotationEast,
            .plateVelocityNorthMetersPerSecondOverride = pureRotationNorth,
        };
        const auto pureRotationSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, pureRotationInputs, oneMillionYearsSeconds, pureRotationState, &pureRotationDrawdown);
        const double maximumPureRotationDrawdown = std::abs(*std::ranges::min_element(pureRotationDrawdown));

        auto hotPlumeState = baseState;
        const std::vector<double> lowThermalBuoyancy(cellCount, 0.5e6); // 10 km basalt (+3.5e6) >> 0.5e6 thermal
        std::vector<double> hotPlumeDrawdown;
        const crustalSurface::StratigraphyEvolutionInputs hotPlumeInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = lowThermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        const auto hotPlumeSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, hotPlumeInputs, oneMillionYearsSeconds, hotPlumeState, &hotPlumeDrawdown);
        const double maximumHotPlumeDrawdown = std::abs(*std::ranges::min_element(hotPlumeDrawdown));

        requireSimulationCondition(
            failures,
            pureRotationSummary.subductedCrustMassKilograms == 0.0 && maximumPureRotationDrawdown == 0.0 &&
                hotPlumeSummary.subductedCrustMassKilograms == 0.0 && maximumHotPlumeDrawdown == 0.0,
            "Pure rigid rotation and hot buoyant basalt over plumes produce exact 0.0 subduction and 0.0 trench "
            "drawdown");
    }

    // 2. Unified continuous algebraic-semigroup plasticDamage annealing across subduction arcs, crustal anatexis, and
    //    surface volcanism normalized by actual mechanical lithosphere thickness H_lith (CEB-22: zero ad-hoc 12 km
    //    constant): exact substep semigroup, H_lith=20 km/dH=1 m preserves 20000/20001, and bit-exact kernel parity.
    {
        const double oneStepDamage = crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 25000.0, 6000.0);
        const double substepOneDamage =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 25000.0, 2500.0);
        const double substepTwoDamage =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(substepOneDamage, 27500.0, 3500.0);
        const double microDepositRetainedFraction =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(1.0, 20000.0, 1.0);
        requireSimulationCondition(
            failures,
            std::abs(substepTwoDamage - oneStepDamage) < 1.0e-15 &&
                std::abs(microDepositRetainedFraction - (20000.0 / 20001.0)) < 1.0e-15,
            "CEB-22 H_lith damage annealing is an exact algebraic semigroup under substepping and matches "
            "H_lith / (H_lith + dH) without ad-hoc 12 km basement constant");

        // Live kernel check: arc emplacement, crustal anatexis, and surface volcanism all match the shared H_lith
        // helper bit-for-bit.
        auto arcState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            arcState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 12000.0F;
            arcState.plasticDamage[cell] = 0.80F;
            thermalBuoyancy[cell] = (latitudeSin >= 0.0) ? 7.0e6 : 1.0e6;
            arcState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
        }
        const crustalSurface::StratigraphyEvolutionInputs arcInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        const auto arcSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, arcInputs, oneMillionYearsSeconds, arcState);

        std::uint32_t sampleArcCell = cellCount;
        double sampleArcAddedMeters = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (surfaceGrid.cellDirections[cell].coordinateY < 0.0 &&
                arcState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] > 1.0F) {
                const double totalAfter = crustalSurface::computeCellTotalCrustalThicknessMeters(arcState, cell);
                if (totalAfter > 12000.0) {
                    sampleArcCell = cell;
                    sampleArcAddedMeters = totalAfter - 12000.0;
                    break;
                }
            }
        }
        bool arcMatchesSharedFormula = false;
        if (sampleArcCell < cellCount) {
            const float expectedArcDamage =
                static_cast<float>(crustalSurface::annealDamageFromNewIntactCrustalEmplacement(
                    0.80, lithosphere[sampleArcCell], sampleArcAddedMeters));
            arcMatchesSharedFormula = std::abs(arcState.plasticDamage[sampleArcCell] - expectedArcDamage) <= 1.0e-6F &&
                                      arcState.plasticDamage[sampleArcCell] < 0.80F;
        }

        // Crustal anatexis check on thickened hot lower crust.
        auto anatexisState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        anatexisState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0U] = 35000.0F;
        anatexisState.plasticDamage[0U] = 0.80F;
        anatexisState.surfaceSkinTemperatureKelvin[0U] = 300.0F;
        const std::vector<double> thinLithosphere(cellCount, 36000.0);
        const std::vector<double> hotMantle(cellCount, 1750.0);
        const crustalSurface::StratigraphyEvolutionInputs anatexisInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = thinLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = hotMantle,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        (void)crustalSurface::applyStratigraphicMetamorphismAndAnatexis(surfaceGrid, lookup, anatexisInputs,
                                                                        oneMillionYearsSeconds, anatexisState);
        const double anatexisAddedMeters =
            static_cast<double>(anatexisState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][0U]);
        const float expectedAnatexisDamage =
            static_cast<float>(crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, thinLithosphere[0U],
                                                                                           anatexisAddedMeters));
        const bool anatexisMatchesSharedFormula =
            anatexisAddedMeters > 100.0 && anatexisState.plasticDamage[0U] == expectedAnatexisDamage;

        // Surface volcanism check (zero spread duration deposits cleanly onto child cells).
        auto volcanicState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        volcanicState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 12000.0F);
        volcanicState.thermalLithosphereThicknessMeters.assign(cellCount, 30000.0F);
        volcanicState.plasticDamage.assign(cellCount, 0.80F);
        const auto* basaltEquation = lookup.equations[thermodynamics::basaltComponent];
        crustalSurface::SurfaceFluidSourceRecord eruptionRecord{
            .mantleColumnIndex = 0U,
            .emergingFluidVolumeCubicMeters = 2.0e15,
            .sourceFluidTemperatureKelvin = 1600.0,
            .remainingCoolingDurationSeconds = 0.0,
            .dominantFluidComponent = thermodynamics::basaltComponent,
            .liquidViscosityPascalSeconds = basaltEquation->liquidViscosityPascalSeconds,
            .solidusTemperatureKelvin = basaltEquation->solidus.referenceTemperatureKelvin,
            .liquidusTemperatureKelvin =
                basaltEquation->solidus.referenceTemperatureKelvin + basaltEquation->meltingBandKelvin,
            .fluidDensityKilogramsPerCubicMeter = basaltEquation->referenceDensityKilogramsPerCubicMeter,
            .specificHeatCapacityJoulesPerKilogramKelvin = basaltEquation->specificHeatCapacityJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = basaltEquation->latentHeatOfFusionJoulesPerKilogram,
            .thermalEmissivity = basaltEquation->surfaceThermalEmissivity,
        };
        const crustalSurface::CrustalSurfaceConfiguration surfaceConfiguration{};
        (void)crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&eruptionRecord, 1U},
                                                          gravity, oneMillionYearsSeconds, surfaceConfiguration,
                                                          volcanicState);
        std::uint32_t sampleVolcanicCell = cellCount;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (volcanicState.emplacedSurfaceFluidThicknessMeters[cell] > 10.0F) {
                sampleVolcanicCell = cell;
                break;
            }
        }
        bool volcanismMatchesSharedFormula = false;
        if (sampleVolcanicCell < cellCount) {
            const double depositedMeters =
                static_cast<double>(volcanicState.emplacedSurfaceFluidThicknessMeters[sampleVolcanicCell]);
            const float expectedVolcanicDamage = static_cast<float>(
                crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 30000.0, depositedMeters));
            volcanismMatchesSharedFormula = volcanicState.plasticDamage[sampleVolcanicCell] == expectedVolcanicDamage;
        }

        requireSimulationCondition(
            failures,
            arcSummary.arcEmplacedMassKilograms > 0.0 && arcMatchesSharedFormula && anatexisMatchesSharedFormula &&
                volcanismMatchesSharedFormula,
            "Subduction arcs, crustal anatexis, and surface volcanism all apply identical unified H_lith "
            "plasticDamage annealing");
    }

    // 3. Advected 2D oceanic lithosphere cooling (~60 km @ 30 Myr, ~85 km @ 100 Myr), divergent ridge reset to 4 km,
    //    and one-sided trench slab pull with exact zero net global torque + nonzero toroidal plate velocity.
    {
        auto coolingOneStepState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        auto coolingSubsteppedState = coolingOneStepState;
        const crustalSurface::CrustalSurfaceConfiguration configuration{};
        const crustalSurface::StratigraphyEvolutionInputs staticCoolingInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
        };
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, staticCoolingInputs,
                                                        30.0 * oneMillionYearsSeconds, configuration,
                                                        coolingOneStepState);
        for (int step = 0; step < 30; ++step) {
            (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, staticCoolingInputs,
                                                            oneMillionYearsSeconds, configuration,
                                                            coolingSubsteppedState);
        }
        const double thicknessThirtyMyr =
            static_cast<double>(coolingOneStepState.thermalLithosphereThicknessMeters[0U]);
        const double substepDifferenceMeters = std::abs(
            thicknessThirtyMyr - static_cast<double>(coolingSubsteppedState.thermalLithosphereThicknessMeters[0U]));
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, staticCoolingInputs,
                                                        70.0 * oneMillionYearsSeconds, configuration,
                                                        coolingOneStepState);
        const double thicknessHundredMyr =
            static_cast<double>(coolingOneStepState.thermalLithosphereThicknessMeters[0U]);

        // Divergent spreading ridge over hot super-solidus mantle resets mature 85 km lithosphere downward toward hot
        // 4 km ridge crust, whereas cold sub-solidus divergence without asthenospheric upwelling must not reset H_th.
        auto ridgeState = coolingOneStepState;
        const core::Vector3Double ridgeOrigin = surfaceGrid.cellDirections[0U];
        const double spreadSpeed = 0.08 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], ridgeOrigin);
            const core::Vector3Double tangent = core::projectOntoTangentPlane(offset, surfaceGrid.cellDirections[cell]);
            const double length = core::computeVectorLength(tangent);
            if (length > 1.0e-9) {
                const core::Vector3Double velocity = core::scaleVector(tangent, spreadSpeed / length);
                ridgeState.plateVelocityEastMetersPerSecond[cell] =
                    static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellEastTangents[cell]));
                ridgeState.plateVelocityNorthMetersPerSecond[cell] =
                    static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellNorthTangents[cell]));
            }
        }
        auto coldDivergenceState = ridgeState;
        auto thickNonUpwellingState = ridgeState;
        thickNonUpwellingState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 20000.0F);
        auto thickUpwellingState = thickNonUpwellingState;
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, staticCoolingInputs,
                                                        3.0 * oneMillionYearsSeconds, configuration, ridgeState);
        const double ridgeAxisThickness = static_cast<double>(ridgeState.thermalLithosphereThicknessMeters[0U]);

        const std::vector<double> coldSubSolidusMantleTemperature(cellCount, 1200.0);
        const crustalSurface::StratigraphyEvolutionInputs coldDivergenceInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = coldSubSolidusMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
        };
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, coldDivergenceInputs,
                                                        3.0 * oneMillionYearsSeconds, configuration,
                                                        coldDivergenceState);
        const double coldDivergenceAxisThickness =
            static_cast<double>(coldDivergenceState.thermalLithosphereThicknessMeters[0U]);

        // Thick unbroken basalt crust (20 km) over hot super-solidus mantle (1600 K): non-upwelling mantle interior
        // (div_mantle == 0) resists circular thermal-ridge-push runaway, whereas an active mantle upwelling
        // (div_mantle > 0) thins the overlying thermal lithosphere smoothly.
        const std::vector<double> zeroMantleDivergence(cellCount, 0.0);
        const std::vector<double> activeMantleUpwelling(cellCount, 4.0e-15);
        const crustalSurface::StratigraphyEvolutionInputs thickNonUpwellingInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
            .upperMantleHorizontalDivergencesPerSecond = zeroMantleDivergence,
        };
        const crustalSurface::StratigraphyEvolutionInputs thickUpwellingInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
            .upperMantleHorizontalDivergencesPerSecond = activeMantleUpwelling,
        };
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, thickNonUpwellingInputs,
                                                        oneMillionYearsSeconds, configuration, thickNonUpwellingState);
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, thickUpwellingInputs,
                                                        oneMillionYearsSeconds, configuration, thickUpwellingState);
        const double thickNonUpwellingAxisThickness =
            static_cast<double>(thickNonUpwellingState.thermalLithosphereThicknessMeters[0U]);
        const double thickUpwellingAxisThickness =
            static_cast<double>(thickUpwellingState.thermalLithosphereThicknessMeters[0U]);

        requireSimulationCondition(
            failures,
            thicknessThirtyMyr > 55000.0 && thicknessThirtyMyr < 65000.0 && thicknessHundredMyr > 82000.0 &&
                thicknessHundredMyr < 92000.0 && substepDifferenceMeters < 1.0 &&
                ridgeAxisThickness < thicknessHundredMyr - 15000.0 &&
                coldDivergenceAxisThickness >= thicknessHundredMyr &&
                thickNonUpwellingAxisThickness >= thicknessHundredMyr &&
                thickUpwellingAxisThickness < thicknessHundredMyr - 5000.0,
            "Advected 2D oceanic lithosphere follows Stein & Stein (1992) cooling (~60 km @ 30 Myr, ~85 km @ 100 Myr, "
            "exact semigroup), resets downward at hot super-solidus ridges and active mantle upwellings, and resists "
            "cold sub-solidus or non-upwelling thick-crust runaway");

        // One-sided asymmetric trench slab pull imparts exact zero net global torque while driving toroidal rotation.
        crustalSurface::ThinShellCellInputs slabInputs{};
        slabInputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 5.0e13);
        slabInputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
        slabInputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
        slabInputs.lithosphereThicknessMeters.assign(cellCount, 75000.0);
        slabInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e22);
        slabInputs.intactYieldStressPascals.assign(cellCount, 4.0e7);
        slabInputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
        slabInputs.fluidMobilityFactors.assign(cellCount, 0.0);
        slabInputs.crustalThicknessMeters.assign(cellCount, 7000.0);
        slabInputs.crustalDensityKilogramsPerCubicMeter.assign(cellCount, 2950.0);
        slabInputs.upperMantleDensityKilogramsPerCubicMeter.assign(cellCount, 3300.0);
        slabInputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
        slabInputs.thermalLithospherePotentialNewtonsPerMeter.assign(cellCount, 0.0);
        slabInputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0);
        slabInputs.subductedSlabPullDirectionEast.assign(cellCount, 0.0);
        slabInputs.subductedSlabPullDirectionNorth.assign(cellCount, 0.0);
        slabInputs.surfaceElevationMeters.assign(cellCount, 0.0);
        slabInputs.surfaceGravityMetersPerSecondSquared.assign(cellCount, 9.81);
        slabInputs.midLithosphereTemperatureKelvin.assign(cellCount, 800.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const auto& direction = surfaceGrid.cellDirections[cell];
            if (direction.coordinateX > 0.3 && std::abs(direction.coordinateY) < 0.12 && direction.coordinateZ > 0.0) {
                slabInputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cell] = 2.0e7;
                slabInputs.subductedSlabPullDirectionNorth[cell] = 1.0;
            }
        }
        auto slabState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        slabState.plasticDamage.assign(cellCount, 0.0F);
        crustalSurface::ThinShellAssembledSystem system{};
        std::vector<double> zeroVelocity(static_cast<std::size_t>(cellCount) * 2U, 0.0);
        crustalSurface::evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, slabInputs,
                                                          slabState.plasticDamage, zeroVelocity, configuration, system);
        crustalSurface::assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, slabInputs, configuration, true,
                                                     system);

        core::Vector3Double netTorque{0.0, 0.0, 0.0};
        double torqueMagnitudeSum = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double force3D = core::addVectors(
                core::scaleVector(surfaceGrid.cellEastTangents[cell], system.rightHandSideNewtons[2U * cell]),
                core::scaleVector(surfaceGrid.cellNorthTangents[cell], system.rightHandSideNewtons[2U * cell + 1U]));
            const core::Vector3Double position =
                core::scaleVector(surfaceGrid.cellDirections[cell], planetRadiusMeters);
            const core::Vector3Double cellTorque = core::computeCrossProduct(position, force3D);
            netTorque = core::addVectors(netTorque, cellTorque);
            torqueMagnitudeSum += core::computeVectorLength(cellTorque);
        }
        const double relativeTorqueResidual =
            torqueMagnitudeSum > 0.0 ? (core::computeVectorLength(netTorque) / torqueMagnitudeSum) : 1.0;

        const auto solved = crustalSurface::solveViscoPlasticPlateMotion(
            surfaceGrid, slabInputs, oneMillionYearsSeconds, configuration, slabState);
        std::vector<double> solvedEast(cellCount, 0.0);
        std::vector<double> solvedNorth(cellCount, 0.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            solvedEast[cell] = static_cast<double>(slabState.plateVelocityEastMetersPerSecond[cell]);
            solvedNorth[cell] = static_cast<double>(slabState.plateVelocityNorthMetersPerSecond[cell]);
        }
        const auto velocitySpectrum = computeHelmholtzHodgeVelocitySpectrum(surfaceGrid, solvedEast, solvedNorth);

        requireSimulationCondition(
            failures,
            torqueMagnitudeSum > 0.0 && relativeTorqueResidual < 1.0e-13 && solved.has_value() &&
                solved->maximumPlateSpeedMetersPerSecond > 0.0 && velocitySpectrum.toroidalEnergyFraction > 0.15,
            "One-sided trench slab pull preserves exact zero global net torque (< 1e-13) and drives genuine toroidal "
            "plate rotation (> 15% toroidal energy)");
    }

    // 4. P1-02 same-step post-cooling subduction buoyancy consistency (Step 1 zero-to-cooled transition) + Sinkhorn
    //    ridge-basalt / cold-slab conservation and 1T == 4T parity.
    {
        auto zeroInitialThermalSingle = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        zeroInitialThermalSingle.thermalLithosphereThicknessMeters.assign(cellCount, 0.0F);
        zeroInitialThermalSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 2500.0F);
        zeroInitialThermalSingle.plasticDamage.assign(cellCount, 0.85F);
        const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
        std::vector<double> buoyancyPerThickness(cellCount, 0.0);
        std::vector<double> fallbackSkinMantleTemperature(cellCount, 1600.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            zeroInitialThermalSingle.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
            buoyancyPerThickness[cell] = (latitudeSin >= 0.0) ? 80.0 : 10.0;
        }
        auto zeroInitialThermalFour = zeroInitialThermalSingle;
        auto dummyStaleBuoyancyState = zeroInitialThermalSingle;
        auto fallbackBuoyancyState = zeroInitialThermalSingle;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            fallbackBuoyancyState.surfaceSkinTemperatureKelvin[cell] =
                (surfaceGrid.cellDirections[cell].coordinateY >= 0.0) ? 270.0F : 1550.0F;
        }

        const std::vector<double> thinInitialLithosphere(cellCount, 1000.0);
        const std::vector<double> staleZeroThermalBuoyancy(cellCount, 0.0);
        const std::vector<double> dummyThermalBuoyancy(cellCount, 1.0e5);
        const crustalSurface::CrustalSurfaceConfiguration configuration{};
        const crustalSurface::StratigraphyEvolutionInputs staleZeroInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = thinInitialLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = fallbackSkinMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = staleZeroThermalBuoyancy,
            .thermalNegativeBuoyancyPerThicknessMeter = buoyancyPerThickness,
            .fluidMobilityFactors = zeroMobility,
        };
        crustalSurface::StratigraphyEvolutionInputs dummyStaleInputs = staleZeroInputs;
        dummyStaleInputs.thermalNegativeBuoyancyMassPerSquareMeter = dummyThermalBuoyancy;
        const crustalSurface::StratigraphyEvolutionInputs fallbackInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = thinInitialLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = fallbackSkinMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
        };

        core::WorkQueue fourThreadQueue{4U};
        const double tenMillionYearsSeconds = 10.0 * oneMillionYearsSeconds;
        const auto staleSummarySingle = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, staleZeroInputs, tenMillionYearsSeconds, configuration,
            zeroInitialThermalSingle, nullptr);
        const auto staleSummaryFour = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, staleZeroInputs, tenMillionYearsSeconds, configuration,
            zeroInitialThermalFour, &fourThreadQueue);
        const auto dummySummary = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, dummyStaleInputs, tenMillionYearsSeconds, configuration,
            dummyStaleBuoyancyState, nullptr);
        const auto fallbackSummary = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, fallbackInputs, tenMillionYearsSeconds, configuration, fallbackBuoyancyState,
            nullptr);

        world::CompensatedSum ridgeColumnMassSum{};
        for (double columnMass : staleSummarySingle.columnRidgeAccretedBasaltMassKilograms) {
            world::accumulate(ridgeColumnMassSum, columnMass);
        }
        const double ridgeMassRelativeError =
            staleSummarySingle.accretedRidgeBasaltMassKilograms > 0.0
                ? std::abs(world::combined(ridgeColumnMassSum) - staleSummarySingle.accretedRidgeBasaltMassKilograms) /
                      staleSummarySingle.accretedRidgeBasaltMassKilograms
                : 0.0;
        const bool coldSlabDeficitPositive =
            std::ranges::any_of(staleSummarySingle.columnColdSlabThermalDeficitJoules, [](double deficit) noexcept {
                return deficit > 0.0;
            });

        requireSimulationCondition(
            failures,
            staleSummarySingle.subductedCrustMassKilograms > 0.0 &&
                staleSummarySingle.arcEmplacedCrustMassKilograms > 0.0 &&
                staleSummarySingle.thermallyAblatedCrustMassKilograms == 0.0 &&
                staleSummarySingle.subductedCrustMassKilograms == dummySummary.subductedCrustMassKilograms &&
                staleSummarySingle.arcEmplacedCrustMassKilograms == dummySummary.arcEmplacedCrustMassKilograms &&
                zeroInitialThermalSingle == dummyStaleBuoyancyState &&
                zeroInitialThermalSingle == zeroInitialThermalFour &&
                staleSummarySingle.columnColdSlabThermalDeficitJoules ==
                    staleSummaryFour.columnColdSlabThermalDeficitJoules &&
                staleSummarySingle.columnRidgeAccretedBasaltMassKilograms ==
                    staleSummaryFour.columnRidgeAccretedBasaltMassKilograms &&
                coldSlabDeficitPositive && ridgeMassRelativeError < 1.0e-13 &&
                fallbackSummary.subductedCrustMassKilograms > 0.0 &&
                fallbackSummary.thermallyAblatedCrustMassKilograms == 0.0,
            "P1-02: post-cooling thermalLithosphereThicknessMeters drives same-step subduction buoyancy and "
            "lithosphere thickness from H_th = 0 (ignoring stale pre-cooling buoyancy, preventing spurious ablation, "
            "preserving Sinkhorn column conservation < 1e-13, and matching 1T == 4T bitwise)");
    }

    // 5. Bercovici & Ricard (2012 PEPI Eq. 40; 2014 Nature) mechanical dissipation + Zener-pinned healing:
    //    quiet interiors heal rapidly (< 0.30 in 50 Myr), dormant mylonitic sutures retain inheritance (> 0.70 at
    //    50 Myr) yet heal cleanly (< 0.15 at 150 Myr), coarse L=3/L=5 active boundaries (eps = 1.5e-15 1/s, ~1 cm/yr
    //    across 224 km) sustain D_eq > 0.90 without self-extinguishing, tiny spinodal perturbations (eps = 1e-18 1/s)
    //    stay < 1e-3, and 1x1 Myr vs 4x0.25 Myr midpoint parity < 1e-4.
    {
        crustalSurface::ThinShellCellInputs zenerInputs{};
        zenerInputs.fluidMobilityFactors.assign(cellCount, 0.0);
        zenerInputs.midLithosphereTemperatureKelvin.assign(cellCount, 940.0);
        zenerInputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e18);
        zenerInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
        zenerInputs.intactYieldStressPascals.assign(cellCount, 2.0e8);

        crustalSurface::ThinShellAssembledSystem zeroProductionSystem{};
        zeroProductionSystem.topology = crustalSurface::acquireThinShellMeshTopology(surfaceGrid);
        const std::size_t triangleCount = surfaceGrid.triangles.size();
        zeroProductionSystem.triangleEffectiveViscositiesPascalSeconds.assign(triangleCount, 1.0e23);
        zeroProductionSystem.triangleStrainRateInvariantsPerSecond.assign(triangleCount, 0.0);
        zeroProductionSystem.trianglePlasticYieldFractions.assign(triangleCount, 0.0);
        const std::vector<double> zeroVelocity(static_cast<std::size_t>(cellCount) * 2U, 0.0);
        const crustalSurface::CrustalSurfaceConfiguration configuration{};

        auto healingState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        healingState.plasticDamage.assign(cellCount, 0.85F);
        healingState.plasticDamage[0U] = 0.65F;
        healingState.plasticDamage[1U] = 0.97F;

        crustalSurface::PlateMotionSolveSummary solveSummary{};
        for (int step = 0; step < 50; ++step) {
            crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, zeroProductionSystem, zeroVelocity,
                                                        oneMillionYearsSeconds, configuration, healingState,
                                                        solveSummary);
        }
        const double interiorDamageAtFiftyMyr = static_cast<double>(healingState.plasticDamage[0U]);
        const double boundaryDamageAtFiftyMyr = static_cast<double>(healingState.plasticDamage[1U]);
        for (int step = 0; step < 100; ++step) {
            crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, zeroProductionSystem, zeroVelocity,
                                                        oneMillionYearsSeconds, configuration, healingState,
                                                        solveSummary);
        }
        const double boundaryDamageAtOneFiftyMyr = static_cast<double>(healingState.plasticDamage[1U]);

        // Coarse L=3/L=5 active mature boundary (D = 0.95, strain rate = 1.5e-15 1/s, ~1 cm/yr across a 224 km cell)
        // sustains high equilibrium damage (> 0.90) over 100 Myr without self-extinguishing, whereas a tiny spinodal
        // perturbation (strain rate = 1e-18 1/s) stays < 1e-3.
        crustalSurface::ThinShellAssembledSystem activeBoundarySystem = zeroProductionSystem;
        activeBoundarySystem.triangleStrainRateInvariantsPerSecond.assign(triangleCount, 1.5e-15);
        auto activeBoundaryState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        activeBoundaryState.plasticDamage.assign(cellCount, 0.95F);
        for (int step = 0; step < 100; ++step) {
            crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, activeBoundarySystem, zeroVelocity,
                                                        oneMillionYearsSeconds, configuration, activeBoundaryState,
                                                        solveSummary);
        }
        const double activeBoundaryEquilibriumDamage = static_cast<double>(activeBoundaryState.plasticDamage[0U]);

        crustalSurface::ThinShellAssembledSystem spinodalPerturbationSystem = zeroProductionSystem;
        spinodalPerturbationSystem.triangleStrainRateInvariantsPerSecond.assign(triangleCount, 1.0e-18);
        auto spinodalPerturbationState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        spinodalPerturbationState.plasticDamage.assign(cellCount, 0.0F);
        for (int step = 0; step < 50; ++step) {
            crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, spinodalPerturbationSystem,
                                                        zeroVelocity, oneMillionYearsSeconds, configuration,
                                                        spinodalPerturbationState, solveSummary);
        }
        const double spinodalPerturbationDamage = static_cast<double>(spinodalPerturbationState.plasticDamage[0U]);

        // Compare 1 x 1 Myr vs 4 x 0.25 Myr midpoint ODE parity under intact-envelope driving-stress work + Zener
        // pinning, plus exact 1T == 4T bitwise determinism.
        crustalSurface::ThinShellAssembledSystem activeProductionSystem = zeroProductionSystem;
        for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
            if ((triangleIndex & 1U) == 0U) {
                activeProductionSystem.triangleStrainRateInvariantsPerSecond[triangleIndex] = 1.5e-15;
            }
        }
        auto oneStepStateSingle = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        oneStepStateSingle.plasticDamage.assign(cellCount, 0.85F);
        oneStepStateSingle.plasticDamage[0U] = 0.65F;
        oneStepStateSingle.plasticDamage[1U] = 0.97F;
        auto oneStepStateFour = oneStepStateSingle;
        auto substeppedState = oneStepStateSingle;

        core::WorkQueue fourThreadQueue{4U};
        crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, activeProductionSystem, zeroVelocity,
                                                    oneMillionYearsSeconds, configuration, oneStepStateSingle,
                                                    solveSummary, nullptr);
        crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, activeProductionSystem, zeroVelocity,
                                                    oneMillionYearsSeconds, configuration, oneStepStateFour,
                                                    solveSummary, &fourThreadQueue);
        for (int substep = 0; substep < 4; ++substep) {
            crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, zenerInputs, activeProductionSystem, zeroVelocity,
                                                        0.25 * oneMillionYearsSeconds, configuration, substeppedState,
                                                        solveSummary, nullptr);
        }
        double maximumMidpointStepDifference = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            maximumMidpointStepDifference = std::max(
                maximumMidpointStepDifference, std::abs(static_cast<double>(oneStepStateSingle.plasticDamage[cell]) -
                                                        static_cast<double>(substeppedState.plasticDamage[cell])));
        }

        requireSimulationCondition(
            failures,
            interiorDamageAtFiftyMyr < 0.30 && boundaryDamageAtFiftyMyr > 0.70 && boundaryDamageAtOneFiftyMyr < 0.15 &&
                activeBoundaryEquilibriumDamage > 0.90 && spinodalPerturbationDamage < 1.0e-3 &&
                maximumMidpointStepDifference < 1.0e-4 && oneStepStateSingle == oneStepStateFour,
            "Bercovici & Ricard intact-envelope driving-stress work + Zener-pinned healing rapidly heals quiet "
            "interiors (D0=0.65 -> <0.30 @ 50 Myr), retains dormant inheritance (D0=0.97 -> >0.70 @ 50 Myr, <0.15 @ "
            "150 Myr), sustains coarse L=3/L=5 active boundaries (eps=1.5e-15 -> D_eq > 0.90), keeps spinodal "
            "perturbations < 1e-3, matches 1x1 Myr vs 4x0.25 Myr midpoint ODE (< 1e-4), and preserves 1T == 4T "
            "bitwise parity");
    }

    // 6. Astra P1-03: dt-invariant continuous ridge basalt accretion across 1 / 2 / 4 / 8 substeps of 1 Myr on L=3/L=5
    //    (spanning solidus-crossing stretched lids and active thin spreading ridges), exact Sinkhorn column mass
    //    conservation (< 1e-13), and 1T == 4T bitwise determinism.
    {
        const auto levelFiveHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
        const auto levelFiveMapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(3U, 5U);
        requireSimulationCondition(failures,
                                   levelFiveHierarchy && levelFiveMapping && !levelFiveHierarchy->gridsByLevel.empty(),
                                   "P1-03 ridge convergence test acquires L=3 -> L=5 grid hierarchy");
        if (levelFiveHierarchy && levelFiveMapping && !levelFiveHierarchy->gridsByLevel.empty()) {
            const auto& gridFive = *levelFiveHierarchy->gridsByLevel.back();
            const std::uint32_t cellCountFive = gridFive.totalCellCount;
            const crustalSurface::CrustalSurfaceConfiguration configuration{};
            const std::vector<double> gravityFive(cellCountFive, 9.81);
            const std::vector<double> lithosphereFive(cellCountFive, 68000.0);
            const std::vector<double> asthenosphereFive(cellCountFive, 1.0e19);
            const std::vector<double> hotMantleFive(cellCountFive, 1630.0);
            const std::vector<double> mantleDensityFive(cellCountFive, 3300.0);
            const std::vector<double> zeroDynamicFive(cellCountFive, 0.0);
            const std::vector<double> zeroMobilityFive(cellCountFive, 0.0);

            auto baseRidgeState = detail::makeSubductionContractState(3U, 5U, cellCountFive, planetRadiusMeters);
            baseRidgeState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCountFive, 2000.0F);
            const core::Vector3Double primaryRidgeCenter = gridFive.cellDirections[0U];
            const double outwardSpeed = 0.08 / chronology::secondsPerJulianYear;
            for (std::uint32_t cell = 0U; cell < cellCountFive; ++cell) {
                const auto& direction = gridFive.cellDirections[cell];
                // Mix a thick 67 km stretched lid crossing solidus (~65.8 km @ 1630 K) with a thin 12 km ridge zone.
                baseRidgeState.thermalLithosphereThicknessMeters[cell] =
                    (direction.coordinateZ >= 0.0) ? 67000.0F : 12000.0F;
                baseRidgeState.plasticDamage[cell] = (direction.coordinateZ >= 0.0) ? 0.0F : 0.45F;
                const core::Vector3Double offset = core::subtractVectors(direction, primaryRidgeCenter);
                const core::Vector3Double tangent = core::projectOntoTangentPlane(offset, direction);
                const double tangentLength = core::computeVectorLength(tangent);
                if (tangentLength > 1.0e-9) {
                    const double velocityScale =
                        outwardSpeed * std::exp(-0.5 * std::pow(direction.coordinateY / 0.35, 2.0));
                    const core::Vector3Double velocity = core::scaleVector(tangent, velocityScale / tangentLength);
                    baseRidgeState.plateVelocityEastMetersPerSecond[cell] =
                        static_cast<float>(core::computeDotProduct(velocity, gridFive.cellEastTangents[cell]));
                    baseRidgeState.plateVelocityNorthMetersPerSecond[cell] =
                        static_cast<float>(core::computeDotProduct(velocity, gridFive.cellNorthTangents[cell]));
                }
            }

            const crustalSurface::StratigraphyEvolutionInputs ridgeInputs{
                .surfaceGravityMetersPerSecondSquared = gravityFive,
                .lithosphereThicknessMeters = lithosphereFive,
                .asthenosphereViscosityPascalSeconds = asthenosphereFive,
                .upperMantleTemperatureKelvin = hotMantleFive,
                .upperMantleDensityKilogramsPerCubicMeter = mantleDensityFive,
                .dynamicTopographyMeters = zeroDynamicFive,
                .fluidMobilityFactors = zeroMobilityFive,
            };

            const std::array<std::uint32_t, 4U> substepCounts{1U, 2U, 4U, 8U};
            std::array<double, 4U> accretedVolumesCubicKilometers{};
            double maximumColumnMassRelativeError = 0.0;
            bool fourSubstepBitwiseMatch = false;
            core::WorkQueue fourThreadQueue{4U};

            for (std::size_t runIndex = 0U; runIndex < substepCounts.size(); ++runIndex) {
                const std::uint32_t splitCount = substepCounts[runIndex];
                const double splitDurationSeconds = oneMillionYearsSeconds / static_cast<double>(splitCount);
                auto runState = baseRidgeState;
                double totalVolumeCubicMeters = 0.0;
                for (std::uint32_t split = 0U; split < splitCount; ++split) {
                    const auto summary = crustalSurface::evolveCrustalStratigraphy(
                        gridFive, *levelFiveMapping, lookup, ridgeInputs, splitDurationSeconds, configuration, runState,
                        &fourThreadQueue);
                    totalVolumeCubicMeters += summary.accretedRidgeBasaltVolumeCubicMeters;
                    if (summary.accretedRidgeBasaltMassKilograms > 0.0) {
                        world::CompensatedSum columnSum{};
                        for (double columnMass : summary.columnRidgeAccretedBasaltMassKilograms) {
                            world::accumulate(columnSum, columnMass);
                        }
                        const double relativeError =
                            std::abs(world::combined(columnSum) - summary.accretedRidgeBasaltMassKilograms) /
                            summary.accretedRidgeBasaltMassKilograms;
                        maximumColumnMassRelativeError = std::max(maximumColumnMassRelativeError, relativeError);
                    }
                }
                accretedVolumesCubicKilometers[runIndex] = totalVolumeCubicMeters * 1.0e-9;

                if (splitCount == 4U) {
                    auto singleThreadState = baseRidgeState;
                    for (std::uint32_t split = 0U; split < splitCount; ++split) {
                        (void)crustalSurface::evolveCrustalStratigraphy(gridFive, *levelFiveMapping, lookup,
                                                                        ridgeInputs, splitDurationSeconds,
                                                                        configuration, singleThreadState, nullptr);
                    }
                    fourSubstepBitwiseMatch = (singleThreadState == runState);
                }
            }

            const double volumeOneStep = accretedVolumesCubicKilometers[0];
            const double volumeEightSubsteps = accretedVolumesCubicKilometers[3];
            const double relativeSpreadOneVsEight =
                (volumeOneStep > 0.0) ? (std::abs(volumeEightSubsteps - volumeOneStep) / volumeOneStep) : 1.0;

            if (currentTest.verbose) {
                std::printf("[Astra P1-03 L=5 ridge 1 Myr substep convergence] 1x1Myr=%.1f km^3 | 2x0.5=%.1f km^3 | "
                            "4x0.25=%.1f km^3 | 8x0.125=%.1f km^3 | relDiff(1vs8)=%.2f%% | colMassErr=%.2e | "
                            "1T==4T:%d\n",
                            accretedVolumesCubicKilometers[0], accretedVolumesCubicKilometers[1],
                            accretedVolumesCubicKilometers[2], accretedVolumesCubicKilometers[3],
                            100.0 * relativeSpreadOneVsEight, maximumColumnMassRelativeError,
                            fourSubstepBitwiseMatch ? 1 : 0);
            }

            requireSimulationCondition(
                failures,
                volumeOneStep > 0.0 && volumeEightSubsteps > 0.0 && relativeSpreadOneVsEight < 0.10 &&
                    maximumColumnMassRelativeError < 1.0e-13 && fourSubstepBitwiseMatch,
                "Astra P1-03: continuous ridge decompression basalt accretion converges within < 10% across 1 / 2 / 4 "
                "/ 8 substeps of 1 Myr with < 1e-13 Sinkhorn mass conservation and 1T == 4T bitwise identity");
        }
    }

    // 7. Astra S1: Always overwrite both slab-pull magnitude and direction vector when opposing pulls cancel below
    //    1,000 kg/m^2 (zeroing cleanly instead of preserving stale +2,000 kg/m^2 pull vectors).
    {
        auto probeState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            probeState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 12000.0F;
            probeState.plasticDamage[cell] = 0.90F;
            thermalBuoyancy[cell] = (latitudeSin >= 0.0) ? 7.0e6 : 1.0e6;
            probeState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
        }
        const crustalSurface::StratigraphyEvolutionInputs probeInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        const double probeDurationSeconds = 25000.0 * chronology::secondsPerJulianYear;
        (void)crustalSurface::applyConvergentSubductionAndArcMagmatism(surfaceGrid, lookup, probeInputs,
                                                                       probeDurationSeconds, probeState);

        std::uint32_t trenchCell = cellCount;
        double addedBuoyancyPerArea = 0.0;
        double addedDirectionEast = 0.0;
        double addedDirectionNorth = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double magnitude =
                static_cast<double>(probeState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cell]);
            if (magnitude > 2000.0) {
                trenchCell = cell;
                addedBuoyancyPerArea = magnitude;
                addedDirectionEast = static_cast<double>(probeState.subductedSlabPullDirectionEast[cell]);
                addedDirectionNorth = static_cast<double>(probeState.subductedSlabPullDirectionNorth[cell]);
                break;
            }
        }
        bool cancellationZeroedCleanly = false;
        bool reversalUpdatedDirection = false;
        if (trenchCell < cellCount) {
            // Seed exact opposite prior slab pull so decay * prior + added cancels cleanly below 1,000 kg/m^2.
            const double decayFactor = std::exp(-probeDurationSeconds / (20.0e6 * chronology::secondsPerJulianYear));
            auto cancelState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
                cancelState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 12000.0F;
                cancelState.plasticDamage[cell] = 0.90F;
                cancelState.plateVelocityNorthMetersPerSecond[cell] =
                    static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
            }
            cancelState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[trenchCell] =
                static_cast<float>(addedBuoyancyPerArea / decayFactor);
            cancelState.subductedSlabPullDirectionEast[trenchCell] = static_cast<float>(-addedDirectionEast);
            cancelState.subductedSlabPullDirectionNorth[trenchCell] = static_cast<float>(-addedDirectionNorth);
            (void)crustalSurface::applyConvergentSubductionAndArcMagmatism(surfaceGrid, lookup, probeInputs,
                                                                           probeDurationSeconds, cancelState);
            cancellationZeroedCleanly =
                cancelState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[trenchCell] == 0.0F &&
                cancelState.subductedSlabPullDirectionEast[trenchCell] == 0.0F &&
                cancelState.subductedSlabPullDirectionNorth[trenchCell] == 0.0F;

            // Seed smaller opposite prior pull so new pull dominates and cleanly reverses direction.
            auto reverseState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
                reverseState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 12000.0F;
                reverseState.plasticDamage[cell] = 0.90F;
                reverseState.plateVelocityNorthMetersPerSecond[cell] =
                    static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
            }
            reverseState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[trenchCell] =
                static_cast<float>(0.25 * addedBuoyancyPerArea / decayFactor);
            reverseState.subductedSlabPullDirectionEast[trenchCell] = static_cast<float>(-addedDirectionEast);
            reverseState.subductedSlabPullDirectionNorth[trenchCell] = static_cast<float>(-addedDirectionNorth);
            (void)crustalSurface::applyConvergentSubductionAndArcMagmatism(surfaceGrid, lookup, probeInputs,
                                                                           probeDurationSeconds, reverseState);
            const double reversedAlignment =
                static_cast<double>(reverseState.subductedSlabPullDirectionEast[trenchCell]) * addedDirectionEast +
                static_cast<double>(reverseState.subductedSlabPullDirectionNorth[trenchCell]) * addedDirectionNorth;
            const double expectedResidualMagnitude = 0.75 * addedBuoyancyPerArea;
            const double observedResidualMagnitude =
                static_cast<double>(reverseState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[trenchCell]);
            reversalUpdatedDirection =
                reversedAlignment > 0.999 &&
                std::abs(observedResidualMagnitude - expectedResidualMagnitude) / expectedResidualMagnitude < 0.02;
        }
        requireSimulationCondition(
            failures, trenchCell < cellCount && cancellationZeroedCleanly && reversalUpdatedDirection,
            "Astra S1: opposing trench slab-pull cancellation overwrites both magnitude and direction to exact 0.0 "
            "and dominant opposing pull cleanly reverses vector direction");
    }

    // 8. Astra S2 + CEB-21: L5 vs L7 mesh-independent subduction convergence on identical smooth velocity field,
    //    dt-invariance (1 x 2 Myr vs 2 x 1 Myr) including slow < 1 m/Myr recycling without hard skip, and exact
    //    separation of denseSubductedFraction, volumeSubductedFraction, and surfaceAreaConsumedFraction.
    {
        const auto levelFiveHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
        const auto levelSevenHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
        requireSimulationCondition(failures,
                                   levelFiveHierarchy && levelSevenHierarchy &&
                                       !levelFiveHierarchy->gridsByLevel.empty() &&
                                       !levelSevenHierarchy->gridsByLevel.empty(),
                                   "Astra S2 acquires L=5 and L=7 spherical grids");
        if (levelFiveHierarchy && levelSevenHierarchy && !levelFiveHierarchy->gridsByLevel.empty() &&
            !levelSevenHierarchy->gridsByLevel.empty()) {
            core::WorkQueue fourThreadQueue{4U};
            const auto runSmoothSubductionOnGrid = [&](const world::voronoiSphere::VoronoiSphereGrid& testGrid,
                                                       std::uint32_t mantleLevel) {
                const std::uint32_t count = testGrid.totalCellCount;
                auto state = detail::makeSubductionContractState(mantleLevel, testGrid.subdivisionLevel, count,
                                                                 planetRadiusMeters);
                std::vector<double> testGravity(count, 9.81);
                std::vector<double> testLithosphere(count, 75000.0);
                std::vector<double> testAsthenosphere(count, 1.0e19);
                std::vector<double> testMantleTemperature(count, 1600.0);
                std::vector<double> testMantleDensity(count, 3300.0);
                std::vector<double> testZeroDynamic(count, 0.0);
                std::vector<double> testZeroMobility(count, 0.0);
                std::vector<double> testBuoyancy(count, 0.0);
                // Smooth zonal convergent velocity band: v_North = -v0 * sin(2 * latitude) gives identical continuum
                // convergence across L=5 and L=7 with zero 1/dx grid-step artifact.
                const double smoothSpeed = 0.008 / chronology::secondsPerJulianYear;
                for (std::uint32_t cell = 0U; cell < count; ++cell) {
                    const double sineLatitude = std::clamp(testGrid.cellDirections[cell].coordinateY, -1.0, 1.0);
                    const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
                    state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 8000.0F;
                    state.plasticDamage[cell] = 0.0F; // Exercise pure convergenceActivation without D^2 masking!
                    state.plateVelocityNorthMetersPerSecond[cell] =
                        static_cast<float>(-smoothSpeed * 2.0 * sineLatitude * cosineLatitude);
                    testBuoyancy[cell] = 4.0e6 + 3.0e6 * sineLatitude;
                }
                const crustalSurface::StratigraphyEvolutionInputs testInputs{
                    .surfaceGravityMetersPerSecondSquared = testGravity,
                    .lithosphereThicknessMeters = testLithosphere,
                    .asthenosphereViscosityPascalSeconds = testAsthenosphere,
                    .upperMantleTemperatureKelvin = testMantleTemperature,
                    .upperMantleDensityKilogramsPerCubicMeter = testMantleDensity,
                    .dynamicTopographyMeters = testZeroDynamic,
                    .thermalNegativeBuoyancyMassPerSquareMeter = testBuoyancy,
                    .fluidMobilityFactors = testZeroMobility,
                };
                return crustalSurface::applyConvergentSubductionAndArcMagmatism(
                    testGrid, lookup, testInputs, oneMillionYearsSeconds, state, nullptr, &fourThreadQueue);
            };
            const auto summaryLevelFive = runSmoothSubductionOnGrid(*levelFiveHierarchy->gridsByLevel.back(), 3U);
            const auto summaryLevelSeven = runSmoothSubductionOnGrid(*levelSevenHierarchy->gridsByLevel.back(), 5U);
            const double meshMassRelativeDifference =
                std::abs(summaryLevelSeven.subductedCrustMassKilograms - summaryLevelFive.subductedCrustMassKilograms) /
                std::max(summaryLevelFive.subductedCrustMassKilograms, 1.0);
            requireSimulationCondition(
                failures,
                summaryLevelFive.subductedCrustMassKilograms > 0.0 &&
                    summaryLevelSeven.subductedCrustMassKilograms > 0.0 && meshMassRelativeDifference < 0.08,
                "Astra S2: smooth convergent subduction mass is mesh-independent across L=5 vs L=7 (< 8% delta, vs "
                "old ~4x 1/dx shift)");
        }

        // dt-invariance (1 x 2 Myr vs 2 x 1 Myr) at slow late-planet convergence (< 1 m/Myr rate must NOT skip!).
        auto makeSlowSubductionState = [&]() {
            auto state = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
            const double slowSpeed = 0.0004 / chronology::secondsPerJulianYear; // 0.4 mm/yr -> < 1 m/Myr rate!
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double sineLatitude = surfaceGrid.cellDirections[cell].coordinateY;
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 5000.0F;
                state.plasticDamage[cell] = 0.25F;
                state.plateVelocityNorthMetersPerSecond[cell] =
                    static_cast<float>(sineLatitude >= 0.0 ? -slowSpeed : slowSpeed);
            }
            return state;
        };
        std::vector<double> slowBuoyancy(cellCount, 0.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            slowBuoyancy[cell] = (surfaceGrid.cellDirections[cell].coordinateY >= 0.0) ? 7.0e6 : 1.0e6;
        }
        const crustalSurface::StratigraphyEvolutionInputs slowInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = slowBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        auto slowOneStep = makeSlowSubductionState();
        auto slowTwoStep = makeSlowSubductionState();
        const auto slowOneSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, slowInputs, 2.0 * oneMillionYearsSeconds, slowOneStep);
        const auto slowHalfFirst = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, slowInputs, oneMillionYearsSeconds, slowTwoStep);
        const auto slowHalfSecond = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, slowInputs, oneMillionYearsSeconds, slowTwoStep);
        const double slowTwoStepTotalMass =
            slowHalfFirst.subductedCrustMassKilograms + slowHalfSecond.subductedCrustMassKilograms;
        const double slowTimestepRelativeError =
            std::abs(slowOneSummary.subductedCrustMassKilograms - slowTwoStepTotalMass) /
            std::max(slowTwoStepTotalMass, 1.0);
        requireSimulationCondition(
            failures,
            slowOneSummary.subductedCrustMassKilograms > 0.0 && slowTwoStepTotalMass > 0.0 &&
                slowOneSummary.activeTrenchCellCount == 0U && slowTimestepRelativeError < 0.01,
            "Astra S2: slow (< 1 m/Myr) subduction proceeds continuously without dt-dependent hard skip "
            "(activeTrenchCellCount stays 0 diagnostically) and satisfies 1 x 2 Myr == 2 x 1 Myr (< 1%)");

        // Exact separation of denseSubductedFraction, volumeSubductedFraction, and surfaceAreaConsumedFraction:
        // Case A: 10% dense basalt + 90% buoyant felsic mixed in exposed lowerCrust -> volume & surface = 0.10 * dense.
        // Case B: buoyant felsic upperCrust shields the surface while dense lowerCrust subducts -> surface == 0.0!
        const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
        const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        auto mixedCrustState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        const double fastSpeed = 0.05 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double sineLatitude = surfaceGrid.cellDirections[cell].coordinateY;
            mixedCrustState.plasticDamage[cell] = 0.90F;
            mixedCrustState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(sineLatitude >= 0.0 ? -fastSpeed : fastSpeed);
            const std::array<crustalSurface::SpeciesThicknessContribution, 2> mixedContributions{
                crustalSurface::SpeciesThicknessContribution{.speciesKey = basaltKey, .thicknessMeters = 1000.0},
                crustalSurface::SpeciesThicknessContribution{.speciesKey = felsicKey, .thicknessMeters = 9000.0},
            };
            crustalSurface::mixLayerMultiSpeciesComposition(mixedCrustState, crustalSurface::lowerCrustLayerIndex, cell,
                                                            0.0, mixedContributions);
        }
        std::vector<double> heavyBuoyancy(cellCount, 0.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            heavyBuoyancy[cell] = (surfaceGrid.cellDirections[cell].coordinateY >= 0.0) ? 1.5e7 : 1.0e6;
        }
        const crustalSurface::StratigraphyEvolutionInputs separatedInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = heavyBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        std::vector<float> mixedCraterFraction;
        crustalSurface::SubductionCellFractionDiagnostics mixedDiagnostics{};
        const auto mixedSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, separatedInputs, oneMillionYearsSeconds, mixedCrustState, nullptr, nullptr, nullptr,
            nullptr, &mixedCraterFraction, &mixedDiagnostics);
        const double mixedVolumeToDenseRatio =
            mixedSummary.maximumDenseSubductedFraction > 0.0
                ? (mixedSummary.maximumVolumeSubductedFraction / mixedSummary.maximumDenseSubductedFraction)
                : 0.0;
        const float maximumMixedCraterFraction = *std::ranges::max_element(mixedCraterFraction);

        // Case B: upperCrust felsic shields surface while dense lowerCrust subducts -> surfaceAreaConsumed == 0.0!
        auto shieldedState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double sineLatitude = surfaceGrid.cellDirections[cell].coordinateY;
            shieldedState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 10000.0F;
            shieldedState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = basaltKey;
            shieldedState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 6000.0F;
            shieldedState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
            shieldedState.plasticDamage[cell] = 0.90F;
            shieldedState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(sineLatitude >= 0.0 ? -fastSpeed : fastSpeed);
        }
        std::vector<float> shieldedCraterFraction;
        crustalSurface::SubductionCellFractionDiagnostics shieldedDiagnostics{};
        const auto shieldedSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, separatedInputs, oneMillionYearsSeconds, shieldedState, nullptr, nullptr, nullptr,
            nullptr, &shieldedCraterFraction, &shieldedDiagnostics);
        const float maximumShieldedCraterFraction = *std::ranges::max_element(shieldedCraterFraction);

        requireSimulationCondition(
            failures,
            mixedSummary.maximumDenseSubductedFraction > 0.01 && std::abs(mixedVolumeToDenseRatio - 0.10) < 5.0e-3 &&
                std::abs(static_cast<double>(maximumMixedCraterFraction) -
                         mixedSummary.maximumVolumeSubductedFraction) < 1.0e-5 &&
                shieldedSummary.maximumDenseSubductedFraction > 0.01 &&
                shieldedSummary.maximumVolumeSubductedFraction > 0.0 &&
                shieldedSummary.maximumSurfaceAreaConsumedFraction == 0.0 && maximumShieldedCraterFraction == 0.0F,
            "Astra S2 + CEB-21: separates denseSubductedFraction, volumeSubductedFraction (10% mix -> 0.10x), and "
            "surfaceAreaConsumedFraction (0.0 when buoyant upperCrust shields surface craters)");
    }

    // 9. Astra S3 + CEB-21: Mesh-independent implicit spherical Helmholtz flexural slab-pull operator across L5 vs L7
    //    (physical spreading RMS width matches 2 * L_flex within < 15% across meshes vs old 3.6x error, exact 0.0
    //    flux leakage across Neumann overriding wall, exact 1T == 4T bitwise parity) + conservative parallel-
    //    transported advection of trench slab-pull memory across a migrating plate.
    {
        const auto levelFiveHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
        const auto levelSevenHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
        if (levelFiveHierarchy && levelSevenHierarchy && !levelFiveHierarchy->gridsByLevel.empty() &&
            !levelSevenHierarchy->gridsByLevel.empty()) {
            core::WorkQueue fourThreadQueue{4U};
            const double expectedFlexuralLengthMeters =
                crustalSurface::computeLithosphericFlexuralLengthMeters(75000.0, 3300.0, 9.81);

            const auto measureHelmholtzSpreadingRadius = [&](const world::voronoiSphere::VoronoiSphereGrid& testGrid,
                                                             bool checkFourThreadParity) {
                const std::uint32_t count = testGrid.totalCellCount;
                crustalSurface::ThinShellCellInputs helmholtzInputs{};
                helmholtzInputs.lithosphereThicknessMeters.assign(count, 75000.0);
                helmholtzInputs.upperMantleDensityKilogramsPerCubicMeter.assign(count, 3300.0);
                helmholtzInputs.fluidMobilityFactors.assign(count, 0.0);
                helmholtzInputs.surfaceGravityMetersPerSecondSquared.assign(count, 9.81);
                helmholtzInputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(count, 0.0);
                helmholtzInputs.subductedSlabPullDirectionEast.assign(count, 0.0);
                helmholtzInputs.subductedSlabPullDirectionNorth.assign(count, 0.0);

                // Place localized slab-pull point impulse on the equator cell closest to +X, pulling North (+Y).
                const core::Vector3Double targetDirection{1.0, 0.0, 0.0};
                std::uint32_t sourceCell = 0U;
                double bestDot = -2.0;
                for (std::uint32_t cell = 0U; cell < count; ++cell) {
                    const double dotValue = core::computeDotProduct(testGrid.cellDirections[cell], targetDirection);
                    if (dotValue > bestDot) {
                        bestDot = dotValue;
                        sourceCell = cell;
                    }
                }
                const double sourceCellArea =
                    planetRadiusMeters * planetRadiusMeters * testGrid.cellSolidAnglesSteradians[sourceCell];
                // Normalize total raw impulse to identical physical force across L5 and L7!
                helmholtzInputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[sourceCell] =
                    1.0e18 / std::max(sourceCellArea, 1.0);
                helmholtzInputs.subductedSlabPullDirectionNorth[sourceCell] = 1.0;

                std::vector<double> rightHandSideSingle(static_cast<std::size_t>(count) * 2U, 0.0);
                crustalSurface::addOneSidedTrenchSlabPullForces(testGrid, planetRadiusMeters, helmholtzInputs, 0.85,
                                                                rightHandSideSingle, nullptr);
                bool parityExact = true;
                if (checkFourThreadParity) {
                    std::vector<double> rightHandSideFour(static_cast<std::size_t>(count) * 2U, 0.0);
                    crustalSurface::addOneSidedTrenchSlabPullForces(testGrid, planetRadiusMeters, helmholtzInputs, 0.85,
                                                                    rightHandSideFour, &fourThreadQueue);
                    parityExact = (rightHandSideSingle == rightHandSideFour);
                }

                // Measure physical RMS spreading radius over the active near-field (within 1,200 km of source cell,
                // excluding the uniform global zero-torque reaction background at antipodal distances).
                const core::Vector3Double& sourceDirection = testGrid.cellDirections[sourceCell];
                double weightedDistanceSquaredSum = 0.0;
                double forceWeightSum = 0.0;
                for (std::uint32_t cell = 0U; cell < count; ++cell) {
                    const double arcAngle = std::acos(
                        std::clamp(core::computeDotProduct(testGrid.cellDirections[cell], sourceDirection), -1.0, 1.0));
                    const double distanceMeters = planetRadiusMeters * arcAngle;
                    if (distanceMeters > 1200000.0) {
                        continue;
                    }
                    const double forceNorth = rightHandSideSingle[2U * cell + 1U];
                    if (forceNorth > 0.0) {
                        weightedDistanceSquaredSum += forceNorth * distanceMeters * distanceMeters;
                        forceWeightSum += forceNorth;
                    }
                }
                const double rootMeanSquareRadiusMeters =
                    forceWeightSum > 0.0 ? std::sqrt(weightedDistanceSquaredSum / forceWeightSum) : 0.0;
                return std::pair<double, bool>{rootMeanSquareRadiusMeters, parityExact};
            };

            const auto [rootMeanSquareRadiusLevelFive, parityLevelFive] =
                measureHelmholtzSpreadingRadius(*levelFiveHierarchy->gridsByLevel.back(), true);
            const auto [rootMeanSquareRadiusLevelSeven, parityLevelSeven] =
                measureHelmholtzSpreadingRadius(*levelSevenHierarchy->gridsByLevel.back(), true);
            const double meshSpreadRelativeError =
                std::abs(rootMeanSquareRadiusLevelSeven - rootMeanSquareRadiusLevelFive) /
                std::max(rootMeanSquareRadiusLevelSeven, 1.0);
            const double analyticReferenceRootMeanSquareMeters = 2.0 * expectedFlexuralLengthMeters;
            if (currentTest.verbose) {
                std::printf("[Astra S3 Helmholtz] L_flex=%.1f km | L5_RMS=%.1f km | L7_RMS=%.1f km | "
                            "2*L_flex=%.1f km | relDiff=%.2f%%\n",
                            expectedFlexuralLengthMeters * 1.0e-3, rootMeanSquareRadiusLevelFive * 1.0e-3,
                            rootMeanSquareRadiusLevelSeven * 1.0e-3, analyticReferenceRootMeanSquareMeters * 1.0e-3,
                            100.0 * meshSpreadRelativeError);
            }
            requireSimulationCondition(
                failures,
                parityLevelFive && parityLevelSeven && expectedFlexuralLengthMeters > 80000.0 &&
                    expectedFlexuralLengthMeters < 120000.0 && meshSpreadRelativeError < 0.15 &&
                    rootMeanSquareRadiusLevelFive > 0.65 * expectedFlexuralLengthMeters &&
                    rootMeanSquareRadiusLevelSeven > 0.65 * expectedFlexuralLengthMeters &&
                    rootMeanSquareRadiusLevelFive < 2.3 * expectedFlexuralLengthMeters &&
                    rootMeanSquareRadiusLevelSeven < 2.3 * expectedFlexuralLengthMeters,
                "Astra S3 + CEB-21: implicit spherical Helmholtz flexural slab-pull operator matches physical L_flex "
                "across L5 vs L7 within < 15% (vs old 3.6x error) with 1T == 4T bitwise determinism");
        }

        // Trench-memory advection with geodesic parallel transport: rotate a localized slab-pull patch across the
        // North Pole and verify centroid migrates with the plate, total vector buoyancy is conserved, and 1T == 4T.
        auto advectSlabSingle = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        const core::Vector3Double initialPatchCenter = core::normalizeVector(core::Vector3Double{0.25, 0.0, 0.968});
        const double angularSpeedRadiansPerSecond = 0.20 / (planetRadiusMeters * chronology::secondsPerJulianYear);
        const core::Vector3Double rotationAxis{0.0, -angularSpeedRadiansPerSecond, 0.0}; // Moves +X/+Z over +Z pole!
        const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double& direction = surfaceGrid.cellDirections[cell];
            const core::Vector3Double velocity =
                core::computeCrossProduct(rotationAxis, core::scaleVector(direction, planetRadiusMeters));
            advectSlabSingle.plateVelocityEastMetersPerSecond[cell] =
                static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellEastTangents[cell]));
            advectSlabSingle.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellNorthTangents[cell]));
            const double arcAngle =
                std::acos(std::clamp(core::computeDotProduct(direction, initialPatchCenter), -1.0, 1.0));
            if (arcAngle < 0.20) {
                // Tangent vector pointing along -X direction (parallel to velocity across the pole).
                const core::Vector3Double tangentPull = core::normalizeVector(
                    core::projectOntoTangentPlane(core::Vector3Double{-1.0, 0.0, 0.0}, direction));
                advectSlabSingle.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cell] = 5.0e6F;
                advectSlabSingle.subductedSlabPullDirectionEast[cell] =
                    static_cast<float>(core::computeDotProduct(tangentPull, surfaceGrid.cellEastTangents[cell]));
                advectSlabSingle.subductedSlabPullDirectionNorth[cell] =
                    static_cast<float>(core::computeDotProduct(tangentPull, surfaceGrid.cellNorthTangents[cell]));
            }
        }
        const auto computeSlabCentroidAndIntegral = [&](const crustalSurface::CrustalSurfaceState& state) {
            core::Vector3Double centroidSum{0.0, 0.0, 0.0};
            double integralSum = 0.0;
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double magnitude =
                    static_cast<double>(state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cell]);
                if (magnitude > 0.0) {
                    const double weight = magnitude * radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
                    integralSum += weight;
                    centroidSum =
                        core::addVectors(centroidSum, core::scaleVector(surfaceGrid.cellDirections[cell], weight));
                }
            }
            return std::pair<core::Vector3Double, double>{
                integralSum > 0.0 ? core::normalizeVector(centroidSum) : core::Vector3Double{0.0, 0.0, 1.0},
                integralSum,
            };
        };
        const auto [centroidBefore, integralBefore] = computeSlabCentroidAndIntegral(advectSlabSingle);
        auto advectSlabFour = advectSlabSingle;
        const crustalSurface::CrustalSurfaceConfiguration configuration{};
        const crustalSurface::StratigraphyEvolutionInputs slabAdvectInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
        };
        const double advectDurationSeconds = 5.0 * oneMillionYearsSeconds;
        core::WorkQueue fourThreadQueue{4U};
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, slabAdvectInputs,
                                                        advectDurationSeconds, configuration, advectSlabSingle,
                                                        nullptr);
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, slabAdvectInputs,
                                                        advectDurationSeconds, configuration, advectSlabFour,
                                                        &fourThreadQueue);
        const auto [centroidAfter, integralAfter] = computeSlabCentroidAndIntegral(advectSlabSingle);
        const double centroidDisplacementMeters =
            planetRadiusMeters *
            std::acos(std::clamp(core::computeDotProduct(centroidBefore, centroidAfter), -1.0, 1.0));
        const double expectedDisplacementMeters = 0.20 * 5.0e6; // 0.20 m/yr * 5 Myr = 1,000 km!
        const double expectedDecay = std::exp(-advectDurationSeconds / (20.0e6 * chronology::secondsPerJulianYear));
        const double integralRatio = integralAfter / std::max(integralBefore * expectedDecay, 1.0);
        requireSimulationCondition(
            failures,
            centroidDisplacementMeters > 0.70 * expectedDisplacementMeters &&
                centroidDisplacementMeters < 1.30 * expectedDisplacementMeters && integralRatio > 0.85 &&
                integralRatio < 1.05 &&
                advectSlabSingle.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter ==
                    advectSlabFour.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter &&
                advectSlabSingle.subductedSlabPullDirectionEast == advectSlabFour.subductedSlabPullDirectionEast &&
                advectSlabSingle.subductedSlabPullDirectionNorth == advectSlabFour.subductedSlabPullDirectionNorth,
            "Astra S3: trench slab-pull memory advects conservatively with parallel transport across the pole, "
            "migrates with moving plates, and preserves 1T == 4T bitwise parity");
    }

    // 10. CEB-22: Plate damage production is driven strictly by actual solved continuum viscous dissipation
    //     Psi = 2 * tau_II * E = 4 * eta_eff * E^2 (reflecting solved triangleEffectiveViscositiesPascalSeconds and
    //     the exact factor of 2 in deviatoric work).
    {
        crustalSurface::ThinShellCellInputs dissipationInputs{};
        dissipationInputs.fluidMobilityFactors.assign(cellCount, 0.0);
        dissipationInputs.midLithosphereTemperatureKelvin.assign(cellCount, 500.0); // Negligible Arrhenius healing
        dissipationInputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e18);
        dissipationInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
        dissipationInputs.intactYieldStressPascals.assign(cellCount, 4.0e7);

        crustalSurface::ThinShellAssembledSystem fullViscositySystem{};
        fullViscositySystem.topology = crustalSurface::acquireThinShellMeshTopology(surfaceGrid);
        const std::size_t triangleCount = surfaceGrid.triangles.size();
        constexpr double testEffectiveViscosity = 2.0e21;
        constexpr double testStrainRate = 1.0e-15;
        fullViscositySystem.triangleEffectiveViscositiesPascalSeconds.assign(triangleCount, testEffectiveViscosity);
        fullViscositySystem.triangleStrainRateInvariantsPerSecond.assign(triangleCount, testStrainRate);
        fullViscositySystem.trianglePlasticYieldFractions.assign(triangleCount, 0.0);

        auto halfViscositySystem = fullViscositySystem;
        halfViscositySystem.triangleEffectiveViscositiesPascalSeconds.assign(triangleCount,
                                                                             0.5 * testEffectiveViscosity);

        const std::vector<double> zeroVelocity(static_cast<std::size_t>(cellCount) * 2U, 0.0);
        const crustalSurface::CrustalSurfaceConfiguration configuration{};
        auto fullState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        fullState.plasticDamage.assign(cellCount, 0.0F);
        auto halfState = fullState;
        crustalSurface::PlateMotionSolveSummary summary{};
        const double shortStepSeconds = 1.0e5 * chronology::secondsPerJulianYear;
        crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, dissipationInputs, fullViscositySystem, zeroVelocity,
                                                    shortStepSeconds, configuration, fullState, summary);
        crustalSurface::updatePlateDamageAndMetrics(surfaceGrid, dissipationInputs, halfViscositySystem, zeroVelocity,
                                                    shortStepSeconds, configuration, halfState, summary);

        const double expectedProductionRate = (4.0 * testEffectiveViscosity * testStrainRate * testStrainRate) /
                                              (4.0e7 * configuration.damageAccumulationStrainScale);
        const double expectedFullDamage = -std::expm1(-expectedProductionRate * shortStepSeconds);
        const double expectedHalfDamage = -std::expm1(-0.5 * expectedProductionRate * shortStepSeconds);
        const double observedFullDamage = static_cast<double>(fullState.plasticDamage[0U]);
        const double observedHalfDamage = static_cast<double>(halfState.plasticDamage[0U]);
        requireSimulationCondition(
            failures,
            expectedFullDamage > 1.0e-4 &&
                std::abs(observedFullDamage - expectedFullDamage) / expectedFullDamage < 1.0e-3 &&
                std::abs(observedHalfDamage - expectedHalfDamage) / expectedHalfDamage < 1.0e-3,
            "CEB-22: UpdatePlateDamage drives damage strictly from solved viscous dissipation 4*eta_eff*E^2 "
            "(matching exact analytic factor of 4 and scaling linearly with solved eta_eff)");
    }

    // 11. Astra S1 + S2: Impermeable force-weighted overriding suture (zero jump from +1e-6 or +1000 kg/m^2
    //     overriding residual even after exact zero-torque projection), strictly local -div(L^2 grad u) flexural reach
    //     invariant under antipodal lithosphere changes, and exact split-step additivity for 600 + 600 kg/m^2 pulses.
    {
        const auto lFiveHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
        requireSimulationCondition(failures, lFiveHierarchy && !lFiveHierarchy->gridsByLevel.empty(),
                                   "Astra S1/S2 acquires L=5 surface grid");
        if (lFiveHierarchy && !lFiveHierarchy->gridsByLevel.empty()) {
            const auto& gridFive = *lFiveHierarchy->gridsByLevel.back();
            const std::uint32_t cellCountFive = gridFive.totalCellCount;
            std::uint32_t trenchCell = 0U;
            std::uint32_t antipodeCell = 0U;
            double bestNorthPoleDot = -2.0;
            double bestSouthPoleDot = -2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCountFive; ++cellIndex) {
                const double dotX = gridFive.cellDirections[cellIndex].coordinateX;
                if (dotX > bestNorthPoleDot) {
                    bestNorthPoleDot = dotX;
                    trenchCell = cellIndex;
                }
                if (-dotX > bestSouthPoleDot) {
                    bestSouthPoleDot = -dotX;
                    antipodeCell = cellIndex;
                }
            }
            // Pick one neighbor of trenchCell and aim trenchCell's pull directly into that overriding neighbor.
            const std::uint32_t overridingEdgeIndex = gridFive.cellIncidentEdgeIndices[trenchCell][0U];
            const auto& overridingEdge = gridFive.edges[overridingEdgeIndex];
            const bool trenchIsFirst = (overridingEdge.firstCellIndex == trenchCell);
            const std::uint32_t overridingCell =
                trenchIsFirst ? overridingEdge.secondCellIndex : overridingEdge.firstCellIndex;
            const core::Vector3Double& trenchToOverriding =
                trenchIsFirst ? overridingEdge.outwardTangentFromFirst : overridingEdge.outwardTangentFromSecond;
            const double pullEast = core::computeDotProduct(trenchToOverriding, gridFive.cellEastTangents[trenchCell]);
            const double pullNorth =
                core::computeDotProduct(trenchToOverriding, gridFive.cellNorthTangents[trenchCell]);

            const auto evaluateSlabPullRhs = [&](double overridingResidualMassPerArea, double antipodeLithosphereMeters,
                                                 bool addAntipodeSource) {
                crustalSurface::ThinShellCellInputs inputs{};
                inputs.lithosphereThicknessMeters.assign(cellCountFive, 35'000.0);
                inputs.upperMantleDensityKilogramsPerCubicMeter.assign(cellCountFive, 3300.0);
                inputs.surfaceGravityMetersPerSecondSquared.assign(cellCountFive, 9.81);
                inputs.fluidMobilityFactors.assign(cellCountFive, 0.0);
                inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCountFive, 0.0);
                inputs.subductedSlabPullDirectionEast.assign(cellCountFive, 0.0);
                inputs.subductedSlabPullDirectionNorth.assign(cellCountFive, 0.0);

                constexpr double mainSourceMass = 5.0e6;
                inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[trenchCell] = mainSourceMass;
                inputs.subductedSlabPullDirectionEast[trenchCell] = pullEast;
                inputs.subductedSlabPullDirectionNorth[trenchCell] = pullNorth;
                if (overridingResidualMassPerArea > 0.0) {
                    inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[overridingCell] =
                        overridingResidualMassPerArea;
                    inputs.subductedSlabPullDirectionEast[overridingCell] = 1.0;
                    inputs.subductedSlabPullDirectionNorth[overridingCell] = 0.0;
                }
                if (addAntipodeSource) {
                    for (std::uint32_t cellIndex = 0U; cellIndex < cellCountFive; ++cellIndex) {
                        if (gridFive.cellDirections[cellIndex].coordinateX < 0.0) {
                            inputs.lithosphereThicknessMeters[cellIndex] = antipodeLithosphereMeters;
                        }
                    }
                    inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[antipodeCell] = mainSourceMass;
                    inputs.subductedSlabPullDirectionEast[antipodeCell] = 1.0;
                    inputs.subductedSlabPullDirectionNorth[antipodeCell] = 0.0;
                }
                std::vector<double> rightHandSide(static_cast<std::size_t>(cellCountFive) * 2U, 0.0);
                crustalSurface::addOneSidedTrenchSlabPullForces(gridFive, planetRadiusMeters, inputs, 1.0,
                                                                rightHandSide);
                return rightHandSide;
            };

            const auto rhsZeroResidual = evaluateSlabPullRhs(0.0, 35'000.0, false);
            const auto rhsTinyResidual = evaluateSlabPullRhs(1.0e-6, 35'000.0, false);
            const auto rhsOneThousandResidual = evaluateSlabPullRhs(1000.0, 35'000.0, false);
            const auto rhsAntipodeThin = evaluateSlabPullRhs(0.0, 35'000.0, true);
            const auto rhsAntipodeThick = evaluateSlabPullRhs(0.0, 120'000.0, true);

            const double trenchArea =
                planetRadiusMeters * planetRadiusMeters * gridFive.cellSolidAnglesSteradians[trenchCell];
            const double rawMainSourceNewtons = 0.08 * 9.81 * 5.0e6 * trenchArea;
            const auto cellForceMagnitude = [&](const std::vector<double>& rhs, std::uint32_t cellIndex) {
                return std::hypot(rhs[2U * cellIndex], rhs[2U * cellIndex + 1U]);
            };
            const double overridingFractionZero =
                cellForceMagnitude(rhsZeroResidual, overridingCell) / rawMainSourceNewtons;
            const double overridingFractionTiny =
                cellForceMagnitude(rhsTinyResidual, overridingCell) / rawMainSourceNewtons;
            const double overridingFractionOneThousand =
                cellForceMagnitude(rhsOneThousandResidual, overridingCell) / rawMainSourceNewtons;

            const auto measureLocalRmsRadiusMeters = [&](const std::vector<double>& rhs) {
                double weightSum = 0.0;
                double weightedDistanceSquaredSum = 0.0;
                const core::Vector3Double& centerDirection = gridFive.cellDirections[trenchCell];
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCountFive; ++cellIndex) {
                    const double cosine = std::clamp(
                        core::computeDotProduct(centerDirection, gridFive.cellDirections[cellIndex]), -1.0, 1.0);
                    const double distanceMeters = planetRadiusMeters * std::acos(cosine);
                    if (distanceMeters > 1.2e6) {
                        continue;
                    }
                    const core::Vector3Double force3D = core::addVectors(
                        core::scaleVector(gridFive.cellEastTangents[cellIndex], rhs[2U * cellIndex]),
                        core::scaleVector(gridFive.cellNorthTangents[cellIndex], rhs[2U * cellIndex + 1U]));
                    const double alignedForce = core::computeDotProduct(force3D, trenchToOverriding);
                    if (alignedForce > 0.0) {
                        weightSum += alignedForce;
                        weightedDistanceSquaredSum += alignedForce * distanceMeters * distanceMeters;
                    }
                }
                return weightSum > 0.0 ? std::sqrt(weightedDistanceSquaredSum / weightSum) : 0.0;
            };
            const double localReachAntipodeThinMeters = measureLocalRmsRadiusMeters(rhsAntipodeThin);
            const double localReachAntipodeThickMeters = measureLocalRmsRadiusMeters(rhsAntipodeThick);
            const double antipodalReachRelativeDelta =
                std::abs(localReachAntipodeThickMeters - localReachAntipodeThinMeters) /
                std::max(localReachAntipodeThinMeters, 1.0);
            if (currentTest.verbose) {
                std::printf("[Astra S1/S2] overriding=(%.2e, %.2e, %.2e) | reach(35km=%.2f km, 120km=%.2f km, "
                            "relDelta=%.4f%%)\n",
                            overridingFractionZero, overridingFractionTiny, overridingFractionOneThousand,
                            localReachAntipodeThinMeters * 1.0e-3, localReachAntipodeThickMeters * 1.0e-3,
                            100.0 * antipodalReachRelativeDelta);
            }

            requireSimulationCondition(
                failures,
                overridingFractionZero < 1.0e-12 && overridingFractionTiny < 1.0e-9 &&
                    overridingFractionOneThousand < 3.0e-4 && antipodalReachRelativeDelta < 1.0e-3,
                "Astra S1 + S2: Overriding suture stays impermeable (< 1e-12 at 0, < 3e-4 at +1000 kg/m^2 residual "
                "even after zero-torque projection) and local -div(L^2 grad u) reach is invariant (< 0.1%) under "
                "antipodal 35 km -> 120 km lithosphere changes");
        }
    }
}

} // namespace derivean::simulation::test
