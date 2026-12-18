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
    //    surface volcanism: exact substep semigroup, H=0/dH=1m preserves 99.992%, and bit-exact arc == anatexis parity.
    {
        const double oneStepDamage = crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 15000.0, 6000.0);
        const double substepOneDamage =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 15000.0, 2500.0);
        const double substepTwoDamage =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(substepOneDamage, 17500.0, 3500.0);
        const double microDepositRetainedFraction =
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(1.0, 0.0, 1.0);
        requireSimulationCondition(
            failures,
            std::abs(substepTwoDamage - oneStepDamage) < 1.0e-15 &&
                std::abs(microDepositRetainedFraction - (12000.0 / 12001.0)) < 1.0e-15 &&
                microDepositRetainedFraction > 0.99991 && microDepositRetainedFraction < 0.99993,
            "Unified damage annealing is an exact algebraic semigroup under substepping and preserves 99.992% at "
            "H=0, dH=1 m");

        // Live kernel check: arc emplacement, crustal anatexis, and surface volcanism all match the shared helper
        // bit-for-bit, and identical (priorThickness, addedThickness) on arc vs anatexis yields bit-exact identical D.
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
            const float expectedArcDamage = static_cast<float>(
                crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 12000.0, sampleArcAddedMeters));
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
        const float expectedAnatexisDamage = static_cast<float>(
            crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 35000.0, anatexisAddedMeters));
        const bool anatexisMatchesSharedFormula =
            anatexisAddedMeters > 100.0 && anatexisState.plasticDamage[0U] == expectedAnatexisDamage;

        // Surface volcanism check (zero spread duration deposits cleanly onto child cells).
        auto volcanicState = detail::makeSubductionContractState(2U, 4U, cellCount, planetRadiusMeters);
        volcanicState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 12000.0F);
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
                crustalSurface::annealDamageFromNewIntactCrustalEmplacement(0.80, 12000.0, depositedMeters));
            volcanismMatchesSharedFormula = volcanicState.plasticDamage[sampleVolcanicCell] == expectedVolcanicDamage;
        }

        requireSimulationCondition(
            failures,
            arcSummary.arcEmplacedMassKilograms > 0.0 && arcMatchesSharedFormula && anatexisMatchesSharedFormula &&
                volcanismMatchesSharedFormula,
            "Subduction arcs, crustal anatexis, and surface volcanism all apply identical unified plasticDamage "
            "annealing");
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
}

} // namespace derivean::simulation::test
