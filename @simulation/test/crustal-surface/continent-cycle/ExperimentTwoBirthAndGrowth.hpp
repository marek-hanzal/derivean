// Cohesive Experiment 2 (Astra Chapter 9) birth-and-growth verification (~315 lines): pairs dry 0 wt% vs hydrated
// 2.0 wt% P-T basalt anatexis columns and hydrous subduction flux melting + 3D K-2 waterComponent recycling onto a
// moving proto-continent arc belt with < 1e-13 closed mass accounting.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/FluxCorrectedAdvectionContractTests.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/CrustalHydrationHelpers.hpp"
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::continentCycle {

inline void runExperimentTwoBirthAndGrowthDryVsHydrated(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);

    // 2A. Paired P-T columns: 0 wt% dry vs 2.0 wt% H2O hydrated 32 km metabasalt at Moho P = 0.93 GPa, T = 1245 K.
    const double katzDepressionTwoPercentKelvin = thermodynamics::evaluateBulkRockHydrousSolidusDepressionKelvin(2.0);
    double dryAnatexisFelsicMass = 0.0;
    double hydratedAnatexisFelsicMass = 0.0;
    double anatexisWaterRelativeError = 1.0;
    double anatexisSilicateRelativeError = 1.0;
    {
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
        requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                                   "Experiment 2A acquires L=2 -> L=4 hierarchy");
        if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
        const std::uint32_t cellCount = surfaceGrid.totalCellCount;

        auto dryState = makeControlledSurfaceState(surfaceGrid, 2U, defaultPlanetRadiusMeters);
        dryState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 32000.0F);
        dryState.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
        auto hydratedState = dryState;
        const auto seeded =
            crustalSurface::seedHydratedOceanicCrustBoundWater(surfaceGrid, lookup, 2.0, hydratedState, 0.0, false);

        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> lithosphere(cellCount, 42000.0);
        const std::vector<double> asthenosphere(cellCount, 1.0e20);
        const std::vector<double> mantleTemperature(cellCount, 1550.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };

        const double initialSilicateMass =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, hydratedState, basaltKey);
        static_cast<void>(crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, inputs, 5.0 * oneMillionYearsSeconds, dryState, nullptr, mapping.get()));
        const auto hydratedSummary = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, inputs, 5.0 * oneMillionYearsSeconds, hydratedState, nullptr, mapping.get());

        dryAnatexisFelsicMass = computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, dryState, felsicKey);
        hydratedAnatexisFelsicMass =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, hydratedState, felsicKey);
        const double finalSilicateMass =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, hydratedState, basaltKey) +
            hydratedAnatexisFelsicMass +
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, hydratedState, eclogiteKey) +
            hydratedSummary.delaminatedCrustMassKilograms + hydratedSummary.thermallyAblatedCrustMassKilograms;
        anatexisSilicateRelativeError =
            std::abs(finalSilicateMass - initialSilicateMass) / std::max(initialSilicateMass, 1.0);
        const double finalAccountedWaterMass = computeTotalBoundWaterMassKilograms(surfaceGrid, hydratedState) +
                                               hydratedState.totalDegassedWaterMassKilograms +
                                               hydratedState.totalMantleRecycledWaterMassKilograms;
        anatexisWaterRelativeError = std::abs(finalAccountedWaterMass - seeded.totalSeededWaterMassKilograms) /
                                     std::max(seeded.totalSeededWaterMassKilograms, 1.0);
    }

    // 2B. Subduction dehydration + hydrous arc flux melting + 3D K-2 waterComponent return + moving proto-continent.
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 2U;
    planetConfiguration.radialLayerCount = 8U;
    auto initialized = planetInitialization::initializePlanet(planetConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Experiment 2B planet initializes");
    if (!initialized) {
        return;
    }
    const std::uint32_t mantleLevel = initialized->matter->fields->grid->subdivisionLevel;
    const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadius = initialized->surfaceRadiusMeters;

    const auto runSubductionArcSeries = [&](bool hydrated, double& totalArcFelsicMassOut,
                                            double& operatorWaterRelativeErrorOut,
                                            double& threeDimensionalFamilyErrorOut, double& upperMantleWaterMassOut,
                                            double& initialPeakFelsicOut, double& finalPeakFelsicOut) {
        world::MaterialFields fields = *initialized->matter->fields;
        std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
        auto surfaceState = makeControlledSurfaceState(surfaceGrid, mantleLevel, planetRadius);
        const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            surfaceState.plasticDamage[cellIndex] = 0.85F;
            surfaceState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 12000.0F;
            if (direction.coordinateY >= 0.0) {
                thermalBuoyancy[cellIndex] = 7.0e6;
                surfaceState.plateVelocityNorthMetersPerSecond[cellIndex] = static_cast<float>(-convergenceSpeed);
            } else {
                thermalBuoyancy[cellIndex] = 0.8e6;
                surfaceState.plateVelocityNorthMetersPerSecond[cellIndex] = static_cast<float>(convergenceSpeed);
                if (direction.coordinateY > -0.22 && direction.coordinateY < -0.02) {
                    surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 10000.0F;
                }
            }
        }
        initialPeakFelsicOut = static_cast<double>(
            *std::ranges::max_element(surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]));
        if (hydrated) {
            static_cast<void>(
                crustalSurface::seedHydratedOceanicCrustBoundWater(surfaceGrid, lookup, 2.0, surfaceState, 0.0, false));
            auto synchronized = crustalSurface::synchronizeSurfaceBoundWaterToThreeDimensionalShell(
                surfaceGrid, *mapping, surfaceState, laws, fields, states);
            requireSimulationCondition(failures, synchronized.has_value() && *synchronized > 0.0,
                                       "Experiment 2B synchronizes surface bound water into 3D K-1 shell");
            const auto fieldsAfterFirstSync = fields;
            const auto statesAfterFirstSync = states;
            auto synchronizedSecond = crustalSurface::synchronizeSurfaceBoundWaterToThreeDimensionalShell(
                surfaceGrid, *mapping, surfaceState, laws, fields, states);
            requireSimulationCondition(
                failures,
                synchronizedSecond.has_value() && *synchronizedSecond == 0.0 &&
                    fields.components == fieldsAfterFirstSync.components &&
                    fields.internalEnergyJoules == fieldsAfterFirstSync.internalEnergyJoules &&
                    states.size() == statesAfterFirstSync.size(),
                "P2-4: synchronizeSurfaceBoundWaterToThreeDimensionalShell is idempotent on repeat call");
        }

        const auto sumFamilyMass = [&](std::uint32_t chemicalFamilyIdentifier) noexcept {
            world::CompensatedSum sum{};
            for (const auto& entry : fields.components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
                if (equation != nullptr && equation->conservedChemicalFamily == chemicalFamilyIdentifier) {
                    world::accumulate(sum, entry.kilograms);
                }
            }
            return world::combined(sum);
        };
        const double beforeSilicateMass = sumFamilyMass(thermodynamics::silicateChemicalFamily);
        const double beforeHydrousMass = sumFamilyMass(thermodynamics::hydrousChemicalFamily);

        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> lithosphere(cellCount, 85000.0);
        const std::vector<double> asthenosphere(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1600.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const std::vector<double> zeroMobility(cellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };

        const core::Vector3Double driftAngularVelocity{0.0, (0.02 / chronology::secondsPerJulianYear) / planetRadius,
                                                       0.0};
        double driftDivergence = 0.0;
        const std::vector<double> driftEdgeSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
            surfaceGrid, planetRadius, driftAngularVelocity, driftDivergence);
        const auto driftStencil = crustalSurface::buildPrecomputedAdvectionStencil(
            surfaceGrid, planetRadius, driftEdgeSpeeds, 2.0 * oneMillionYearsSeconds, nullptr);
        crustalSurface::LayerAdvectionScratch driftScratch{};

        const double initialFelsicMass =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, surfaceState, felsicKey);
        operatorWaterRelativeErrorOut = 0.0;

        for (std::uint32_t step = 0U; step < 6U; ++step) {
            const auto subductionSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
                surfaceGrid, lookup, inputs, 2.0 * oneMillionYearsSeconds, surfaceState, nullptr, nullptr, nullptr,
                mapping.get());
            if (hydrated && subductionSummary.subductedBoundWaterMassKilograms > 0.0) {
                const double accountedStepWater = subductionSummary.arcRetainedWaterMassKilograms +
                                                  subductionSummary.degassedWaterMassKilograms +
                                                  subductionSummary.mantleRecycledWaterMassKilograms;
                const double stepWaterError =
                    std::abs(accountedStepWater - subductionSummary.subductedBoundWaterMassKilograms) /
                    subductionSummary.subductedBoundWaterMassKilograms;
                world::CompensatedSum columnWaterSum{};
                for (const auto& entry : subductionSummary.columnSubductionRecycledMasses) {
                    if (entry.speciesKey == static_cast<std::uint8_t>(thermodynamics::waterComponent)) {
                        world::accumulate(columnWaterSum, entry.massKilograms);
                    }
                }
                const double columnWaterError =
                    std::abs(world::combined(columnWaterSum) - subductionSummary.mantleRecycledWaterMassKilograms) /
                    std::max(subductionSummary.mantleRecycledWaterMassKilograms, 1.0);
                operatorWaterRelativeErrorOut =
                    std::max({operatorWaterRelativeErrorOut, stepWaterError, columnWaterError});
            }
            const auto feedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
                fields, laws, {}, {}, {}, {}, subductionSummary.columnSubductionRecycledMasses);
            requireSimulationCondition(failures, feedback.has_value(),
                                       "Experiment 2B 3D mantle subduction feedback succeeds");
            static_cast<void>(crustalSurface::advectLayerFluxCorrectedTransport(
                driftStencil, lookup, cellCount, surfaceGrid.edges.size(), crustalSurface::upperCrustLayerIndex,
                surfaceState, driftScratch, nullptr));
        }

        totalArcFelsicMassOut =
            computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, surfaceState, felsicKey) - initialFelsicMass;
        finalPeakFelsicOut = static_cast<double>(
            *std::ranges::max_element(surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]));
        const double afterSilicateMass = sumFamilyMass(thermodynamics::silicateChemicalFamily);
        const double afterHydrousMass = sumFamilyMass(thermodynamics::hydrousChemicalFamily);
        const double silicateError =
            std::abs(afterSilicateMass - beforeSilicateMass) / std::max(beforeSilicateMass, 1.0);
        const double hydrousError = beforeHydrousMass > 0.0
                                        ? (std::abs(afterHydrousMass - beforeHydrousMass) / beforeHydrousMass)
                                        : afterHydrousMass;
        threeDimensionalFamilyErrorOut = std::max(silicateError, hydrousError);

        world::CompensatedSum upperMantleWaterSum{};
        const std::uint32_t upperMantleLayer = fields.radialLayerCount - 2U;
        for (std::uint32_t columnIndex = 0U; columnIndex < fields.grid->totalCellCount; ++columnIndex) {
            const std::uint32_t mantleCell =
                world::columnCellIndex(columnIndex, upperMantleLayer, fields.radialLayerCount);
            for (const auto& entry : world::componentsAt(fields, mantleCell)) {
                if (entry.component == thermodynamics::waterComponent) {
                    world::accumulate(upperMantleWaterSum, entry.kilograms);
                }
            }
        }
        upperMantleWaterMassOut = world::combined(upperMantleWaterSum);
    };

    double dryArcFelsicMass = 0.0;
    double dryOperatorWaterError = 0.0;
    double dryFamilyError = 0.0;
    double dryUpperMantleWater = 0.0;
    double dryInitialPeak = 0.0;
    double dryFinalPeak = 0.0;
    runSubductionArcSeries(false, dryArcFelsicMass, dryOperatorWaterError, dryFamilyError, dryUpperMantleWater,
                           dryInitialPeak, dryFinalPeak);

    double hydratedArcFelsicMass = 0.0;
    double hydratedOperatorWaterError = 0.0;
    double hydratedFamilyError = 0.0;
    double hydratedUpperMantleWater = 0.0;
    double hydratedInitialPeak = 0.0;
    double hydratedFinalPeak = 0.0;
    runSubductionArcSeries(true, hydratedArcFelsicMass, hydratedOperatorWaterError, hydratedFamilyError,
                           hydratedUpperMantleWater, hydratedInitialPeak, hydratedFinalPeak);

    if (currentTest.verbose) {
        std::printf("[Exp 2 Birth & Growth] KatzDeltaT(2wt%%)=%.1f K | anatexisFelsic(dry=%.3e vs wet=%.3e kg, "
                    "waterErr=%.2e, silErr=%.2e) | arcFelsic(dry=%.3e vs wet=%.3e kg, ratio=%.2fx) | "
                    "K-2_H2O=%.3e kg | opWaterErr=%.2e 3D_familyErr=%.2e | movingArcPeak=%.0f->%.0f m\n",
                    katzDepressionTwoPercentKelvin, dryAnatexisFelsicMass, hydratedAnatexisFelsicMass,
                    anatexisWaterRelativeError, anatexisSilicateRelativeError, dryArcFelsicMass, hydratedArcFelsicMass,
                    hydratedArcFelsicMass / std::max(dryArcFelsicMass, 1.0), hydratedUpperMantleWater,
                    hydratedOperatorWaterError, hydratedFamilyError, hydratedInitialPeak, hydratedFinalPeak);
    }

    requireSimulationCondition(
        failures,
        katzDepressionTwoPercentKelvin > 200.0 && katzDepressionTwoPercentKelvin < 350.0 &&
            dryAnatexisFelsicMass == 0.0 && hydratedAnatexisFelsicMass > 0.0 && anatexisWaterRelativeError < 1.0e-13 &&
            anatexisSilicateRelativeError < 1.0e-5 && dryArcFelsicMass > 0.0 &&
            hydratedArcFelsicMass > 1.15 * dryArcFelsicMass && hydratedOperatorWaterError < 1.0e-13 &&
            hydratedFamilyError < 1.0e-13 && dryFamilyError < 1.0e-13 && hydratedUpperMantleWater > 0.0 &&
            dryUpperMantleWater == 0.0 && hydratedFinalPeak > hydratedInitialPeak + 150.0 &&
            hydratedFinalPeak > dryFinalPeak,
        "Experiment 2: Katz (2003) 2 wt% solidus depression (~288 K) drives strictly higher anatectic and subduction "
        "arc felsic yield, < 1e-13 H2O & 3D family conservation, 3D K-2 waterComponent recycling, and moving-belt "
        "proto-continent growth");
}

} // namespace derivean::simulation::test::continentCycle
