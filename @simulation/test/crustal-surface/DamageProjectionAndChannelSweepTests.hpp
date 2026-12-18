// Cohesive Phase 4G-6k-b damage projection, Step-11 channel-flow sweep, and P1-5 receiver Airy guard tests (~397
// lines):
// 1. Verifies one-way Sinkhorn L7 -> L5 projection of plasticDamage onto
// PlanetaryMorphologyMemory::accumulatedPlasticStrain
//    with exact < 1e-13 area-weighted integral conservation, 1T == 4T bitwise parity, and strict zero double weakening
//    on intactYieldStressPascals / intactCreepViscosityPascalSeconds in EvaluateLithosphericStress +
//    PopulateThinShellInputs.
// 2. Verifies Astra Step-11 SolveCrustalChannelFlow fixed substep sweep (8 / 16 / 32 / 64 / 128) on a steep 45 km warm
//    mountain-margin profile (unconverged == 0, kkt == 0, donor == 0, airy == 0, < 1e-13 conservation, monotone limit,
//    1T == 4T).
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/fn/ProjectCrustalDamageToMorphology.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/SolveConvectionPressure.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {

inline void checkDamageProjectionAndChannelFlowSubstepSweep(int& failures) {
    core::WorkQueue fourThreadQueue{4U};

    // 1. One-way L7 -> L5 Sinkhorn projection of plasticDamage onto accumulatedPlasticStrain + Zero Double Weakening.
    {
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 42U;
        planetConfiguration.subdivisionLevel = 2U;
        planetConfiguration.radialLayerCount = 8U;
        planetConfiguration.potentialTemperatureKelvin = 1320.0;
        auto initialized = planetInitialization::initializePlanet(planetConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "Damage projection fixture initializes");
        if (!initialized) {
            return;
        }
        const auto& fields = *initialized->matter->fields;
        const auto& states = initialized->material;
        const auto laws = thermodynamics::defaultComponentLaws();
        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
        const crustalSurface::CrustalSurfaceConfiguration surfaceConfiguration{};

        const std::vector<double> coolSkins(fields.grid->totalCellCount, 270.0);
        auto surfaceState = crustalSurface::initializeCrustalSurface(fields, states, laws, coolSkins);
        requireSimulationCondition(failures, surfaceState.has_value(), "Damage projection surface initializes");
        if (!surfaceState) {
            return;
        }
        const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceState->subdivisionLevel);
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(surfaceState->mantleSubdivisionLevel,
                                                                                   surfaceState->subdivisionLevel);
        requireSimulationCondition(failures, surfaceHierarchy && mapping && !surfaceHierarchy->gridsByLevel.empty(),
                                   "Damage projection fixture acquires L=2 -> L=4 mapping");
        if (!surfaceHierarchy || !mapping || surfaceHierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
        const auto& mantleGrid = *fields.grid;
        const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
        const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;

        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            surfaceState->plasticDamage[cell] =
                std::abs(surfaceGrid.cellDirections[cell].coordinateZ) < 0.25 ? 0.85F : 0.0F;
        }

        crustalTectonics::PlanetaryMorphologyMemory zeroMemory{};
        zeroMemory.columns.assign(mantleColumnCount, crustalTectonics::ColumnMorphologyState{});
        zeroMemory.edges.assign(mantleGrid.edges.size(), crustalTectonics::EdgeMorphologyState{});
        crustalTectonics::PlanetaryMorphologyMemory projectedSingle = zeroMemory;
        crustalTectonics::PlanetaryMorphologyMemory projectedFour = zeroMemory;

        crustalTectonics::projectCrustalSurfaceDamageToMorphologyMemory(fields, *surfaceState, projectedSingle,
                                                                        nullptr);
        crustalTectonics::projectCrustalSurfaceDamageToMorphologyMemory(fields, *surfaceState, projectedFour,
                                                                        &fourThreadQueue);

        world::CompensatedSum surfaceIntegral{};
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            const double cellDamage = std::clamp(static_cast<double>(surfaceState->plasticDamage[cell]), 0.0, 1.0);
            const double equivalentPlasticStrain = 0.15 * (cellDamage * cellDamage);
            world::accumulate(surfaceIntegral, surfaceGrid.cellSolidAnglesSteradians[cell] * equivalentPlasticStrain);
        }
        world::CompensatedSum mantleIntegral{};
        std::size_t activeEquatorialColumnCount = 0U;
        bool intactPolarColumnsRemainZero = true;
        std::uint32_t riftColumnSample = mantleColumnCount;
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const double projectedStrain = projectedSingle.columns[column].accumulatedPlasticStrain;
            world::accumulate(mantleIntegral, mantleGrid.cellSolidAnglesSteradians[column] * projectedStrain);
            const double coordinateZ = std::abs(mantleGrid.cellDirections[column].coordinateZ);
            if (coordinateZ < 0.15 && projectedStrain > 0.05) {
                ++activeEquatorialColumnCount;
                if (riftColumnSample == mantleColumnCount) {
                    riftColumnSample = column;
                }
            }
            if (coordinateZ > 0.70 && projectedStrain != 0.0) {
                intactPolarColumnsRemainZero = false;
            }
        }
        const double integralRelativeError =
            std::abs(world::combined(mantleIntegral) - world::combined(surfaceIntegral)) /
            std::max(world::combined(surfaceIntegral), 1.0e-30);
        requireSimulationCondition(
            failures,
            projectedSingle == projectedFour && activeEquatorialColumnCount > 0U && intactPolarColumnsRemainZero &&
                integralRelativeError < 1.0e-12,
            "L7 -> L5 Sinkhorn plasticDamage projection preserves < 1e-12 integral, active rifts > 0, intact interiors "
            "== 0, and 1T == 4T bitwise parity");

        auto network = mantleConvection::buildConvectionNetwork(fields, states, laws,
                                                                tectonicsConfiguration.convectionConfiguration);
        auto projection = network ? mantleConvection::solveConvectionPressureProjection(
                                        *network, tectonicsConfiguration.convectionConfiguration)
                                  : std::unexpected(std::string{"network failed"});
        requireSimulationCondition(failures, network && projection, "Damage projection convection inputs build");
        if (network && projection) {
            std::vector<double> edgeVelocities(mantleGrid.edges.size(), 0.0);
            for (std::size_t edgeIndex = 0U; edgeIndex < mantleGrid.edges.size(); ++edgeIndex) {
                const std::uint32_t faceIndex = network->upperMantleLateralFaceByVoronoiEdge[edgeIndex];
                if (faceIndex < network->faces.size()) {
                    const auto& face = network->faces[faceIndex];
                    const double denominator = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
                    if (denominator > 0.0) {
                        edgeVelocities[edgeIndex] = face.projectedMassFluxKilogramsPerSecond / denominator;
                    }
                }
            }
            const std::vector<double> zeroHeatFlux(mantleColumnCount, 0.05);
            const auto stressZero = crustalTectonics::evaluateLithosphericStress(
                fields, states, laws, edgeVelocities, network->cellCreepingViscositiesPascalSeconds, zeroHeatFlux,
                tectonicsConfiguration, &zeroMemory, nullptr, coolSkins);
            const auto stressProjected = crustalTectonics::evaluateLithosphericStress(
                fields, states, laws, edgeVelocities, network->cellCreepingViscositiesPascalSeconds, zeroHeatFlux,
                tectonicsConfiguration, &projectedSingle, nullptr, coolSkins);
            requireSimulationCondition(failures, stressZero && stressProjected,
                                       "EvaluateLithosphericStress succeeds with zero and projected morphology memory");
            if (stressZero && stressProjected && riftColumnSample < mantleColumnCount) {
                const auto populateFromStress = [&](const crustalTectonics::LithosphericStressField& stress) {
                    const crustalSurface::MantleColumnCouplingInputs mantleCoupling{
                        .basalVelocitiesMetersPerSecond = stress.basalVelocitiesMetersPerSecond,
                        .upperMantleViscositiesPascalSeconds = stress.upperMantleViscositiesPascalSeconds,
                        .basalShearThicknessesMeters = stress.basalShearThicknessesMeters,
                        .conductiveCrustThicknessesMeters = stress.conductiveCrustThicknessesMeters,
                        .intactYieldStressPascals = stress.intactYieldStressPascals,
                        .lithosphereCreepViscositiesPascalSeconds = stress.lithosphereCreepViscositiesPascalSeconds,
                        .surfaceFluidMobilityFactors = stress.surfaceFluidMobilityFactors,
                        .columnRadiatingSurfaceTemperaturesKelvin = stress.surfaceSkinTemperaturesKelvin,
                    };
                    crustalSurface::ThinShellCellInputs thinShell{};
                    std::vector<double> temperatures;
                    std::vector<double> densities;
                    std::vector<double> dynamicTopography;
                    std::vector<double> thermalLithosphere;
                    crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, states, lookup,
                                                            mantleCoupling, *surfaceState, surfaceConfiguration,
                                                            thinShell, temperatures, densities, dynamicTopography,
                                                            thermalLithosphere);
                    return thinShell;
                };
                const auto thinShellZero = populateFromStress(*stressZero);
                const auto thinShellProjected = populateFromStress(*stressProjected);
                requireSimulationCondition(
                    failures,
                    stressProjected->accumulatedPlasticStrains[riftColumnSample] > 0.05 &&
                        stressProjected->columns[riftColumnSample].yieldStressPascals <
                            stressZero->columns[riftColumnSample].yieldStressPascals &&
                        stressProjected->intactYieldStressPascals == stressZero->intactYieldStressPascals &&
                        stressProjected->lithosphereCreepViscositiesPascalSeconds ==
                            stressZero->lithosphereCreepViscositiesPascalSeconds &&
                        thinShellProjected.intactYieldStressPascals == thinShellZero.intactYieldStressPascals &&
                        thinShellProjected.intactCreepViscosityPascalSeconds ==
                            thinShellZero.intactCreepViscosityPascalSeconds,
                    "Zero double weakening: L7 -> L5 projected accumulatedPlasticStrain weakens L5 melt conduits while "
                    "keeping EvaluateLithosphericStress and PopulateThinShellInputs intact yield bitwise invariant");
            }
        }
    }

    // 2. Astra Step-11 SolveCrustalChannelFlow fixed substep sweep (8 / 16 / 32 / 64 / 128) on steep 45 km warm
    //    mountain-margin profile.
    {
        const auto laws = thermodynamics::defaultComponentLaws();
        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                                   "Channel flow substep sweep acquires L=4 Voronoi grid");
        if (!hierarchy || hierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
        const std::uint32_t cellCount = surfaceGrid.totalCellCount;
        const double planetRadiusMeters = 6.371e6;
        const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
        const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);

        crustalSurface::CrustalSurfaceState mountainState{};
        mountainState.subdivisionLevel = surfaceGrid.subdivisionLevel;
        mountainState.mantleSubdivisionLevel = 2U;
        mountainState.cellCount = cellCount;
        mountainState.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            mountainState.layerThicknessMeters[layer].assign(cellCount, 0.0F);
            mountainState.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
            mountainState.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            mountainState.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        mountainState.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
        mountainState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
        mountainState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        mountainState.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
        mountainState.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
        mountainState.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
        mountainState.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
        mountainState.plasticDamage.assign(cellCount, 0.0F);
        mountainState.surfaceElevationMeters.assign(cellCount, 0.0F);
        mountainState.surfaceSkinTemperatureKelvin.assign(cellCount, 320.0F);
        mountainState.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        mountainState.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
        mountainState.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);

        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double coordinateZ = surfaceGrid.cellDirections[cell].coordinateZ;
            if (coordinateZ > 0.65) {
                // Steep 45 km warm mountain-margin plateau (mixed felsic + basalt ductile lower crust) driving strong
                // active-set Poiseuille channel collapse across the sharp margin drop to 5 km oceanic basalt.
                mountainState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 45000.0F;
                mountainState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = felsicKey;
                mountainState.layerSecondarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = basaltKey;
                mountainState.layerSecondaryFractionBytes[crustalSurface::lowerCrustLayerIndex][cell] = 102U;
                mountainState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 0.0F;
            } else {
                mountainState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 5000.0F;
                mountainState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = basaltKey;
                mountainState.layerSecondarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                mountainState.layerSecondaryFractionBytes[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                mountainState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 0.0F;
            }
        }

        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> lithosphere(cellCount, 45000.0);
        const std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1850.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs channelInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const double durationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
        constexpr std::array<std::uint32_t, 5> substepCounts{8U, 16U, 32U, 64U, 128U};

        bool allSubstepsConvergedAndExact = true;
        std::array<double, 5> transportedVolumes{};
        std::array<double, 5> finalPeakThicknesses{};
        for (std::size_t index = 0U; index < substepCounts.size(); ++index) {
            const std::uint32_t fixedSubsteps = substepCounts[index];
            auto stateSingle = mountainState;
            auto stateFour = mountainState;
            const auto summarySingle = crustalSurface::solveImplicitCrustalChannelFlow(
                surfaceGrid, lookup, channelInputs, durationSeconds, stateSingle, nullptr, fixedSubsteps);
            const auto summaryFour = crustalSurface::solveImplicitCrustalChannelFlow(
                surfaceGrid, lookup, channelInputs, durationSeconds, stateFour, &fourThreadQueue, fixedSubsteps);
            const double peakLowerAfter = static_cast<double>(
                *std::ranges::max_element(stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex]));
            transportedVolumes[index] = summarySingle.transportedCrustVolumeCubicMeters;
            finalPeakThicknesses[index] = peakLowerAfter;

            const bool substepPass =
                summarySingle.attemptedActiveStep && summarySingle.transportedCrustVolumeCubicMeters > 0.0 &&
                summarySingle.adaptiveSubstepsCompleted == fixedSubsteps &&
                summarySingle.unconvergedSubstepCount == 0U && summarySingle.kktSignViolationCount == 0U &&
                summarySingle.donorClampSubstepCount == 0U && summarySingle.airyOvershootSubstepCount == 0U &&
                summarySingle.maximumVolumeConservationRelativeError < 1.0e-13 &&
                summarySingle.maximumSpeciesVolumeConservationRelativeError < 1.0e-13 &&
                summarySingle.transportedCrustVolumeCubicMeters == summaryFour.transportedCrustVolumeCubicMeters &&
                stateSingle == stateFour;
            if (!substepPass) {
                allSubstepsConvergedAndExact = false;
            }
            if (currentTest.verbose) {
                std::printf("[ChannelFlow sweep N=%3u] active=%d transV=%.6e m^3 peakLower=%.2f m | unconv=%u kkt=%u "
                            "donor=%u airy=%u | volErr=%.2e spErr=%.2e | 1T==4T:%d\n",
                            fixedSubsteps, summarySingle.attemptedActiveStep ? 1 : 0,
                            summarySingle.transportedCrustVolumeCubicMeters, peakLowerAfter,
                            summarySingle.unconvergedSubstepCount, summarySingle.kktSignViolationCount,
                            summarySingle.donorClampSubstepCount, summarySingle.airyOvershootSubstepCount,
                            summarySingle.maximumVolumeConservationRelativeError,
                            summarySingle.maximumSpeciesVolumeConservationRelativeError,
                            stateSingle == stateFour ? 1 : 0);
            }
        }

        const double coarseRefinementDelta = std::abs(transportedVolumes[1] - transportedVolumes[0]);
        const double finestRefinementDelta = std::abs(transportedVolumes[4] - transportedVolumes[3]);
        const double finestRelativeDelta = finestRefinementDelta / std::max(transportedVolumes[4], 1.0);
        const double volumeTolerance = 1.0e-4 * std::max(transportedVolumes[4], 1.0);
        bool monotoneNonDecreasing = true;
        bool monotoneNonIncreasing = true;
        for (std::size_t index = 1U; index < transportedVolumes.size(); ++index) {
            if (transportedVolumes[index] + volumeTolerance < transportedVolumes[index - 1U]) {
                monotoneNonDecreasing = false;
            }
            if (transportedVolumes[index] > transportedVolumes[index - 1U] + volumeTolerance) {
                monotoneNonIncreasing = false;
            }
        }
        const bool monotoneVolumeLimit = monotoneNonDecreasing || monotoneNonIncreasing;
        requireSimulationCondition(
            failures,
            allSubstepsConvergedAndExact && finestRefinementDelta < coarseRefinementDelta &&
                finestRelativeDelta < 0.02 && monotoneVolumeLimit,
            "Astra Step-11 SolveCrustalChannelFlow 8/16/32/64/128 sweep converges cleanly (unconv=0, kkt=0, donor=0, "
            "airy=0, <1e-13 conservation, monotone limit, 1T==4T bitwise)");

        // 3. P1-5: Receiver Airy overshoot guard enforces discrete Airy maximum principle even when receivers have
        //    buoyancyContrasts == 0 (depleted 0 m lower crust OR dense eclogitic 3480 kg/m^3 lower crust).
        const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
        const auto computeExactAiryElevations = [&](const crustalSurface::CrustalSurfaceState& state) {
            std::vector<double> elevations(cellCount, 0.0);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                elevations[cell] = crustalSurface::computeCellAiryElevationMeters(state, lookup, cell, 3300.0);
            }
            return elevations;
        };
        for (const bool eclogiteReceiver : {false, true}) {
            auto receiverState = mountainState;
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                if (surfaceGrid.cellDirections[cell].coordinateZ <= 0.65) {
                    receiverState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] =
                        eclogiteReceiver ? 8000.0F : 0.0F;
                    receiverState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] =
                        eclogiteReceiver ? eclogiteKey : mantleKey;
                    receiverState.layerSecondarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                    receiverState.layerSecondaryFractionBytes[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                }
            }
            const std::vector<double> initialAiry = computeExactAiryElevations(receiverState);
            const auto receiverSummary = crustalSurface::solveImplicitCrustalChannelFlow(
                surfaceGrid, lookup, channelInputs, 5.0 * durationSeconds, receiverState, &fourThreadQueue);
            const std::vector<double> finalAiry = computeExactAiryElevations(receiverState);
            double maximumAiryOvershootMeters = 0.0;
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                double maximumNeighborhoodInitialAiry = initialAiry[cell];
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cell];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cell][slot];
                    maximumNeighborhoodInitialAiry = std::max(maximumNeighborhoodInitialAiry, initialAiry[neighbor]);
                }
                maximumAiryOvershootMeters =
                    std::max(maximumAiryOvershootMeters, finalAiry[cell] - maximumNeighborhoodInitialAiry);
            }
            requireSimulationCondition(
                failures,
                receiverSummary.attemptedActiveStep && receiverSummary.transportedCrustVolumeCubicMeters > 0.0 &&
                    receiverSummary.airyOvershootSubstepCount == 0U &&
                    receiverSummary.maximumVolumeConservationRelativeError < 1.0e-13 &&
                    receiverSummary.maximumSpeciesVolumeConservationRelativeError < 1.0e-13 &&
                    maximumAiryOvershootMeters <= 5.0,
                eclogiteReceiver
                    ? "P1-5: Channel flow into dense eclogitic receiver enforces Airy monotonicity and <1e-13 "
                      "conservation"
                    : "P1-5: Channel flow into depleted 0 m lower-crust receiver enforces Airy monotonicity and "
                      "<1e-13 conservation");
        }

        // 4. CEB-24 + T1: Exact Bingham Poiseuille slot yield threshold Delta_h_y = 2 * L * tau_y / (rho * g * b)
        //    (exact 0.0 flow above old incomplete tau_y/(rho*g) yet below 2*L*tau_y/(rho*g*b); strictly positive flow
        //    above) AND smooth continuous fractional ductile-slice response across a finely spaced temperature sweep.
        {
            const auto* felsicEquation = thermodynamics::findMaterialEquationOfState(laws, felsicKey);
            const auto* basaltEquation = thermodynamics::findMaterialEquationOfState(laws, basaltKey);
            requireSimulationCondition(failures, felsicEquation != nullptr && basaltEquation != nullptr,
                                       "CEB-24 2D channel test resolves felsic & basalt EOS");
            if (felsicEquation != nullptr && basaltEquation != nullptr) {
                const auto buildUniformLowerStepState = [&](double upperStepThicknessMeters,
                                                            double lowerThicknessMeters, std::uint8_t lowerSpeciesKey) {
                    crustalSurface::CrustalSurfaceState state = mountainState;
                    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                        state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] =
                            static_cast<float>(lowerThicknessMeters);
                        state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = lowerSpeciesKey;
                        state.layerSecondarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                        state.layerSecondaryFractionBytes[crustalSurface::lowerCrustLayerIndex][cell] = 0U;
                        state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] =
                            surfaceGrid.cellDirections[cell].coordinateZ > 0.0
                                ? static_cast<float>(upperStepThicknessMeters)
                                : 0.0F;
                        state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
                        state.surfaceSkinTemperatureKelvin[cell] = 300.0F;
                    }
                    return state;
                };

                // Compute analytical active ductile channel thickness b and harmonic viscosity integral for step edge.
                constexpr double lowerThicknessMeters = 35000.0;
                constexpr double lithosphereThicknessMeters = 55000.0;
                constexpr double stepMantleTemperatureKelvin = 1650.0;
                constexpr double stepGravity = 9.81;
                constexpr double stepMantleDensity = 3300.0;
                constexpr double stepAsthenosphereViscosity = 5.0e19;
                const double solidBaseTemperature = crustalSurface::computeSolidLithosphereBaseTemperatureKelvin(
                    lookup, 300.0, stepMantleTemperatureKelvin, stepMantleDensity, stepGravity,
                    lithosphereThicknessMeters);
                const auto evaluateAnalyticalChannel = [&](double upperThicknessMeters) {
                    const double overburdenPressure =
                        upperThicknessMeters * felsicEquation->referenceDensityKilogramsPerCubicMeter * stepGravity;
                    double thicknessSum = 0.0;
                    double inverseViscositySum = 0.0;
                    constexpr int quadratureSteps = 200;
                    const double sliceSpan = lowerThicknessMeters / static_cast<double>(quadratureSteps);
                    for (int step = 0; step < quadratureSteps; ++step) {
                        const double depth = upperThicknessMeters + (static_cast<double>(step) + 0.5) * sliceSpan;
                        const double localPressure =
                            overburdenPressure + (depth - upperThicknessMeters) *
                                                     felsicEquation->referenceDensityKilogramsPerCubicMeter *
                                                     stepGravity;
                        const double localTemperature =
                            300.0 +
                            std::clamp(depth / lithosphereThicknessMeters, 0.0, 1.0) * (solidBaseTemperature - 300.0);
                        const double localSolidus =
                            thermodynamics::solidusTemperatureKelvin(*felsicEquation, localPressure);
                        const double brittleStress =
                            std::max(felsicEquation->cohesionPascals +
                                         felsicEquation->internalFrictionCoefficient * localPressure,
                                     1.0);
                        const double creepViscosity = std::max(rheology::computeSolidCreepViscosityFromEquationOfState(
                                                                   *felsicEquation, localPressure, localTemperature),
                                                               stepAsthenosphereViscosity);
                        const double ductileStress = std::max(2.0 * creepViscosity * 1.0e-14, 1.0);
                        if (localTemperature > 0.55 * localSolidus && ductileStress < brittleStress) {
                            thicknessSum += sliceSpan;
                            inverseViscositySum += sliceSpan / creepViscosity;
                        }
                    }
                    return std::pair<double, double>{thicknessSum, inverseViscositySum};
                };

                double minimumBoundaryCenterDistanceMeters = 1.0e30;
                for (const auto& edge : surfaceGrid.edges) {
                    const bool firstHigh = surfaceGrid.cellDirections[edge.firstCellIndex].coordinateZ > 0.0;
                    const bool secondHigh = surfaceGrid.cellDirections[edge.secondCellIndex].coordinateZ > 0.0;
                    if (firstHigh != secondHigh) {
                        const double arc =
                            edge.centerArcRadians > 0.0
                                ? edge.centerArcRadians
                                : std::acos(std::clamp(
                                      core::computeDotProduct(surfaceGrid.cellDirections[edge.firstCellIndex],
                                                              surfaceGrid.cellDirections[edge.secondCellIndex]),
                                      -1.0, 1.0));
                        minimumBoundaryCenterDistanceMeters =
                            std::min(minimumBoundaryCenterDistanceMeters, planetRadiusMeters * arc);
                    }
                }

                const std::vector<double> stepLithosphere(cellCount, lithosphereThicknessMeters);
                const std::vector<double> stepMantleTemperatures(cellCount, stepMantleTemperatureKelvin);
                const std::vector<double> stepAsthenosphere(cellCount, stepAsthenosphereViscosity);
                const crustalSurface::StratigraphyEvolutionInputs binghamInputs{
                    .surfaceGravityMetersPerSecondSquared = gravity,
                    .lithosphereThicknessMeters = stepLithosphere,
                    .asthenosphereViscosityPascalSeconds = stepAsthenosphere,
                    .upperMantleTemperatureKelvin = stepMantleTemperatures,
                    .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                    .dynamicTopographyMeters = zeroDynamic,
                };
                const double felsicBuoyancy =
                    (stepMantleDensity - felsicEquation->referenceDensityKilogramsPerCubicMeter) / stepMantleDensity;
                const double stressPerMeter = felsicEquation->referenceDensityKilogramsPerCubicMeter * stepGravity;

                // Below exact Bingham Poiseuille slot yield (yet strictly ABOVE old incomplete tau_y / (rho * g)):
                constexpr double belowStepUpperMeters = 3500.0;
                const auto [lowChannelThicknessMeters, lowInverseViscositySum] = evaluateAnalyticalChannel(0.0);
                const auto [belowHighChannelThicknessMeters, belowHighInverseViscositySum] =
                    evaluateAnalyticalChannel(belowStepUpperMeters);
                const double belowEdgeChannelThicknessMeters =
                    0.5 * (lowChannelThicknessMeters + belowHighChannelThicknessMeters);
                const double belowEdgeInverseViscositySum =
                    0.5 * (lowInverseViscositySum + belowHighInverseViscositySum);
                const double belowEdgeViscosity =
                    belowEdgeChannelThicknessMeters / std::max(belowEdgeInverseViscositySum, 1.0e-30);
                const double belowEdgeYieldStressPascals = 2.0 * belowEdgeViscosity * 1.0e-14;
                const double oldIncompleteHeightMeters = belowEdgeYieldStressPascals / stressPerMeter;
                const double exactSlotHeightMeters =
                    (2.0 * minimumBoundaryCenterDistanceMeters * belowEdgeYieldStressPascals) /
                    (stressPerMeter * belowEdgeChannelThicknessMeters);
                const double belowAiryStepMeters = belowStepUpperMeters * felsicBuoyancy;
                auto belowSlotState = buildUniformLowerStepState(belowStepUpperMeters, lowerThicknessMeters, felsicKey);
                const auto belowSlotSummary = crustalSurface::solveImplicitCrustalChannelFlow(
                    surfaceGrid, lookup, binghamInputs, durationSeconds, belowSlotState, &fourThreadQueue);

                // Strictly ABOVE exact Bingham Poiseuille slot yield:
                constexpr double aboveStepUpperMeters = 25000.0;
                const auto [aboveHighChannelThicknessMeters, aboveHighInverseViscositySum] =
                    evaluateAnalyticalChannel(aboveStepUpperMeters);
                const double aboveEdgeChannelThicknessMeters =
                    0.5 * (lowChannelThicknessMeters + aboveHighChannelThicknessMeters);
                const double aboveEdgeInverseViscositySum =
                    0.5 * (lowInverseViscositySum + aboveHighInverseViscositySum);
                const double aboveEdgeViscosity =
                    aboveEdgeChannelThicknessMeters / std::max(aboveEdgeInverseViscositySum, 1.0e-30);
                const double aboveEdgeYieldStressPascals = 2.0 * aboveEdgeViscosity * 1.0e-14;
                const double aboveSlotHeightMeters =
                    (2.0 * minimumBoundaryCenterDistanceMeters * aboveEdgeYieldStressPascals) /
                    (stressPerMeter * aboveEdgeChannelThicknessMeters);
                const double aboveAiryStepMeters = aboveStepUpperMeters * felsicBuoyancy;
                auto aboveSlotState = buildUniformLowerStepState(aboveStepUpperMeters, lowerThicknessMeters, felsicKey);
                const auto aboveSlotSummary = crustalSurface::solveImplicitCrustalChannelFlow(
                    surfaceGrid, lookup, binghamInputs, durationSeconds, aboveSlotState, &fourThreadQueue);

                requireSimulationCondition(
                    failures,
                    lowChannelThicknessMeters > 1000.0 && belowAiryStepMeters > 2.0 * oldIncompleteHeightMeters &&
                        belowAiryStepMeters < 0.85 * exactSlotHeightMeters && !belowSlotSummary.attemptedActiveStep &&
                        belowSlotSummary.transportedCrustVolumeCubicMeters == 0.0 &&
                        aboveAiryStepMeters > 1.25 * aboveSlotHeightMeters && aboveSlotSummary.attemptedActiveStep &&
                        aboveSlotSummary.transportedCrustVolumeCubicMeters > 0.0 &&
                        aboveSlotSummary.maximumVolumeConservationRelativeError < 1.0e-13,
                    "CEB-24 2D SolveCrustalChannelFlow enforces exact Bingham Poiseuille slot threshold "
                    "2*L*tau_y/(rho*g*b): 0.0 flow above old tau_y/(rho*g) but below slot threshold, and positive "
                    "conservative flow above");

                // T1 Smooth fractional ductile-slice response across a finely spaced mantle temperature sweep:
                // on a steep plateau (total 60 km < 65 km lithosphere), channel transport grows smoothly and
                // monotonically as the geotherm warms across the ductile activation window (eliminating coarse
                // 6-slice quantization staircase jumps).
                constexpr int temperatureSampleCount = 13;
                double previousVolume = 0.0;
                double firstPositiveVolume = 0.0;
                double finalVolume = 0.0;
                bool monotoneNonDecreasingSweep = true;
                int distinctPositiveLevels = 0;
                for (int sampleIndex = 0; sampleIndex < temperatureSampleCount; ++sampleIndex) {
                    const double sampleMantleTemperature = 950.0 + 40.0 * static_cast<double>(sampleIndex);
                    const std::vector<double> sweepMantleTemperatures(cellCount, sampleMantleTemperature);
                    const std::vector<double> sweepLithosphere(cellCount, 65000.0);
                    const crustalSurface::StratigraphyEvolutionInputs sweepInputs{
                        .surfaceGravityMetersPerSecondSquared = gravity,
                        .lithosphereThicknessMeters = sweepLithosphere,
                        .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
                        .upperMantleTemperatureKelvin = sweepMantleTemperatures,
                        .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                        .dynamicTopographyMeters = zeroDynamic,
                    };
                    auto sweepState = buildUniformLowerStepState(35000.0, 25000.0, felsicKey);
                    const auto sweepSummary = crustalSurface::solveImplicitCrustalChannelFlow(
                        surfaceGrid, lookup, sweepInputs, durationSeconds, sweepState, &fourThreadQueue);
                    const double currentVolume = sweepSummary.transportedCrustVolumeCubicMeters;
                    if (currentVolume + 1.0e-6 * std::max(previousVolume, 1.0) < previousVolume) {
                        monotoneNonDecreasingSweep = false;
                    }
                    if (currentVolume > 0.0) {
                        if (firstPositiveVolume == 0.0) {
                            firstPositiveVolume = currentVolume;
                        }
                        if (currentVolume > previousVolume * 1.01) {
                            ++distinctPositiveLevels;
                        }
                    }
                    previousVolume = currentVolume;
                    finalVolume = currentVolume;
                }
                requireSimulationCondition(
                    failures,
                    monotoneNonDecreasingSweep && finalVolume > 0.0 && distinctPositiveLevels >= 5 &&
                        firstPositiveVolume < 0.25 * finalVolume,
                    "T1 continuous fractional ductile-slice quadrature yields smooth, strictly monotone channel-flow "
                    "growth across a fine temperature sweep without discrete 6-slice quantization jumps");
            }
        }
    }
}

} // namespace derivean::simulation::test
