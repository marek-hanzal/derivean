// Cohesive coupled mantle-convection and crustal-tectonics step driver (~500 lines): solves divergence-free
// convective velocities, wires real convective heat fluxes and radiating skin temperatures into lithospheric stress,
// projects authoritative 2D crustal column thicknesses into volcanism and primary mantle petrology, refreshes
// post-ascent EOS states before petrology, advects mantle convection, refreshes post-advection lithospheric stress
// with realized mantle velocity scaling before advancing authoritative 2D crustal surface and zero-lag 2D->3D sync +
// two-way feedback, relaxes hydrostatic equilibrium, and verifies exact mass/energy conservation.
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/AssembleTectonicsResult.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/ProjectCrustalDamageToMorphology.hpp"
#include "crustal-tectonics/fn/SyncSurfaceContinentalCrust.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "mantle-convection/fn/AdvectConvectionField.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/EvolveMantleConvection.hpp"
#include "mantle-convection/fn/SolveConvectionPressure.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::crustalTectonics {

CrustalTectonicsConfiguration makeDefaultCrustalTectonicsConfiguration() noexcept {
    CrustalTectonicsConfiguration configuration{};
    configuration.orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    return configuration;
}

std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue,
    const PlanetaryMorphologyMemory* priorMorphologyMemory,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface, history::CausalHistoryLedger* historyLedger,
    std::uint64_t historyRunIdentifier, std::uint64_t historyPublishSequence) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Convection and crustal tectonics cancelled");
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells) {
        return std::unexpected(
            "Convection and crustal tectonics requires consistent material fields and thermodynamic states");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Convection and crustal tectonics requires a positive finite physical interval");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    world::MaterialFields workingFields = fields;

    const planetInitialization::PhysicsStage effectiveStage = configuration.physicsStage;
    const bool stageThermalActive = planetInitialization::isThermalEvolutionEnabled(effectiveStage);
    const bool stageMantleConvection =
        configuration.enableMantleConvection && planetInitialization::isMantleConvectionEnabled(effectiveStage);
    const bool stagePrimaryMelt = planetInitialization::isPrimaryMeltEnabled(effectiveStage);
    const bool stageVolcanism = configuration.enableVolcanism && stagePrimaryMelt;
    const bool stagePetrologicReactions = configuration.enablePetrologicReactions && stagePrimaryMelt;
    const bool stageCrustalDeformation = configuration.enableCrustalDeformation &&
                                         !configuration.enableCrustalSurface &&
                                         planetInitialization::isThinShellPlatesEnabled(effectiveStage);
    const bool stageSubductionAndContinents = planetInitialization::isSubductionAndContinentsEnabled(effectiveStage);
    const bool stageTidalPotential = configuration.enableTidalPotential && stageThermalActive;

    mantleConvection::MantleConvectionLedger convectionLedger{};
    mantleConvection::ConvectionNetwork convectionNetwork{};
    bool hasNonZeroConvectionFlow = false;
    std::vector<double> upperMantleEdgeVelocities(grid.edges.size(), 0.0);
    std::vector<double> upperMantleRadialVelocities(columnCount, 0.0);
    std::vector<double> columnConvectiveHeatFluxes(columnCount, 0.0);
    std::vector<double> cellCreepingViscosities(
        totalCells, configuration.convectionConfiguration.maximumCreepingViscosityPascalSeconds);

    // 1. Solve the divergence-free convective velocity field at t without mutating workingFields yet,
    // so lithospheric stress, crustal deformation, volcanism, and petrology all see the exact consistent t state.
    if (stageMantleConvection) {
        auto networkResult = mantleConvection::buildConvectionNetwork(workingFields, initialStates, laws,
                                                                      configuration.convectionConfiguration, workQueue);
        if (!networkResult) {
            return std::unexpected(std::move(networkResult.error()));
        }
        convectionNetwork = std::move(*networkResult);
        auto projectionResult = mantleConvection::solveConvectionPressureProjection(
            convectionNetwork, configuration.convectionConfiguration, cancellation, workQueue);
        if (!projectionResult) {
            return std::unexpected(std::move(projectionResult.error()));
        }
        hasNonZeroConvectionFlow = projectionResult->hasNonZeroFlow;
        cellCreepingViscosities = convectionNetwork.cellCreepingViscositiesPascalSeconds;
        convectionLedger.maximumDivergenceRelativeResidual = projectionResult->relativeDivergenceResidual;
        convectionLedger.maximumConvectiveVelocityMetersPerSecond =
            projectionResult->maximumFaceVelocityMetersPerSecond;
        convectionLedger.meanUpperMantleVelocityMetersPerSecond =
            projectionResult->meanUpperMantleVelocityMetersPerSecond;
        convectionLedger.viscosityBelowFloorCellCount = convectionNetwork.viscosityBelowFloorCellCount;
        convectionLedger.viscosityInteriorCellCount = convectionNetwork.viscosityInteriorCellCount;
        convectionLedger.viscosityAboveCeilingCellCount = convectionNetwork.viscosityAboveCeilingCellCount;
        convectionLedger.pressureSolverIterations = projectionResult->solverIterations;

        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const std::uint32_t faceIndex = convectionNetwork.upperMantleLateralFaceByVoronoiEdge[edgeIndex];
            if (faceIndex != mantleConvection::invalidVoronoiEdgeIndex && faceIndex < convectionNetwork.faces.size()) {
                const auto& face = convectionNetwork.faces[faceIndex];
                const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
                if (massAreaFactor > 0.0) {
                    upperMantleEdgeVelocities[edgeIndex] = face.projectedMassFluxKilogramsPerSecond / massAreaFactor;
                }
            }
        }
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t faceIndex = convectionNetwork.upperMantleBottomRadialFaceByColumn[columnIndex];
            if (faceIndex != mantleConvection::invalidVoronoiEdgeIndex && faceIndex < convectionNetwork.faces.size()) {
                const auto& face = convectionNetwork.faces[faceIndex];
                const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
                if (massAreaFactor > 0.0) {
                    upperMantleRadialVelocities[columnIndex] =
                        face.projectedMassFluxKilogramsPerSecond / massAreaFactor;
                }
            }
        }
        if (hasNonZeroConvectionFlow) {
            columnConvectiveHeatFluxes =
                mantleConvection::estimateInstantaneousColumnConvectiveHeatFluxes(workingFields, convectionNetwork);
        }
    }

    PlanetaryMorphologyMemory workingMorphology =
        initializeWorkingMorphologyMemory(grid, priorMorphologyMemory, workingFields.revision);

    auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    thermalConfiguration.orbitConfiguration = configuration.orbitConfiguration;
    const auto initialColumnSkinTemperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        workingFields, initialStates, laws, interval, thermalConfiguration, workQueue);

    // Initialize 2D crustal surface from pre-step fields when priorCrustalSurface is absent so Step 1 volcanism and
    // primary petrology see exact pre-step overburden thickness and never double-count Step 1 basalt increments.
    std::optional<crustalSurface::CrustalSurfaceState> initializedPriorSurface;
    const crustalSurface::CrustalSurfaceState* activePriorCrustalSurface = priorCrustalSurface;
    if (configuration.enableCrustalSurface && activePriorCrustalSurface == nullptr) {
        auto initialized =
            crustalSurface::initializeCrustalSurface(fields, initialStates, laws, initialColumnSkinTemperatures);
        if (!initialized) {
            return std::unexpected(std::move(initialized.error()));
        }
        initializedPriorSurface = std::move(*initialized);
        activePriorCrustalSurface = &(*initializedPriorSurface);
    }

    auto stressResult = evaluateLithosphericStress(workingFields, initialStates, laws, upperMantleEdgeVelocities,
                                                   cellCreepingViscosities, columnConvectiveHeatFluxes, configuration,
                                                   &workingMorphology, workQueue, initialColumnSkinTemperatures);
    if (!stressResult) {
        return std::unexpected(std::move(stressResult.error()));
    }
    LithosphericStressField& stressField = *stressResult;

    // Single authoritative crustal owner: disable legacy coarse L_mantle crustal deformation whenever 2D
    // CrustalSurfaceState owns horizontal plate motion, subduction, and stratigraphy advection.
    CrustalDeformationSummary crustalSummary{};
    if (stageCrustalDeformation) {
        auto deformed = applyCrustalDeformation(workingFields, initialStates, upperMantleEdgeVelocities,
                                                cellCreepingViscosities, stressField, durationSeconds, configuration,
                                                cancellation, &workingMorphology, workQueue);
        if (!deformed) {
            return std::unexpected(std::move(deformed.error()));
        }
        crustalSummary = *deformed;
    }

    std::vector<crustalSurface::CrustalColumnThicknessBreakdown> authoritativeColumnCrustBreakdowns;
    std::vector<double> authoritativeColumnCrustThicknessMeters;
    if (configuration.enableCrustalSurface && activePriorCrustalSurface != nullptr &&
        (stageVolcanism || stagePetrologicReactions)) {
        const auto surfaceLookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        authoritativeColumnCrustBreakdowns = projectAuthoritativeCrustThicknessBreakdownToMantleColumns(
            workingFields, *activePriorCrustalSurface, workQueue, &surfaceLookup);
        authoritativeColumnCrustThicknessMeters.reserve(authoritativeColumnCrustBreakdowns.size());
        for (const auto& breakdown : authoritativeColumnCrustBreakdowns) {
            authoritativeColumnCrustThicknessMeters.push_back(breakdown.totalThicknessMeters());
        }
    }

    BuoyantMeltAscentSummary volcanicSummary{};
    if (stageVolcanism) {
        auto erupted =
            applyBuoyantMeltAscent(workingFields, initialStates, laws, upperMantleRadialVelocities, stressField,
                                   durationSeconds, configuration, cancellation, &workingMorphology, workQueue,
                                   authoritativeColumnCrustThicknessMeters, authoritativeColumnCrustBreakdowns);
        if (!erupted) {
            return std::unexpected(std::move(erupted.error()));
        }
        volcanicSummary = *erupted;
    }

    std::vector<thermodynamics::ThermodynamicState> postAscentStatesStorage;
    std::span<const thermodynamics::ThermodynamicState> petrologicStates = initialStates;
    PetrologicReactionSummary petrologicSummary{};
    if (stagePetrologicReactions) {
        if (volcanicSummary.massTransferred || crustalSummary.massTransferred) {
            auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue, initialStates);
            if (!recovered) {
                return std::unexpected(std::format("Convection and tectonics post-ascent EOS recovery failed: {}",
                                                   recovered.error().materialError.reason));
            }
            postAscentStatesStorage = std::move(*recovered);
            petrologicStates = postAscentStatesStorage;
        }
        std::vector<double> postVolcanismColumnCrustThicknessMeters = authoritativeColumnCrustThicknessMeters;
        if (!authoritativeColumnCrustBreakdowns.empty() && !volcanicSummary.surfaceFluidSources.empty()) {
            for (const auto& sourceRecord : volcanicSummary.surfaceFluidSources) {
                const std::uint32_t columnIndex = sourceRecord.mantleColumnIndex;
                if (columnIndex >= columnCount || columnIndex >= authoritativeColumnCrustBreakdowns.size()) {
                    continue;
                }
                const double columnSurfaceArea = world::radialFaceAreaSquareMeters(
                    grid.cellSolidAnglesSteradians[columnIndex], workingFields.surfaceRadiusMeters[columnIndex]);
                if (!(columnSurfaceArea > 0.0)) {
                    continue;
                }
                const double addedLavaThicknessMeters =
                    std::max(sourceRecord.emergingFluidVolumeCubicMeters, 0.0) / columnSurfaceArea;
                postVolcanismColumnCrustThicknessMeters[columnIndex] =
                    crustalSurface::applyVolcanicBasalReturnAndEmplacementToColumnThickness(
                        authoritativeColumnCrustBreakdowns[columnIndex], sourceRecord.basalReturnFraction,
                        addedLavaThicknessMeters)
                        .totalThicknessMeters();
            }
        }
        std::vector<double> authoritativeColumnLithosphereThicknessMeters(columnCount, 0.0);
        if (configuration.enableCrustalSurface && activePriorCrustalSurface != nullptr) {
            const auto projectedLithosphere = projectAuthoritativeLithosphereThicknessToMantleColumns(
                workingFields, *activePriorCrustalSurface, workQueue);
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                const double solidCoherence =
                    columnIndex < stressField.surfaceFluidMobilityFactors.size()
                        ? std::clamp(1.0 - stressField.surfaceFluidMobilityFactors[columnIndex], 0.0, 1.0)
                        : 1.0;
                const double rawLithosphere =
                    columnIndex < projectedLithosphere.size() ? projectedLithosphere[columnIndex] : 0.0;
                const double crustFloor = columnIndex < postVolcanismColumnCrustThicknessMeters.size()
                                              ? postVolcanismColumnCrustThicknessMeters[columnIndex]
                                              : 0.0;
                authoritativeColumnLithosphereThicknessMeters[columnIndex] =
                    std::max(solidCoherence * rawLithosphere, crustFloor);
            }
        } else if (stressField.conductiveCrustThicknessesMeters.size() == columnCount) {
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                const double solidCoherence =
                    columnIndex < stressField.surfaceFluidMobilityFactors.size()
                        ? std::clamp(1.0 - stressField.surfaceFluidMobilityFactors[columnIndex], 0.0, 1.0)
                        : 1.0;
                authoritativeColumnLithosphereThicknessMeters[columnIndex] =
                    solidCoherence * std::max(stressField.conductiveCrustThicknessesMeters[columnIndex], 0.0);
            }
        }
        const bool enableSurfaceShellIntracrustalAnatexis = !configuration.enableCrustalSurface;
        auto reacted = applyPetrologicReactions(workingFields, petrologicStates, laws, durationSeconds, workQueue,
                                                enableSurfaceShellIntracrustalAnatexis,
                                                postVolcanismColumnCrustThicknessMeters,
                                                authoritativeColumnLithosphereThicknessMeters);
        if (!reacted) {
            return std::unexpected(std::move(reacted.error()));
        }
        petrologicSummary = *reacted;
    }

    // 2. Conservatively advect the divergence-free mantle convective flux field across all internal faces.
    if (stageMantleConvection && hasNonZeroConvectionFlow) {
        auto advectionResult =
            mantleConvection::advectConvectionField(workingFields, convectionNetwork, durationSeconds,
                                                    configuration.convectionConfiguration, cancellation, workQueue);
        if (!advectionResult) {
            return std::unexpected(std::move(advectionResult.error()));
        }
        convectionLedger.viscousDissipationEnergyJoules = advectionResult->viscousDissipationEnergyJoules;
        convectionLedger.adiabaticAdvectionWorkJoules = advectionResult->adiabaticAdvectionWorkJoules;
        convectionLedger.advectionEnergyResidualJoules = advectionResult->advectionEnergyResidualJoules;
        convectionLedger.convectiveHeatTransportWatts = advectionResult->convectiveHeatTransportWatts;
        convectionLedger.realizedVelocityScaleFactor = advectionResult->realizedVelocityScaleFactor;
        convectionLedger.clippedMassTransferKilograms = advectionResult->clippedMassTransferKilograms;
        convectionLedger.advectionSubstepCount = advectionResult->substepCount;
        convectionLedger.massTransferred = advectionResult->massTransferred;
        if (advectionResult->columnConvectiveHeatFluxWattsPerSquareMeter.size() == columnCount) {
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                stressField.columns[columnIndex].convectiveHeatFluxWattsPerSquareMeter =
                    advectionResult->columnConvectiveHeatFluxWattsPerSquareMeter[columnIndex];
            }
        }
    }

    const bool preSurfaceMatterChanged = convectionLedger.massTransferred || crustalSummary.massTransferred ||
                                         volcanicSummary.massTransferred || petrologicSummary.compositionChanged;

    // 3. Advance the authoritative 2D CrustalSurfaceState BEFORE 2D->3D synchronization (eliminating 1-step lag) and
    //    apply conservative two-way slab thermal, delamination-return, ridge-basalt, and continental crust feedback.
    std::vector<thermodynamics::ThermodynamicState> preSurfaceStatesStorage;
    std::span<const thermodynamics::ThermodynamicState> preSurfaceStates = petrologicStates;
    crustalSurface::CrustalSurfaceResult crustalSurfaceResult{};
    CrustalSurfaceMantleFeedbackSummary mantleFeedbackSummary{};
    bool crustalSurfaceFeedbackChanged = false;
    if (configuration.enableCrustalSurface) {
        if (preSurfaceMatterChanged) {
            auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue, petrologicStates);
            if (!recovered) {
                return std::unexpected(std::format("Convection and tectonics pre-surface EOS recovery failed: {}",
                                                   recovered.error().materialError.reason));
            }
            preSurfaceStatesStorage = std::move(*recovered);
            preSurfaceStates = preSurfaceStatesStorage;
        }
        const auto postAdvectionSkinTemperatures =
            preSurfaceMatterChanged
                ? thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
                      workingFields, preSurfaceStates, laws, interval, thermalConfiguration, workQueue)
                : initialColumnSkinTemperatures;
        const double realizedBasalVelocityScale = std::clamp(convectionLedger.realizedVelocityScaleFactor, 0.0, 1.0);
        if (preSurfaceMatterChanged || realizedBasalVelocityScale < 1.0) {
            std::vector<double> realizedUpperMantleEdgeVelocities = upperMantleEdgeVelocities;
            if (realizedBasalVelocityScale < 1.0) {
                for (double& edgeVelocity : realizedUpperMantleEdgeVelocities) {
                    edgeVelocity *= realizedBasalVelocityScale;
                }
            }
            std::vector<double> realizedColumnConvectiveHeatFluxes(columnCount, 0.0);
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                realizedColumnConvectiveHeatFluxes[columnIndex] =
                    stressField.columns[columnIndex].convectiveHeatFluxWattsPerSquareMeter;
            }
            auto refreshedStress =
                evaluateLithosphericStress(workingFields, preSurfaceStates, laws, realizedUpperMantleEdgeVelocities,
                                           cellCreepingViscosities, realizedColumnConvectiveHeatFluxes, configuration,
                                           &workingMorphology, workQueue, postAdvectionSkinTemperatures);
            if (!refreshedStress) {
                return std::unexpected(std::move(refreshedStress.error()));
            }
            stressField = std::move(*refreshedStress);
        }
        std::vector<double> columnHorizontalDivergences(columnCount, 0.0);
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            columnHorizontalDivergences[columnIndex] = stressField.columns[columnIndex].horizontalDivergencePerSecond;
        }
        const crustalSurface::MantleColumnCouplingInputs mantleInputs{
            .basalVelocitiesMetersPerSecond = stressField.basalVelocitiesMetersPerSecond,
            .upperMantleViscositiesPascalSeconds = stressField.upperMantleViscositiesPascalSeconds,
            .basalShearThicknessesMeters = stressField.basalShearThicknessesMeters,
            .conductiveCrustThicknessesMeters = stressField.conductiveCrustThicknessesMeters,
            .intactYieldStressPascals = stressField.intactYieldStressPascals,
            .lithosphereCreepViscositiesPascalSeconds = stressField.lithosphereCreepViscositiesPascalSeconds,
            .surfaceFluidMobilityFactors = stressField.surfaceFluidMobilityFactors,
            .columnRadiatingSurfaceTemperaturesKelvin = postAdvectionSkinTemperatures,
            .surfaceFluidSources = volcanicSummary.surfaceFluidSources,
            .columnDifferentiatedCrustIncrements = petrologicSummary.columnDifferentiatedCrustIncrements,
            .upperMantleDynamicPressurePascals = convectionNetwork.upperMantleDynamicPressurePascals,
            .upperMantleHorizontalDivergencesPerSecond = columnHorizontalDivergences,
            .historyLedger = historyLedger,
            .historyRunIdentifier = historyRunIdentifier,
            .historyPublishSequence = historyPublishSequence,
        };
        crustalSurface::CrustalSurfaceConfiguration effectiveSurfaceConfiguration =
            configuration.crustalSurfaceConfiguration;
        effectiveSurfaceConfiguration.physicsStage = planetInitialization::minimumPhysicsStage(
            effectiveStage, configuration.crustalSurfaceConfiguration.physicsStage);
        auto surfaceEvolved = crustalSurface::evolveCrustalSurface(workingFields, preSurfaceStates, laws, mantleInputs,
                                                                   durationSeconds, effectiveSurfaceConfiguration,
                                                                   activePriorCrustalSurface, cancellation, workQueue);
        if (!surfaceEvolved) {
            return std::unexpected(std::move(surfaceEvolved.error()));
        }
        crustalSurfaceResult = std::move(*surfaceEvolved);
        if (planetInitialization::isThinShellPlatesEnabled(effectiveSurfaceConfiguration.physicsStage)) {
            projectCrustalSurfaceDamageToMorphologyMemory(workingFields, crustalSurfaceResult.state, workingMorphology,
                                                          workQueue);
        }

        auto mantleFeedback = applyCrustalSurfaceMantleFeedback(
            workingFields, laws, columnHorizontalDivergences, crustalSurfaceResult.columnRecycledRootMasses,
            crustalSurfaceResult.columnRidgeAccretedBasaltMassKilograms,
            crustalSurfaceResult.columnColdSlabThermalDeficitJoules,
            crustalSurfaceResult.columnSubductionRecycledMasses, crustalSurfaceResult.columnImpactorAccretedMasses,
            crustalSurfaceResult.columnImpactShockThermalEnergyJoules);
        if (!mantleFeedback) {
            return std::unexpected(std::move(mantleFeedback.error()));
        }
        mantleFeedbackSummary = *mantleFeedback;
        bool continentalSynchronized = false;
        if (stageSubductionAndContinents && effectiveSurfaceConfiguration.enableSubductionAndContinents) {
            auto synchronized =
                synchronizeSurfaceShellContinentalCrust(workingFields, laws, crustalSurfaceResult.state, workQueue);
            if (!synchronized) {
                return std::unexpected(std::move(synchronized.error()));
            }
            continentalSynchronized = *synchronized;
        }
        crustalSurfaceFeedbackChanged = mantleFeedbackSummary.fieldsModified || continentalSynchronized;
    } else if (stageMantleConvection && convectionLedger.realizedVelocityScaleFactor < 1.0) {
        const double velocityScale = std::clamp(convectionLedger.realizedVelocityScaleFactor, 0.0, 1.0);
        for (core::Vector3Double& velocity : stressField.basalVelocitiesMetersPerSecond) {
            velocity.coordinateX *= velocityScale;
            velocity.coordinateY *= velocityScale;
            velocity.coordinateZ *= velocityScale;
        }
    }

    const bool anyMatterChanged = preSurfaceMatterChanged || crustalSurfaceFeedbackChanged;

    // 4. Relax hydrostatic equilibrium using freshly recovered EOS states reflecting all mass & thermal updates.
    std::vector<thermodynamics::ThermodynamicState> preHydrostaticStatesStorage;
    std::span<const thermodynamics::ThermodynamicState> preHydrostaticStates = preSurfaceStates;
    radialMechanics::HydrostaticRelaxationSummary hydrostaticSummary{};
    if (configuration.enableHydrostaticEquilibrium && anyMatterChanged) {
        if (crustalSurfaceFeedbackChanged || preSurfaceStatesStorage.empty()) {
            auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue, preSurfaceStates);
            if (!recovered) {
                return std::unexpected(std::format("Convection and tectonics pre-hydrostatic EOS recovery failed: {}",
                                                   recovered.error().materialError.reason));
            }
            preHydrostaticStatesStorage = std::move(*recovered);
            preHydrostaticStates = preHydrostaticStatesStorage;
        }
        auto mobilities = radialMechanics::computeCellMobilities(preHydrostaticStates, laws, workQueue);
        if (!mobilities) {
            return std::unexpected(std::move(mobilities.error()));
        }
        std::vector<double> tidalCoefficients(columnCount, 0.0);
        if (stageTidalPotential) {
            auto computedTides = radialMechanics::computeColumnTidalRadialCoefficients(
                workingFields, interval, configuration.orbitConfiguration);
            if (!computedTides) {
                return std::unexpected(std::move(computedTides.error()));
            }
            tidalCoefficients = std::move(*computedTides);
        }
        radialMechanics::RadialMechanicsConfiguration hydrostaticConfiguration{};
        hydrostaticConfiguration.enableBuoyancySettling = false;
        hydrostaticConfiguration.enableHydrostaticEquilibrium = true;
        hydrostaticConfiguration.enableTidalPotential = stageTidalPotential;
        hydrostaticConfiguration.orbitConfiguration = configuration.orbitConfiguration;
        auto relaxed = radialMechanics::solveHydrostaticEquilibrium(workingFields, preHydrostaticStates, *mobilities,
                                                                    tidalCoefficients, laws, hydrostaticConfiguration,
                                                                    cancellation, workQueue);
        if (!relaxed) {
            return std::unexpected(std::move(relaxed.error()));
        }
        hydrostaticSummary = *relaxed;
    }

    if (auto validFields = world::validateMaterialFields(workingFields); !validFields) {
        return std::unexpected("Convection and tectonics produced invalid material fields: " + validFields.error());
    }

    std::vector<thermodynamics::ThermodynamicState> finalStates;
    if (anyMatterChanged) {
        auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue, preHydrostaticStates);
        if (!recovered) {
            return std::unexpected(std::format("Convection and tectonics EOS recovery failed: {}",
                                               recovered.error().materialError.reason));
        }
        finalStates = std::move(*recovered);
    } else {
        finalStates.assign(initialStates.begin(), initialStates.end());
    }

    const double expectedEnergyChange =
        convectionLedger.viscousDissipationEnergyJoules + convectionLedger.adiabaticAdvectionWorkJoules +
        hydrostaticSummary.pressureVolumeWorkJoules + mantleFeedbackSummary.externalImpactThermalEnergyJoules;
    const double fluxScale = std::abs(convectionLedger.viscousDissipationEnergyJoules) +
                             std::abs(convectionLedger.adiabaticAdvectionWorkJoules) +
                             std::abs(hydrostaticSummary.pressureVolumeWorkJoules) +
                             std::abs(mantleFeedbackSummary.externalImpactThermalEnergyJoules);
    std::array<matter::ExternalFamilyMassDelta, 4U> externalFamilyMassDeltas{};
    const std::size_t externalFamilyMassDeltaCount = collectExternalImpactorFamilyMassDeltas(
        mantleFeedbackSummary.externalImpactorMetallicMassKilograms,
        mantleFeedbackSummary.externalImpactorSilicateMassKilograms,
        mantleFeedbackSummary.externalImpactorVolatileMassKilograms,
        mantleFeedbackSummary.externalImpactorHydrousMassKilograms, externalFamilyMassDeltas);
    auto conservation = verifyTectonicsConservation(
        "Convection and tectonics", fields, workingFields, laws, expectedEnergyChange, fluxScale,
        configuration.speciesMassConservationRelativeTolerance, configuration.energyBalanceRelativeTolerance,
        std::span<const matter::ExternalFamilyMassDelta>(externalFamilyMassDeltas.data(),
                                                         externalFamilyMassDeltaCount));
    if (!conservation) {
        return std::unexpected(std::move(conservation.error()));
    }

    return finalizeTectonicsStepAndCrustalSurface(
        std::move(workingFields), std::move(finalStates), std::move(workingMorphology), std::move(stressField),
        std::move(crustalSurfaceResult), convectionLedger, crustalSummary, volcanicSummary, petrologicSummary,
        mantleFeedbackSummary, hydrostaticSummary, *conservation, configuration);
}

std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue,
    const PlanetaryMorphologyMemory* priorMorphologyMemory,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface, history::CausalHistoryLedger* historyLedger,
    std::uint64_t historyRunIdentifier, std::uint64_t historyPublishSequence) {
    return evolveConvectionAndTectonics(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                        makeDefaultCrustalTectonicsConfiguration(), std::move(cancellation), workQueue,
                                        priorMorphologyMemory, priorCrustalSurface, historyLedger, historyRunIdentifier,
                                        historyPublishSequence);
}

} // namespace derivean::simulation::crustalTectonics
