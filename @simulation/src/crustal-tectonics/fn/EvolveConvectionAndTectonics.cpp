// Cohesive coupled mantle-convection and crustal-tectonics step driver (267 lines): solves divergence-free
// convective velocities, evaluates lithospheric stress, applies deformation/melt-ascent/petrology/advection,
// conservatively syncs 2D drifting continental crust into the 3D thermal shell, relaxes hydrostatic equilibrium,
// verifies exact mass/energy conservation, and advances the 2D crustal surface.
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/AssembleTectonicsResult.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/SyncSurfaceContinentalCrust.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "mantle-convection/fn/AdvectConvectionField.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/EvolveMantleConvection.hpp"
#include "mantle-convection/fn/SolveConvectionPressure.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <cmath>
#include <format>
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
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface) {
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
    if (configuration.enableMantleConvection) {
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
    }

    PlanetaryMorphologyMemory workingMorphology =
        initializeWorkingMorphologyMemory(grid, priorMorphologyMemory, workingFields.revision);

    auto stressResult = evaluateLithosphericStress(workingFields, initialStates, laws, upperMantleEdgeVelocities,
                                                   cellCreepingViscosities, columnConvectiveHeatFluxes, configuration,
                                                   &workingMorphology, workQueue);
    if (!stressResult) {
        return std::unexpected(std::move(stressResult.error()));
    }
    LithosphericStressField& stressField = *stressResult;

    CrustalDeformationSummary crustalSummary{};
    if (configuration.enableCrustalDeformation) {
        auto deformed = applyCrustalDeformation(workingFields, initialStates, upperMantleEdgeVelocities,
                                                cellCreepingViscosities, stressField, durationSeconds, configuration,
                                                cancellation, &workingMorphology, workQueue);
        if (!deformed) {
            return std::unexpected(std::move(deformed.error()));
        }
        crustalSummary = *deformed;
    }

    BuoyantMeltAscentSummary volcanicSummary{};
    if (configuration.enableVolcanism) {
        auto erupted =
            applyBuoyantMeltAscent(workingFields, initialStates, laws, upperMantleRadialVelocities, stressField,
                                   durationSeconds, configuration, cancellation, &workingMorphology, workQueue);
        if (!erupted) {
            return std::unexpected(std::move(erupted.error()));
        }
        volcanicSummary = *erupted;
    }

    PetrologicReactionSummary petrologicSummary{};
    if (configuration.enablePetrologicReactions) {
        auto reacted = applyPetrologicReactions(workingFields, initialStates, laws, durationSeconds, workQueue);
        if (!reacted) {
            return std::unexpected(std::move(reacted.error()));
        }
        petrologicSummary = *reacted;
    }

    // 2. Conservatively advect the divergence-free mantle convective flux field across all internal faces.
    if (configuration.enableMantleConvection && hasNonZeroConvectionFlow) {
        auto advectionResult =
            mantleConvection::advectConvectionField(workingFields, convectionNetwork, durationSeconds,
                                                    configuration.convectionConfiguration, cancellation, workQueue);
        if (!advectionResult) {
            return std::unexpected(std::move(advectionResult.error()));
        }
        convectionLedger.viscousDissipationEnergyJoules = advectionResult->viscousDissipationEnergyJoules;
        convectionLedger.advectionEnergyResidualJoules = advectionResult->advectionEnergyResidualJoules;
        convectionLedger.convectiveHeatTransportWatts = advectionResult->convectiveHeatTransportWatts;
        convectionLedger.realizedVelocityScaleFactor = advectionResult->realizedVelocityScaleFactor;
        convectionLedger.clippedMassTransferKilograms = advectionResult->clippedMassTransferKilograms;
        convectionLedger.advectionSubstepCount = advectionResult->substepCount;
        convectionLedger.massTransferred = advectionResult->massTransferred;
    }

    bool continentalCrustSynchronized = false;
    if (configuration.enableCrustalSurface && priorCrustalSurface != nullptr) {
        auto synchronized =
            synchronizeSurfaceShellContinentalCrust(workingFields, laws, *priorCrustalSurface, workQueue);
        if (!synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
        continentalCrustSynchronized = *synchronized;
    }

    const bool anyMatterChanged = convectionLedger.massTransferred || crustalSummary.massTransferred ||
                                  volcanicSummary.massTransferred || petrologicSummary.compositionChanged ||
                                  continentalCrustSynchronized;

    radialMechanics::HydrostaticRelaxationSummary hydrostaticSummary{};
    if (configuration.enableHydrostaticEquilibrium && anyMatterChanged) {
        auto mobilities = radialMechanics::computeCellMobilities(initialStates, laws, workQueue);
        if (!mobilities) {
            return std::unexpected(std::move(mobilities.error()));
        }
        std::vector<double> tidalCoefficients(columnCount, 0.0);
        if (configuration.enableTidalPotential) {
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
        hydrostaticConfiguration.enableTidalPotential = configuration.enableTidalPotential;
        hydrostaticConfiguration.orbitConfiguration = configuration.orbitConfiguration;
        auto relaxed =
            radialMechanics::solveHydrostaticEquilibrium(workingFields, initialStates, *mobilities, tidalCoefficients,
                                                         laws, hydrostaticConfiguration, cancellation, workQueue);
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
        auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue, initialStates);
        if (!recovered) {
            return std::unexpected(std::format("Convection and tectonics EOS recovery failed: {}",
                                               recovered.error().materialError.reason));
        }
        finalStates = std::move(*recovered);
    } else {
        finalStates.assign(initialStates.begin(), initialStates.end());
    }

    const double expectedEnergyChange =
        convectionLedger.viscousDissipationEnergyJoules + hydrostaticSummary.pressureVolumeWorkJoules;
    const double fluxScale = std::abs(convectionLedger.viscousDissipationEnergyJoules) +
                             std::abs(hydrostaticSummary.pressureVolumeWorkJoules);
    auto conservation = verifyTectonicsConservation(
        "Convection and tectonics", fields, workingFields, laws, expectedEnergyChange, fluxScale,
        configuration.speciesMassConservationRelativeTolerance, configuration.energyBalanceRelativeTolerance);
    if (!conservation) {
        return std::unexpected(std::move(conservation.error()));
    }

    return finalizeTectonicsStepAndCrustalSurface(
        std::move(workingFields), std::move(finalStates), std::move(workingMorphology), std::move(stressField),
        convectionNetwork.upperMantleDynamicPressurePascals, convectionLedger, crustalSummary, volcanicSummary,
        petrologicSummary, hydrostaticSummary, *conservation, interval, durationSeconds, laws, configuration,
        priorCrustalSurface, std::move(cancellation), workQueue);
}

std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue,
    const PlanetaryMorphologyMemory* priorMorphologyMemory,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface) {
    return evolveConvectionAndTectonics(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                        makeDefaultCrustalTectonicsConfiguration(), std::move(cancellation), workQueue,
                                        priorMorphologyMemory, priorCrustalSurface);
}

} // namespace derivean::simulation::crustalTectonics
