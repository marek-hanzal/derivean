// Cohesive GPU planet continuum step, continuous solar/interior/Slice 4.3 jump dispatch, and atomic split-clock async/blocking planet+mantle readback harvest & sync (1148 lines).
#include "simulation/fn/PlanetComputeDispatch.hpp"

#include "gpu/fn/GpuCrustAgeEncoding.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/InteriorProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetMantleDiffusionDispatch.hpp"
#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"
#include "simulation/type/PlanetCellUpdateUniforms.hpp"
#include "simulation/type/PlanetEdgeFluxUniforms.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

namespace {

float truncateFloatMantissaTo12Bits(double value) noexcept {
    const float singleValue = static_cast<float>(value);
    std::uint32_t bits = 0U;
    std::memcpy(&bits, &singleValue, sizeof(bits));
    bits &= 0xFFFFF000U;
    float truncated = 0.0f;
    std::memcpy(&truncated, &bits, sizeof(truncated));
    return truncated;
}

void packInteriorUniformVectors(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    double startElapsedSeconds,
    double deltaSeconds,
    glm::vec4& outReservoirParameters,
    glm::vec4& outCrustParameters,
    glm::vec4& outConvectionParameters,
    glm::vec4& outPlumeParameters,
    glm::vec4& outTwoLayerParameters,
    glm::vec4& outRayleighBenardParameters,
    glm::vec4& outInverseHeatCapacitySplit,
    glm::vec4& outRayleighPhysicsParameters,
    glm::vec4& outDifferentiationDensityParameters,
    glm::vec4& outDifferentiationRateParameters,
    glm::vec4& outIsostasyParameters,
    glm::vec4& outIsostasyBoundsParameters
) noexcept {
    const auto& interior = planetConfiguration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        derivean::simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interior);
    const double activeUpperFraction =
        derivean::simulation::interior::computeActiveUpperMantleHeatCapacityFraction(interior);
    const double activeUpperHeatCapacity = mantleArealHeatCapacity * activeUpperFraction;
    const double invActiveUpperHeatCapacity =
        (activeUpperHeatCapacity > 0.0) ? (1.0 / activeUpperHeatCapacity) : 0.0;
    const float invHigh = truncateFloatMantissaTo12Bits(invActiveUpperHeatCapacity);
    const float invMid = truncateFloatMantissaTo12Bits(invActiveUpperHeatCapacity - static_cast<double>(invHigh));
    const float invLow = static_cast<float>(
        invActiveUpperHeatCapacity - static_cast<double>(invHigh) - static_cast<double>(invMid)
    );
    const double upperReferenceTempKelvin =
        derivean::simulation::interior::computeUpperMantleInitialReferenceTemperatureKelvin(interior);
    const bool twoLayerActive = activeProcessToggles.enableTwoLayerMantleConvection;
    const double startAgeSeconds =
        planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds + startElapsedSeconds;
    const double radiogenicDeltaKelvin =
        (activeProcessToggles.enableRadiogenicDecay && mantleArealHeatCapacity > 0.0)
            ? derivean::simulation::interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
                  interior, startAgeSeconds, deltaSeconds
              )
            : 0.0;
    const std::uint32_t flags =
        (activeProcessToggles.enableInteriorGeothermalHeat ? 1U : 0U) |
        (activeProcessToggles.enableCrustalGrowth ? 2U : 0U) |
        (activeProcessToggles.enableMantleConvectionAndPlumes ? 4U : 0U) |
        (twoLayerActive ? 8U : 0U) |
        (activeProcessToggles.enableDifferentiationAndIsostasy ? 16U : 0U);

    const float initialMantleTemperatureHigh =
        static_cast<float>(interior.initialMantlePotentialTemperatureKelvin);
    const float initialMantleTemperatureLow = static_cast<float>(
        interior.initialMantlePotentialTemperatureKelvin - static_cast<double>(initialMantleTemperatureHigh)
    );
    outReservoirParameters = glm::vec4{
        initialMantleTemperatureHigh,
        static_cast<float>(interior.minimumMantleTemperatureKelvin),
        static_cast<float>(mantleArealHeatCapacity),
        static_cast<float>(radiogenicDeltaKelvin),
    };
    outCrustParameters = glm::vec4{
        static_cast<float>(interior.crustThermalConductivityWattsPerMeterKelvin),
        static_cast<float>(interior.convectiveBoundaryLayerMinimumThicknessMeters),
        static_cast<float>(interior.crustThermalDiffusivitySquareMetersPerSecond),
        static_cast<float>(interior.maximumLithosphereThicknessMeters),
    };
    outConvectionParameters = glm::vec4{
        static_cast<float>(interior.convectiveReferenceTemperatureKelvin),
        static_cast<float>(interior.convectiveReferenceHeatFluxWattsPerSquareMeter),
        static_cast<float>(interior.convectiveNusseltExponent),
        static_cast<float>(flags),
    };
    outPlumeParameters = glm::vec4{
        static_cast<float>(interior.plumeHeatPipeThresholdTemperatureKelvin),
        static_cast<float>(interior.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin),
        static_cast<float>(interior.plumeBoundaryLayerThinningSensitivity),
        static_cast<float>(interior.upperMantleLateralDiffusivitySquareMetersPerSecond),
    };
    outTwoLayerParameters = glm::vec4{
        static_cast<float>(activeUpperFraction),
        static_cast<float>(upperReferenceTempKelvin),
        static_cast<float>(interior.lowerMantleLateralDiffusivitySquareMetersPerSecond),
        static_cast<float>(interior.broadInhibitionDiffusivitySquareMetersPerSecond),
    };
    const double rayleighPrefactor =
        derivean::simulation::interior::computeMantleRayleighPrefactorPerKelvin(
            interior, planetConfiguration.surfaceGravityMetersPerSecondSquared
        );
    outRayleighBenardParameters = glm::vec4{
        static_cast<float>(interior.broadInhibitionLengthMeters),
        static_cast<float>(rayleighPrefactor),
        static_cast<float>(interior.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin),
        static_cast<float>(interior.rayleighBenardMaxPlumeConductanceWattsPerSquareMeterKelvin),
    };
    outInverseHeatCapacitySplit = glm::vec4{invHigh, invMid, invLow, initialMantleTemperatureLow};
    outRayleighPhysicsParameters = glm::vec4{
        static_cast<float>(interior.rayleighBenardCriticalRayleighNumber),
        static_cast<float>(interior.mantleViscosityTemperatureScaleKelvin),
        static_cast<float>(interior.rayleighBenardAnomalyScaleKelvin),
        static_cast<float>(interior.rayleighBenardInhibitionGain),
    };
    const double log10RefViscosity =
        std::log10(std::max(interior.mantleReferenceViscosityPascalSeconds, 1.0e15));
    const auto baseMat = derivean::simulation::material::extractBaseMaterial(planetConfiguration.primaryFluidMaterial);
    const bool isSilicateWorld =
        baseMat == derivean::simulation::material::MaterialIdentifier::Peridotite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Basalt ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Andesite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Granite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Rhyolite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Komatiite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    const float basaltSlot = isSilicateWorld
        ? static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
              derivean::simulation::material::MaterialIdentifier::Basalt
          ))
        : -1.0f;
    const float graniteSlot = isSilicateWorld
        ? static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
              derivean::simulation::material::MaterialIdentifier::Granite
          ))
        : -1.0f;
    const double initialUpperMantleSourceMass =
        derivean::simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interior);
    outDifferentiationDensityParameters = glm::vec4{
        static_cast<float>(interior.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter),
        static_cast<float>(initialUpperMantleSourceMass),
        static_cast<float>(interior.felsicCrustReferenceDensityKilogramsPerCubicMeter),
        static_cast<float>(log10RefViscosity),
    };
    outDifferentiationRateParameters = glm::vec4{
        static_cast<float>(interior.primaryCrustExtractionFraction),
        static_cast<float>(interior.plumeVolcanicExtractionRateMetersPerSecondAt100K),
        static_cast<float>(interior.maximumChemicalCrustThicknessMeters),
        static_cast<float>(interior.crustalReworkingThresholdThicknessMeters),
    };
    outIsostasyParameters = glm::vec4{
        static_cast<float>(interior.crustalReworkingTemperatureThresholdKelvin),
        static_cast<float>(interior.crustalReworkingTimescaleSeconds),
        static_cast<float>(interior.plumeDynamicSwellDepthMeters),
        static_cast<float>(interior.mantleThermalExpansivityPerKelvin),
    };
    outIsostasyBoundsParameters = glm::vec4{
        static_cast<float>(interior.lithosphericIsothermTemperatureKelvin),
        static_cast<float>(interior.maximumIsostaticReliefMeters),
        basaltSlot,
        graniteSlot,
    };
}

} // namespace

bool hasSurfaceThermalForcing(const derivean::simulation::planet::PlanetConfiguration& configuration) noexcept {
    return configuration.enableRadiativeCoolingToSpace || configuration.astronomyConfiguration.enableSolarInsolation ||
        configuration.interiorConfiguration.enableInteriorGeothermalHeat;
}

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState
) noexcept {
    const derivean::simulation::pipeline::SimulationPlanToggleState activeProcessToggles =
        (resolvedToggleState != nullptr)
            ? *resolvedToggleState
            : derivean::simulation::pipeline::extractSimulationPlanToggleState(worldState.planetConfiguration);

    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = elementCount;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.crustAgeDurationWords = engine::gpu::packGpuCrustAgeSeconds(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);

    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * jumpDeltaSeconds)
    );
    const auto solarArc = derivean::simulation::astronomy::computeSolarIntervalArcParameters(
        orbitConfiguration, startElapsedClock, jumpDeltaSeconds
    );
    const float solarConstant =
        activeProcessToggles.enableSolarInsolation
            ? static_cast<float>(solarArc.solarConstantWattsPerSquareMeter)
            : 0.0f;

    jumpUniforms.sunDirectionAndSolarConstant = glm::vec4{
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
        solarConstant,
    };
    jumpUniforms.solarArcPhaseParameters = glm::vec4{
        static_cast<float>(solarArc.startSubsolarWestRadians),
        static_cast<float>(solarArc.fullSolarDayCount),
        static_cast<float>(solarArc.remainderDeltaHourAngleRadians),
        static_cast<float>(solarArc.totalDeltaHourAngleRadians),
    };
    jumpUniforms.solarArcGeometryParameters = glm::vec4{
        static_cast<float>(solarArc.startOrbitalLongitudeRadians),
        static_cast<float>(solarArc.deltaOrbitalLongitudeRadians),
        static_cast<float>(solarArc.sineAxialObliquity),
        static_cast<float>(std::sin(solarArc.midpointDeclinationRadians)),
    };

    const auto& anchorDirection = surfaceAnchor.anchorDirection;
    jumpUniforms.surfaceAnchorDirection = glm::vec4{
        static_cast<float>(anchorDirection.coordinateX),
        static_cast<float>(anchorDirection.coordinateY),
        static_cast<float>(anchorDirection.coordinateZ),
        activeProcessToggles.enableRadiativeCoolingToSpace ? 1.0f : 0.0f,
    };
    packInteriorUniformVectors(
        worldState.planetConfiguration,
        activeProcessToggles,
        derivean::simulation::time::toTotalSeconds(startElapsedClock),
        jumpDeltaSeconds,
        jumpUniforms.interiorReservoirParameters,
        jumpUniforms.interiorCrustParameters,
        jumpUniforms.interiorConvectionParameters,
        jumpUniforms.interiorPlumeParameters,
        jumpUniforms.interiorTwoLayerParameters,
        jumpUniforms.interiorRayleighBenardParameters,
        jumpUniforms.interiorInverseHeatCapacitySplit,
        jumpUniforms.interiorRayleighPhysicsParameters,
        jumpUniforms.interiorDifferentiationDensityParameters,
        jumpUniforms.interiorDifferentiationRateParameters,
        jumpUniforms.interiorIsostasyParameters,
        jumpUniforms.interiorIsostasyBoundsParameters
    );
    const auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
    jumpUniforms.surfaceInteriorAnchorState = glm::vec4{
        0.0f,
        0.0f,
        static_cast<float>(interiorConfiguration.crustSolidusTemperatureKelvin),
        0.0f,
    };
    return jumpUniforms;
}

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState
) noexcept {
    return buildRadiativeJumpUniforms(
        elementCount,
        worldState,
        surfaceAnchor,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds,
        resolvedToggleState
    );
}

void beginPlanetWriteOnCommandBuffer(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer
) noexcept {
    if (commandBuffer != nullptr && commandBuffer != resources.activeRecordingCommandBuffer) {
        resources.activeRecordingCommandBuffer = commandBuffer;
        const auto committedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
        );
        resources.protectedPreRecordPlanetBufferIndex = resources.activePlanetBufferIndex;
        resources.gpuPlanetCommittedClock = committedClock;
        resources.gpuPlanetCommittedElapsedSeconds = derivean::simulation::time::toTotalSeconds(committedClock);
        resources.preRecordPlanetClock = committedClock;
        resources.preRecordPlanetElapsedSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        resources.preRecordPlanetStepCount = resources.gpuPlanetCommittedStepCount;
        resources.preRecordPlanetContinuumStepDurationSeconds = resources.planetContinuumStepDurationSeconds;
    }
}

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || stepDeltaSeconds <= 0.0) {
        return false;
    }
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return false;
    }
    const derivean::simulation::pipeline::CompiledSimulationGraph& planetStepGraph =
        resources.executionPlan.planetStepGraph;
    if (!planetStepGraph.isValid) {
        return false;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);

    bool edgeFluxDispatched = false;
    bool mantleDiffusionAppliedExternally = false;
    bool twoLayerMantleActive = false;
    bool continuumAdvectionActive = false;
    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool radiogenicHeatingActive = false;
    bool interiorGeothermalActive = false;
    bool equilibrationActive = false;
    bool coriolisRotationActive = false;
    bool rheologyDragActive = false;
    bool differentiationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < planetStepGraph.orderedPasses.size(); ++passIndex) {
        if (planetStepGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            planetStepGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetEdgeFlux: {
                // Pass A: 122,880 orthogonal Voronoi-Delaunay surface continuum edge fluxes.
                SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetEdgeFluxBuffer, false};
                SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
                if (fluxPass == nullptr) {
                    return false;
                }
                SDL_BindGPUComputePipeline(fluxPass, resources.planetEdgeFluxPipeline);
                SDL_GPUBuffer* readOnlyBuffers[2] = {
                    resources.planetEdgeBuffer,
                    resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
                };
                SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 2U);

                PlanetEdgeFluxUniforms edgeUniforms{};
                edgeUniforms.edgeCount = resources.planetEdgeCount;
                edgeUniforms.gravityMetersPerSecondSquared =
                    static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
                SDL_PushGPUComputeUniformData(commandBuffer, 0U, &edgeUniforms, sizeof(edgeUniforms));
                SDL_DispatchGPUCompute(fluxPass, (resources.planetEdgeCount + 63U) / 64U, 1U, 1U);
                SDL_EndGPUComputePass(fluxPass);
                edgeFluxDispatched = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            }
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetMantleLateralDiffusion:
                twoLayerMantleActive = true;
                mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
                    commandBuffer, resources, worldState.planetConfiguration, stepDeltaSeconds
                );
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetContinuumAdvection:
                continuumAdvectionActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeCooling:
                radiativeCoolingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetSolarInsolation:
                solarInsolationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiogenicHeating:
                radiogenicHeatingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetInteriorGeothermal:
                interiorGeothermalActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetThermodynamicEquilibration:
                equilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCoriolisRotation:
                coriolisRotationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRheologyDrag:
                rheologyDragActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy:
                differentiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                return false;
        }
    }

    const bool enthalpyWritten =
        continuumAdvectionActive || radiativeCoolingActive || solarInsolationActive || interiorGeothermalActive;
    if (!edgeFluxDispatched || !continuumAdvectionActive || !rheologyDragActive ||
        (enthalpyWritten && !equilibrationActive)) {
        return false;
    }

    // Pass B: 40,962 SCVT cell updates + 2-layer Rayleigh-Benard mantle convection + rheology + cooling,
    // with all process toggles derived strictly from the validated compiled PlanetStep graph.
    {
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
        if (cellPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cellPass, resources.planetCellUpdatePipeline);
        SDL_GPUBuffer* readOnlyBuffers[7] = {
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetEdgeFluxBuffer,
            resources.materialTableBuffer,
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleDiffusionAccumulationBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 7U);

        derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
            resources.executionPlan.toggleState;
        resolvedToggleState.enableRadiativeCoolingToSpace = radiativeCoolingActive;
        resolvedToggleState.enableSolarInsolation = solarInsolationActive;
        resolvedToggleState.enableCoriolisForce = coriolisRotationActive;
        resolvedToggleState.enableInteriorGeothermalHeat = interiorGeothermalActive;
        resolvedToggleState.enableRadiogenicDecay = radiogenicHeatingActive;
        resolvedToggleState.enableCrustalGrowth =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
        resolvedToggleState.enableMantleConvectionAndPlumes =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
        resolvedToggleState.enableTwoLayerMantleConvection = interiorGeothermalActive && twoLayerMantleActive;
        resolvedToggleState.enableDifferentiationAndIsostasy = interiorGeothermalActive && differentiationActive;

        const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
        const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * stepDeltaSeconds)
        );
        const float solarConstant =
            resolvedToggleState.enableSolarInsolation
                ? static_cast<float>(midAstronomy.solarConstantWattsPerSquareMeter)
                : 0.0f;

        PlanetCellUpdateUniforms cellUniforms{};
        cellUniforms.cellCount = resources.planetCellCount;
        cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
        cellUniforms.crustAgeDurationWords = engine::gpu::packGpuCrustAgeSeconds(stepDeltaSeconds);
        cellUniforms.gravityMetersPerSecondSquared =
            static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
        cellUniforms.minimumTurbulentDragCoefficient =
            static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
        cellUniforms.spaceBackgroundTemperatureKelvin =
            static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
        cellUniforms.radiativeCoolingEnabledFlag =
            resolvedToggleState.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
        cellUniforms.coriolisSpinAngularVelocityRadiansPerSecond =
            resolvedToggleState.enableCoriolisForce
                ? static_cast<float>(midAstronomy.spinAngularVelocityRadiansPerSecond)
                : 0.0f;
        cellUniforms.crustSolidusTemperatureKelvin =
            static_cast<float>(worldState.planetConfiguration.interiorConfiguration.crustSolidusTemperatureKelvin);
        cellUniforms.sunDirectionAndSolarConstant = glm::vec4{
            static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
            static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
            static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
            solarConstant,
        };
        packInteriorUniformVectors(
            worldState.planetConfiguration,
            resolvedToggleState,
            derivean::simulation::time::toTotalSeconds(startElapsedClock),
            stepDeltaSeconds,
            cellUniforms.interiorReservoirParameters,
            cellUniforms.interiorCrustParameters,
            cellUniforms.interiorConvectionParameters,
            cellUniforms.interiorPlumeParameters,
            cellUniforms.interiorTwoLayerParameters,
            cellUniforms.interiorRayleighBenardParameters,
            cellUniforms.interiorInverseHeatCapacitySplit,
            cellUniforms.interiorRayleighPhysicsParameters,
            cellUniforms.interiorDifferentiationDensityParameters,
            cellUniforms.interiorDifferentiationRateParameters,
            cellUniforms.interiorIsostasyParameters,
            cellUniforms.interiorIsostasyBoundsParameters
        );
        if (mantleDiffusionAppliedExternally) {
            const std::uint32_t updatedFlags =
                static_cast<std::uint32_t>(std::lround(cellUniforms.interiorConvectionParameters.w)) | 32U;
            cellUniforms.interiorConvectionParameters.w = static_cast<float>(updatedFlags);
        }
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
        SDL_DispatchGPUCompute(cellPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(cellPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
        resources.executionDispatchTrace.lastPlanetStepPassMask = executedPassMask;
        resources.gpuPlanetCommittedClock =
            derivean::simulation::time::advanceSimulationClock(startElapsedClock, stepDeltaSeconds);
        resources.gpuPlanetCommittedElapsedSeconds =
            derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
        resources.gpuPlanetCommittedStepCount += 1ULL;
        resources.planetContinuumStepDurationSeconds = stepDeltaSeconds;
    }
    return true;
}

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    return dispatchPlanetContinuumStep(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        stepDeltaSeconds
    );
}

bool dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return false;
    }
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return false;
    }
    const derivean::simulation::pipeline::CompiledSimulationGraph& radiativeJumpGraph =
        resources.executionPlan.planetRadiativeJumpGraph;
    if (!radiativeJumpGraph.isValid) {
        return false;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
    bool mantleDiffusionAppliedExternally = false;
    bool twoLayerMantleActive = false;
    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool radiogenicHeatingActive = false;
    bool interiorGeothermalActive = false;
    bool equilibrationActive = false;
    bool differentiationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < radiativeJumpGraph.orderedPasses.size(); ++passIndex) {
        if (radiativeJumpGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            radiativeJumpGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion:
                twoLayerMantleActive = true;
                mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
                    commandBuffer, resources, worldState.planetConfiguration, jumpDeltaSeconds
                );
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeCoolingJump:
                radiativeCoolingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetSolarInsolationJump:
                solarInsolationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating:
                radiogenicHeatingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetInteriorGeothermalJump:
                interiorGeothermalActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration:
                equilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy:
                differentiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                return false;
        }
    }

    const bool hasEnthalpyWritingWork = radiativeCoolingActive || solarInsolationActive || interiorGeothermalActive;
    const bool hasActiveJumpWork = hasEnthalpyWritingWork || radiogenicHeatingActive;
    if (hasActiveJumpWork) {
        if (hasEnthalpyWritingWork && !equilibrationActive) {
            return false;
        }
        derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
            resources.executionPlan.toggleState;
        resolvedToggleState.enableRadiativeCoolingToSpace = radiativeCoolingActive;
        resolvedToggleState.enableSolarInsolation = solarInsolationActive;
        resolvedToggleState.enableInteriorGeothermalHeat = interiorGeothermalActive;
        resolvedToggleState.enableRadiogenicDecay = radiogenicHeatingActive;
        resolvedToggleState.enableCrustalGrowth =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
        resolvedToggleState.enableMantleConvectionAndPlumes =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
        resolvedToggleState.enableTwoLayerMantleConvection = interiorGeothermalActive && twoLayerMantleActive;
        resolvedToggleState.enableDifferentiationAndIsostasy = interiorGeothermalActive && differentiationActive;
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding planetBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
        };
        SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, planetBindings, 2U);
        if (jumpPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(jumpPass, resources.planetRadiativeJumpPipeline);
        SDL_GPUBuffer* readOnlyBuffers[6] = {
            resources.materialTableBuffer,
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleDiffusionAccumulationBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, readOnlyBuffers, 6U);

        RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
            resources.planetCellCount,
            worldState,
            worldState.surfaceAnchor,
            startElapsedClock,
            jumpDeltaSeconds,
            &resolvedToggleState
        );
        if (mantleDiffusionAppliedExternally) {
            const std::uint32_t updatedFlags =
                static_cast<std::uint32_t>(std::lround(jumpUniforms.interiorConvectionParameters.w)) | 32U;
            jumpUniforms.interiorConvectionParameters.w = static_cast<float>(updatedFlags);
        }
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
        SDL_DispatchGPUCompute(jumpPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(jumpPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
    }
    resources.executionDispatchTrace.lastPlanetRadiativeJumpPassMask = executedPassMask;
    resources.gpuPlanetCommittedClock =
        derivean::simulation::time::advanceSimulationClock(startElapsedClock, jumpDeltaSeconds);
    resources.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
    resources.gpuPlanetCommittedStepCount += 1ULL;
    resources.planetContinuumStepDurationSeconds = 0.0;
    return true;
}

bool dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    return dispatchPlanetRadiativeCoolingPass(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds
    );
}

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
) {
    const std::size_t cellCount = worldState.planetGrid.totalCellCount;
    if (cellCount == 0U ||
        snapshot.size() != cellCount ||
        mantleLayerSnapshot.size() != cellCount) {
        return false;
    }
    const double capturedElapsedTimeSeconds = derivean::simulation::time::toTotalSeconds(metadata.elapsedClock);
    auto& livePlanet = worldState.currentPlanetState;
    if (livePlanet.fluidDepthMeters.size() < cellCount ||
        livePlanet.bedrockElevationMeters.size() < cellCount ||
        livePlanet.momentumComponentX.size() < cellCount ||
        livePlanet.momentumComponentY.size() < cellCount ||
        livePlanet.momentumComponentZ.size() < cellCount ||
        livePlanet.depthTemperatureProduct.size() < cellCount ||
        livePlanet.temperatureKelvin.size() < cellCount ||
        livePlanet.depthRateMetersPerSecond.size() < cellCount ||
        livePlanet.temperatureRateKelvinPerSecond.size() < cellCount ||
        livePlanet.isostaticElevationMeters.size() < cellCount) {
        return false;
    }
    livePlanet.elapsedSimulationClock = metadata.elapsedClock;
    livePlanet.elapsedTimeSeconds = capturedElapsedTimeSeconds;
    livePlanet.completedStepCount = metadata.completedStepCount;
    if (livePlanet.solidFraction.size() < cellCount) {
        livePlanet.solidFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.cellMaterialIdentifiers.size() < cellCount) {
        livePlanet.cellMaterialIdentifiers.resize(cellCount, livePlanet.primaryFluidMaterial);
    }
    if (livePlanet.cumulativeRadiatedDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeRadiatedDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.incomingShortwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeAbsorbedSolarDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeAbsorbedSolarDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.mantleTemperatureDeltaKelvin.size() < cellCount) {
        livePlanet.mantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.lowerMantleTemperatureDeltaKelvin.size() < cellCount) {
        livePlanet.lowerMantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.broadUpperMantleDeltaKelvin.size() < cellCount) {
        livePlanet.broadUpperMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.crustThicknessMeters.size() < cellCount) {
        livePlanet.crustThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.basalGeothermalFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.basalGeothermalFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeRadiogenicMantleDeltaKelvin.size() < cellCount) {
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeGeothermalDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeGeothermalDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.chemicalCrustThicknessMeters.size() < cellCount) {
        livePlanet.chemicalCrustThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.crustFelsicFraction.size() < cellCount) {
        livePlanet.crustFelsicFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.crustAgeSeconds.size() < cellCount) {
        livePlanet.crustAgeSeconds.resize(cellCount, 0.0);
    }
    if (livePlanet.lithosphereThicknessMeters.size() < cellCount) {
        livePlanet.lithosphereThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.crustBulkDensityKilogramsPerCubicMeter.size() < cellCount) {
        livePlanet.crustBulkDensityKilogramsPerCubicMeter.resize(cellCount, 3300.0);
    }
    if (livePlanet.asthenosphereLog10ViscosityPascalSeconds.size() < cellCount) {
        livePlanet.asthenosphereLog10ViscosityPascalSeconds.resize(cellCount, 22.29);
    }
    if (livePlanet.dynamicTopographyMeters.size() < cellCount) {
        livePlanet.dynamicTopographyMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter.size() < cellCount) {
        livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter.resize(cellCount, -1.0);
    }
    if (livePlanet.upperMantleReplenishedFertileFraction.size() < cellCount) {
        livePlanet.upperMantleReplenishedFertileFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.size() < cellCount) {
        livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.resize(cellCount, 0.0);
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetCellState& gpuState = snapshot[cellIndex];
        livePlanet.fluidDepthMeters[cellIndex] = static_cast<double>(gpuState.fluidDepthMeters);
        livePlanet.bedrockElevationMeters[cellIndex] = static_cast<double>(gpuState.bedrockElevationMeters);
        livePlanet.momentumComponentX[cellIndex] = static_cast<double>(gpuState.momentumComponentX);
        livePlanet.momentumComponentY[cellIndex] = static_cast<double>(gpuState.momentumComponentY);
        livePlanet.momentumComponentZ[cellIndex] = static_cast<double>(gpuState.momentumComponentZ);
        livePlanet.depthTemperatureProduct[cellIndex] =
            static_cast<double>(gpuState.depthTemperatureProduct) +
            static_cast<double>(gpuState.depthTemperatureProductLow);
        livePlanet.temperatureKelvin[cellIndex] = static_cast<double>(gpuState.temperatureKelvin);
        livePlanet.solidFraction[cellIndex] =
            std::clamp(static_cast<double>(gpuState.solidFraction), 0.0, 1.0);
        const std::uint32_t gpuMaterialSlot = static_cast<std::uint32_t>(
            std::clamp(std::lround(static_cast<double>(gpuState.gpuMaterialIndex)), 0L, 127L)
        );
        livePlanet.cellMaterialIdentifiers[cellIndex] =
            derivean::simulation::material::decodeGpuMaterialTableIndex(gpuMaterialSlot);
        livePlanet.depthRateMetersPerSecond[cellIndex] = static_cast<double>(gpuState.depthRateMetersPerSecond);
        livePlanet.temperatureRateKelvinPerSecond[cellIndex] = static_cast<double>(gpuState.temperatureRateKelvinPerSecond);
        livePlanet.cumulativeRadiatedDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperature) +
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperatureLow);
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.outgoingLongwaveFluxWattsPerSquareMeter);
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.incomingShortwaveFluxWattsPerSquareMeter);
        livePlanet.cumulativeAbsorbedSolarDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperature) +
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperatureLow);
        livePlanet.mantleTemperatureDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.mantleTemperatureDeltaHigh) +
            static_cast<double>(gpuState.mantleTemperatureDeltaLow);
        if (cellIndex < mantleLayerSnapshot.size()) {
            const auto& layer = mantleLayerSnapshot[cellIndex];
            livePlanet.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                static_cast<double>(layer.lowerMantleDeltaHigh) +
                static_cast<double>(layer.lowerMantleDeltaLow);
            livePlanet.broadUpperMantleDeltaKelvin[cellIndex] =
                static_cast<double>(layer.broadUpperMantleDeltaHigh) +
                static_cast<double>(layer.broadUpperMantleDeltaLow);
            livePlanet.chemicalCrustThicknessMeters[cellIndex] =
                static_cast<double>(layer.chemicalCrustThicknessMeters);
            livePlanet.crustFelsicFraction[cellIndex] =
                static_cast<double>(layer.crustFelsicFraction);
            livePlanet.crustAgeSeconds[cellIndex] =
                engine::gpu::readGpuPlanetCrustAgeSeconds(layer);
            livePlanet.lithosphereThicknessMeters[cellIndex] =
                static_cast<double>(layer.lithosphereThicknessMeters);
            livePlanet.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                static_cast<double>(layer.crustBulkDensityKilogramsPerCubicMeter);
            livePlanet.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
                static_cast<double>(layer.asthenosphereLog10ViscosityPascalSeconds);
            livePlanet.dynamicTopographyMeters[cellIndex] =
                static_cast<double>(layer.dynamicTopographyMeters);
            livePlanet.isostaticElevationMeters[cellIndex] =
                static_cast<double>(layer.isostaticBedrockOffsetMeters);
            if (cellIndex < livePlanet.chemicalCrustMassKilogramsPerSquareMeter.size()) {
                livePlanet.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.chemicalCrustMassKilogramsPerSquareMeter);
            }
            if (cellIndex < livePlanet.mantleSourceMassDeltaKilogramsPerSquareMeter.size()) {
                livePlanet.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.mantleSourceMassDeltaKilogramsPerSquareMeter);
            }
            if (cellIndex < livePlanet.mantleFelsicMassDeltaKilogramsPerSquareMeter.size()) {
                livePlanet.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.mantleFelsicMassDeltaKilogramsPerSquareMeter);
            }
            livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter[cellIndex] =
                static_cast<double>(layer.upperMantleDepletedMeltMassHigh) +
                static_cast<double>(layer.upperMantleDepletedMeltMassLow);
            livePlanet.upperMantleReplenishedFertileFraction[cellIndex] =
                static_cast<double>(layer.upperMantleReplenishedFertileFractionHigh) +
                static_cast<double>(layer.upperMantleReplenishedFertileFractionLow);
            livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[cellIndex] =
                static_cast<double>(layer.upperMantleReplenishedDepletedMeltMassHigh) +
                static_cast<double>(layer.upperMantleReplenishedDepletedMeltMassLow);
        }
        livePlanet.crustThicknessMeters[cellIndex] = static_cast<double>(gpuState.crustThicknessMeters);
        livePlanet.basalGeothermalFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.basalGeothermalFluxWattsPerSquareMeter);
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaHigh) +
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaLow);
        livePlanet.cumulativeGeothermalDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureHigh) +
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureLow);
    }

    worldState.lastSynchronizedPlanetClock = metadata.elapsedClock;
    worldState.lastSyncedPlanetTimeSeconds = capturedElapsedTimeSeconds;
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        snapshot,
        mantleLayerSnapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalMantleEnergyJoules,
        metadata.elapsedClock,
        metadata.completedStepCount,
        metadata.continuumStepDurationSeconds,
        worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
    livePlanet.cumulativeAbsorbedSolarEnergyJoules = worldState.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
    livePlanet.lastInstantaneousAbsorbedSolarPowerWatts = worldState.latestPlanetDiagnostics.instantaneousAbsorbedSolarPowerWatts;
    livePlanet.cumulativeRadiogenicEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiogenicEnergyJoules;
    livePlanet.lastInstantaneousRadiogenicPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiogenicPowerWatts;
    livePlanet.lastInstantaneousGeothermalPowerWatts = worldState.latestPlanetDiagnostics.instantaneousGeothermalPowerWatts;
    return true;
}

bool harvestCompletedPlanetReadback(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
) {
    if (resources.gpuDevice == nullptr || resources.pendingPlanetReadbackFence == nullptr) {
        return false;
    }

    // If a CPU world reset is already pending (#75), any in-flight or completed pre-reset GPU snapshot is
    // obsolete and must be retired without publishing stale bytes into the reset world state.
    if (worldState.requiresGpuPlanetReset) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
            !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
            SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
        }
        resources.pendingPlanetReadbackFence = nullptr;
        resources.pendingPlanetReadback = {};
        resources.publishedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
        return false;
    }

    bool planetReadbackReady = false;
    if (waitForCompletion) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        planetReadbackReady = true;
    } else {
        planetReadbackReady = SDL_QueryGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
    }

    if (!planetReadbackReady) {
        return false;
    }

    bool publishedSnapshot = false;
    if (resources.pendingPlanetReadback.generation > resources.publishedPlanetReadbackGeneration) {
        const std::size_t planetCellCount = resources.planetCellCount;
        const std::uint32_t planetCellByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
        const std::uint32_t mantleLayerByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
        if (planetCellCount > 0U &&
            resources.planetReadbackScratch.size() >= planetCellCount &&
            resources.planetMantleLayerReadbackScratch.size() >= planetCellCount &&
            copyDownloadedPlanetStateAndMantle(
                resources,
                resources.planetReadbackScratch.data(),
                planetCellByteCount,
                resources.planetMantleLayerReadbackScratch.data(),
                mantleLayerByteCount
            )) {
            const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
                resources.planetReadbackScratch.data(), planetCellCount
            };
            const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
                resources.planetMantleLayerReadbackScratch.data(), planetCellCount
            };
            if (applyPlanetSnapshotToWorldState(
                    worldState,
                    planetCellSnapshot,
                    mantleLayerSnapshot,
                    resources.pendingPlanetReadback
                )) {
                resources.publishedPlanetReadbackGeneration = resources.pendingPlanetReadback.generation;
                publishedSnapshot = true;
            }
        }
        if (!publishedSnapshot) {
            // Queue a clean retry on the next frame instead of leaving published state stale (#142).
            resources.deferredPlanetReadbackRequested = true;
        }
    }

    if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
        !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
        if (!waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        }
        SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
    }
    resources.pendingPlanetReadbackFence = nullptr;
    resources.pendingPlanetReadback = {};
    return publishedSnapshot;
}

namespace {

bool hasUnsubmittedPlanetWrites(
    const GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) noexcept {
    return unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources.activeRecordingCommandBuffer;
}

PlanetReadbackMetadata resolveBlockingPlanetReadbackMetadata(
    const GpuSimulationResources& resources,
    bool hasUnsubmittedWrites
) noexcept {
    using derivean::simulation::time::resolveSynchronizedSimulationClock;
    if (hasUnsubmittedWrites) {
        return {
            resolveSynchronizedSimulationClock(resources.preRecordPlanetClock, resources.preRecordPlanetElapsedSeconds),
            resources.preRecordPlanetStepCount,
            resources.preRecordPlanetContinuumStepDurationSeconds,
        };
    }
    return {
        resolveSynchronizedSimulationClock(resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds),
        resources.gpuPlanetCommittedStepCount,
        resources.planetContinuumStepDurationSeconds,
    };
}

} // namespace

bool hasCurrentPlanetSnapshot(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) noexcept {
    using namespace derivean::simulation::time;
    const auto metadata = resolveBlockingPlanetReadbackMetadata(
        resources, hasUnsubmittedPlanetWrites(resources, unsubmittedCommandBuffer)
    );
    const auto synchronizedClock = resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );
    return worldState.currentPlanetState.completedStepCount == metadata.completedStepCount &&
        std::abs(computeSimulationClockDifferenceSeconds(metadata.elapsedClock, synchronizedClock)) <= 1.0e-9;
}

bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) {
    const bool hasUnsubmittedWritesOnCallerBuffer = hasUnsubmittedPlanetWrites(resources, unsubmittedCommandBuffer);
    const std::uint32_t residentPlanetBufferIndex = hasUnsubmittedWritesOnCallerBuffer
        ? resources.protectedPreRecordPlanetBufferIndex
        : resources.activePlanetBufferIndex;
    const std::size_t planetCellCount = resources.planetCellCount;
    if (resources.gpuDevice == nullptr ||
        planetCellCount == 0U ||
        resources.planetReadbackScratch.size() < planetCellCount ||
        resources.planetMantleLayerReadbackScratch.size() < planetCellCount ||
        residentPlanetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr) {
        return false;
    }

    // Retire any earlier in-flight async planet readback before reusing planetDownloadBuffer (#75).
    // Waiting on its fence guarantees the GPU has finished any earlier copy into planetDownloadBuffer,
    // and clearing the pending fence ensures a later poll cannot publish stale metadata over newer bytes.
    bool retiredPendingAsynchronousReadback = false;
    if (resources.pendingPlanetReadbackFence != nullptr) {
        retiredPendingAsynchronousReadback = true;
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
            !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
            SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
        }
        resources.pendingPlanetReadbackFence = nullptr;
        resources.pendingPlanetReadback = {};
    }

    const std::uint32_t planetCellByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    if (!downloadPlanetStateAndMantleBlocking(
            resources,
            residentPlanetBufferIndex,
            resources.planetReadbackScratch.data(),
            planetCellByteCount,
            resources.planetMantleLayerReadbackScratch.data(),
            mantleLayerByteCount
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    const auto metadata = resolveBlockingPlanetReadbackMetadata(resources, hasUnsubmittedWritesOnCallerBuffer);

    const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
        resources.planetReadbackScratch.data(), planetCellCount
    };
    const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
        resources.planetMantleLayerReadbackScratch.data(), planetCellCount
    };
    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer, never
    // with metadata from unsubmitted compute passes recorded on an open command buffer (#87).
    if (!applyPlanetSnapshotToWorldState(
            worldState,
            planetCellSnapshot,
            mantleLayerSnapshot,
            metadata
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    }
    const std::uint64_t synchronizedGeneration = resources.nextPlanetReadbackGeneration++;
    resources.publishedPlanetReadbackGeneration = synchronizedGeneration;
    return true;
}

} // namespace derivean::render::simulation
