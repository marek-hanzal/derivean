// Cohesive GPU planet continuum step, Chebyshev mantle diffusion dispatch, continuous solar/interior/Slice 4.3 jump dispatch, and split-clock epoch-stamped readback sync (907 lines).
#include "simulation/fn/PlanetComputeDispatch.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/InteriorProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetMantleDiffusionSchedule.hpp"
#include "simulation/type/PlanetCellUpdateUniforms.hpp"
#include "simulation/type/PlanetEdgeFluxUniforms.hpp"
#include "simulation/type/PlanetMantleDiffusionInitializeUniforms.hpp"
#include "simulation/type/PlanetMantleDiffusionStepUniforms.hpp"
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
    const bool twoLayerActive =
        derivean::simulation::interior::isTwoLayerMantleConvectionActive(interior);
    const double startAgeSeconds =
        planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds + startElapsedSeconds;
    const double radiogenicDeltaKelvin = interior.enableInteriorGeothermalHeat
        ? derivean::simulation::interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
              interior, startAgeSeconds, deltaSeconds
          )
        : 0.0;
    const std::uint32_t flags =
        (interior.enableInteriorGeothermalHeat ? 1U : 0U) |
        (interior.enableCrustalGrowth ? 2U : 0U) |
        (interior.enableMantleConvectionAndPlumes ? 4U : 0U) |
        (twoLayerActive ? 8U : 0U) |
        (interior.enableDifferentiationAndIsostasy ? 16U : 0U);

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

// Dispatches the GPU Chebyshev matrix-exponential mantle diffusion solver whenever the dimensionless
// spectral diffusion step exceeds 1e-3 (preserving exact physical diffusivity without any cap across
// arbitrary geological step lengths and SCVT resolutions; Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000).
bool dispatchPlanetMantleDiffusionChebyshevIfNeeded(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double stepDeltaSeconds
) noexcept {
    constexpr double kInlineExplicitSpectralStepThreshold = 1.0e-3;
    const auto& interior = planetConfiguration.interiorConfiguration;
    const bool twoLayerActive =
        interior.enableInteriorGeothermalHeat &&
        derivean::simulation::interior::isTwoLayerMantleConvectionActive(interior);
    if (!twoLayerActive || stepDeltaSeconds <= 0.0 ||
        resources.planetCellCount == 0U ||
        resources.planetLaplacianSpectralBoundPerSquareMeter <= 0.0 ||
        resources.planetMantleDiffusionInitializePipeline == nullptr ||
        resources.planetMantleDiffusionStepPipeline == nullptr) {
        return false;
    }

    const double upperDiffusivity = std::max(interior.upperMantleLateralDiffusivitySquareMetersPerSecond, 0.0);
    const double lowerDiffusivity = std::max(interior.lowerMantleLateralDiffusivitySquareMetersPerSecond, 0.0);
    const double broadDiffusivity = std::max(interior.broadInhibitionDiffusivitySquareMetersPerSecond, 0.0);
    const double maximumDiffusivity = std::max({upperDiffusivity, lowerDiffusivity, broadDiffusivity});
    if (maximumDiffusivity <= 0.0) {
        return false;
    }

    const double maximumSpectralStep =
        maximumDiffusivity * resources.planetLaplacianSpectralBoundPerSquareMeter * stepDeltaSeconds;
    if (maximumSpectralStep <= kInlineExplicitSpectralStepThreshold) {
        return false;
    }

    updatePlanetMantleDiffusionChebyshevCache(
        resources.planetMantleDiffusionChebyshevCache,
        stepDeltaSeconds,
        upperDiffusivity,
        lowerDiffusivity,
        broadDiffusivity,
        interior.broadInhibitionLengthMeters,
        resources.planetLaplacianSpectralBoundPerSquareMeter
    );
    const PlanetMantleDiffusionChebyshevCache& cache = resources.planetMantleDiffusionChebyshevCache;
    if (cache.maximumStageDegree == 0U) {
        return false;
    }

    const std::uint32_t workgroupCount = (resources.planetCellCount + 63U) / 64U;

    // Stage 0/1: initialize q_1 = (A_i / A_ref) * Delta_1 and initial accumulation.
    {
        SDL_GPUStorageBufferReadWriteBinding initializeWriteBindings[3] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionFirstTermBuffer, false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionTermBuffers[1], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionAccumulationBuffer, false},
        };
        SDL_GPUComputePass* initializePass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, initializeWriteBindings, 3U);
        SDL_BindGPUComputePipeline(initializePass, resources.planetMantleDiffusionInitializePipeline);
        SDL_GPUBuffer* initializeReadOnlyBuffers[3] = {
            resources.planetMantleDiffusionStencilBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
        };
        SDL_BindGPUComputeStorageBuffers(initializePass, 0U, initializeReadOnlyBuffers, 3U);

        PlanetMantleDiffusionInitializeUniforms initializeUniforms{};
        initializeUniforms.cellCount = resources.planetCellCount;
        initializeUniforms.activeChannelMask = cache.stageActiveChannelMasks[1];
        initializeUniforms.isFinalStage = (cache.maximumStageDegree == 1U) ? 1U : 0U;
        initializeUniforms.broadRelaxationFactor = static_cast<float>(cache.broadRelaxationFactor);
        initializeUniforms.upperFirstStageCoefficient = cache.upperStageCoefficients[1];
        initializeUniforms.lowerFirstStageCoefficient = cache.lowerStageCoefficients[1];
        initializeUniforms.broadFirstStageCoefficient = cache.broadStageCoefficients[1];
        initializeUniforms.broadFromUpperFirstStageCoefficient = cache.broadFromUpperStageCoefficients[1];
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &initializeUniforms, sizeof(initializeUniforms));
        SDL_DispatchGPUCompute(initializePass, workgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(initializePass);
    }

    // Stages k = 2 .. maximumStageDegree: 3-term Chebyshev recurrence in conservative q-form.
    for (std::uint32_t stageIndex = 2U; stageIndex <= cache.maximumStageDegree; ++stageIndex) {
        const std::uint32_t previousSlot = (stageIndex - 2U) % 3U;
        const std::uint32_t currentSlot = (stageIndex - 1U) % 3U;
        const std::uint32_t nextSlot = stageIndex % 3U;

        SDL_GPUStorageBufferReadWriteBinding stepWriteBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionTermBuffers[nextSlot], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionAccumulationBuffer, false},
        };
        SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, stepWriteBindings, 2U);
        SDL_BindGPUComputePipeline(stepPass, resources.planetMantleDiffusionStepPipeline);
        SDL_GPUBuffer* stepReadOnlyBuffers[4] = {
            resources.planetMantleDiffusionStencilBuffer,
            resources.planetMantleDiffusionFirstTermBuffer,
            resources.planetMantleDiffusionTermBuffers[previousSlot],
            resources.planetMantleDiffusionTermBuffers[currentSlot],
        };
        SDL_BindGPUComputeStorageBuffers(stepPass, 0U, stepReadOnlyBuffers, 4U);

        PlanetMantleDiffusionStepUniforms stepUniforms{};
        stepUniforms.cellCount = resources.planetCellCount;
        stepUniforms.stageIndex = stageIndex;
        stepUniforms.activeChannelMask = cache.stageActiveChannelMasks[stageIndex];
        stepUniforms.isFinalStage = (stageIndex == cache.maximumStageDegree) ? 1U : 0U;
        stepUniforms.upperStageCoefficient = cache.upperStageCoefficients[stageIndex];
        stepUniforms.lowerStageCoefficient = cache.lowerStageCoefficients[stageIndex];
        stepUniforms.broadStageCoefficient = cache.broadStageCoefficients[stageIndex];
        stepUniforms.broadFromUpperStageCoefficient = cache.broadFromUpperStageCoefficients[stageIndex];
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(stepPass, workgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(stepPass);
    }
    return true;
}

} // namespace

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept {
    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = elementCount;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);

    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfig, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * jumpDeltaSeconds)
    );
    const auto arc = derivean::simulation::astronomy::computeSolarIntervalArcParameters(
        orbitConfig, startElapsedClock, jumpDeltaSeconds
    );
    const float solarConstant =
        (worldState.planetConfiguration.enableRadiativeCoolingToSpace && orbitConfig.enableSolarInsolation)
            ? static_cast<float>(arc.solarConstantWattsPerSquareMeter)
            : 0.0f;

    jumpUniforms.sunDirectionAndSolarConstant = glm::vec4{
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
        solarConstant,
    };
    jumpUniforms.solarArcPhaseParameters = glm::vec4{
        static_cast<float>(arc.startSubsolarWestRadians),
        static_cast<float>(arc.fullSolarDayCount),
        static_cast<float>(arc.remainderDeltaHourAngleRadians),
        static_cast<float>(arc.totalDeltaHourAngleRadians),
    };
    jumpUniforms.solarArcGeometryParameters = glm::vec4{
        static_cast<float>(arc.startOrbitalLongitudeRadians),
        static_cast<float>(arc.deltaOrbitalLongitudeRadians),
        static_cast<float>(arc.sineAxialObliquity),
        static_cast<float>(std::sin(arc.midpointDeclinationRadians)),
    };

    const auto& anchorDir = surfaceAnchor.anchorDirection;
    jumpUniforms.surfaceAnchorDirection = glm::vec4{
        static_cast<float>(anchorDir.coordinateX),
        static_cast<float>(anchorDir.coordinateY),
        static_cast<float>(anchorDir.coordinateZ),
        worldState.planetConfiguration.enableRadiativeCoolingToSpace ? 1.0f : 0.0f,
    };
    packInteriorUniformVectors(
        worldState.planetConfiguration,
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
    const auto& interior = worldState.planetConfiguration.interiorConfiguration;
    jumpUniforms.surfaceInteriorAnchorState = glm::vec4{
        0.0f,
        0.0f,
        static_cast<float>(interior.crustSolidusTemperatureKelvin),
        0.0f,
    };
    return jumpUniforms;
}

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    return buildRadiativeJumpUniforms(
        elementCount,
        worldState,
        surfaceAnchor,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds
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
    }
}

void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || stepDeltaSeconds <= 0.0) {
        return;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);

    resources.lastPlanetStepDeltaSeconds = stepDeltaSeconds;

    // Pass A: 122,880 orthogonal Voronoi-Delaunay surface continuum edge fluxes.
    {
        SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetEdgeFluxBuffer, false};
        SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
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
    }

    // Pass B: 40,962 SCVT cell updates + 2-layer Rayleigh-Benard mantle convection + rheology + cooling.
    {
        const bool mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
            commandBuffer, resources, worldState.planetConfiguration, stepDeltaSeconds
        );
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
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

        const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
        const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            orbitConfig, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * stepDeltaSeconds)
        );
        const float solarConstant =
            (worldState.planetConfiguration.enableRadiativeCoolingToSpace && orbitConfig.enableSolarInsolation)
                ? static_cast<float>(midAstronomy.solarConstantWattsPerSquareMeter)
                : 0.0f;

        PlanetCellUpdateUniforms cellUniforms{};
        cellUniforms.cellCount = resources.planetCellCount;
        cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
        cellUniforms.gravityMetersPerSecondSquared =
            static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
        cellUniforms.minimumTurbulentDragCoefficient =
            static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
        cellUniforms.spaceBackgroundTemperatureKelvin =
            static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
        cellUniforms.radiativeCoolingEnabledFlag =
            worldState.planetConfiguration.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
        cellUniforms.coriolisSpinAngularVelocityRadiansPerSecond =
            orbitConfig.enableCoriolisForce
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
        resources.gpuPlanetCommittedClock =
            derivean::simulation::time::advanceSimulationClock(startElapsedClock, stepDeltaSeconds);
        resources.gpuPlanetCommittedElapsedSeconds =
            derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
        resources.gpuPlanetCommittedStepCount += 1ULL;
    }
}

void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    dispatchPlanetContinuumStep(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        stepDeltaSeconds
    );
}

void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
    if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
        const bool mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
            commandBuffer, resources, worldState.planetConfiguration, jumpDeltaSeconds
        );
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding planetBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
        };
        SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, planetBindings, 2U);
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
            resources.planetCellCount, worldState, worldState.surfaceAnchor, startElapsedClock, jumpDeltaSeconds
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
    resources.gpuPlanetCommittedClock =
        derivean::simulation::time::advanceSimulationClock(startElapsedClock, jumpDeltaSeconds);
    resources.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
    resources.gpuPlanetCommittedStepCount += 1ULL;
}

void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    dispatchPlanetRadiativeCoolingPass(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds
    );
}

void applyPlanetSnapshotToWorldState(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const derivean::simulation::time::SimulationClock& capturedElapsedClock,
    std::uint64_t capturedStepCount
) {
    const std::size_t cellCount = std::min<std::size_t>(snapshot.size(), worldState.planetGrid.totalCellCount);
    const double capturedElapsedTimeSeconds = derivean::simulation::time::toTotalSeconds(capturedElapsedClock);
    auto& livePlanet = worldState.currentPlanetState;
    livePlanet.elapsedSimulationClock = capturedElapsedClock;
    livePlanet.elapsedTimeSeconds = capturedElapsedTimeSeconds;
    livePlanet.completedStepCount = capturedStepCount;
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
                static_cast<double>(layer.crustAgeSeconds);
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

    worldState.lastSynchronizedPlanetClock = capturedElapsedClock;
    worldState.lastSyncedPlanetTimeSeconds = capturedElapsedTimeSeconds;
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        snapshot,
        mantleLayerSnapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalMantleEnergyJoules,
        capturedElapsedClock,
        capturedStepCount,
        resources.lastPlanetStepDeltaSeconds,
        worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
    livePlanet.cumulativeAbsorbedSolarEnergyJoules = worldState.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
    livePlanet.lastInstantaneousAbsorbedSolarPowerWatts = worldState.latestPlanetDiagnostics.instantaneousAbsorbedSolarPowerWatts;
    livePlanet.cumulativeRadiogenicEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiogenicEnergyJoules;
    livePlanet.lastInstantaneousRadiogenicPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiogenicPowerWatts;
    livePlanet.lastInstantaneousGeothermalPowerWatts = worldState.latestPlanetDiagnostics.instantaneousGeothermalPowerWatts;
}

void applyPlanetSnapshotToWorldState(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    double capturedElapsedTimeSeconds,
    std::uint64_t capturedStepCount
) {
    applyPlanetSnapshotToWorldState(
        resources,
        worldState,
        snapshot,
        mantleLayerSnapshot,
        derivean::simulation::time::makeSimulationClock(capturedElapsedTimeSeconds),
        capturedStepCount
    );
}

bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) {
    // Retire any earlier in-flight async planet readback before reusing planetDownloadBuffer (#75).
    // Waiting on its fence guarantees the GPU has finished any earlier copy into planetDownloadBuffer,
    // and clearing the pending fence ensures a later poll cannot publish stale metadata over newer bytes.
    if (resources.pendingPlanetReadbackFence != nullptr) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
            !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
            SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
        }
        resources.pendingPlanetReadbackFence = nullptr;
        resources.pendingPlanetReadbackGeneration = 0ULL;
    }

    const std::uint32_t planetBytes =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerBytes =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    if (!downloadPlanetStateAndMantleBlocking(
            resources,
            resources.planetReadbackScratch.data(),
            planetBytes,
            resources.planetMantleLayerReadbackScratch.data(),
            mantleLayerBytes
        )) {
        return false;
    }
    const bool hasUnsubmittedWritesOnCallerBuffer =
        (unsubmittedCommandBuffer != nullptr &&
         unsubmittedCommandBuffer == resources.activeRecordingCommandBuffer);
    const auto residentElapsedClock = hasUnsubmittedWritesOnCallerBuffer
        ? derivean::simulation::time::resolveSynchronizedSimulationClock(
              resources.preRecordPlanetClock, resources.preRecordPlanetElapsedSeconds
          )
        : derivean::simulation::time::resolveSynchronizedSimulationClock(
              resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
          );
    const std::uint64_t residentStepCount = hasUnsubmittedWritesOnCallerBuffer
        ? resources.preRecordPlanetStepCount
        : resources.gpuPlanetCommittedStepCount;
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    }

    const std::uint64_t syncGeneration = resources.nextPlanetReadbackGeneration++;
    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer, never
    // with metadata from unsubmitted compute passes recorded on an open command buffer (#87).
    applyPlanetSnapshotToWorldState(
        resources,
        worldState,
        resources.planetReadbackScratch,
        resources.planetMantleLayerReadbackScratch,
        residentElapsedClock,
        residentStepCount
    );
    resources.publishedPlanetReadbackGeneration = syncGeneration;
    return true;
}

} // namespace derivean::render::simulation
