// Cohesive GPU surface-shift depth, dry material and boundary ledger regressions sharing one fixture (589 lines).
#include "SurfaceShiftDepthTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/type/SurfaceShiftUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

namespace renderer = render::simulation;
namespace material = simulation::material;
namespace surface = engine::gpu;

constexpr float waterTemperatureKelvin = 290.0f;
constexpr float bedrockElevationMeters = 3.75f;
constexpr float thermalColumnDepthMeters = 4.0f;

struct ScopedShiftResources {
    renderer::GpuSimulationResources state{};

    ~ScopedShiftResources() {
        renderer::releaseGpuSimulationResources(state);
    }
};

struct ShiftDepthFixture {
    const char* description;
    std::uint32_t inspectedDomain;
    float depthAnomalyMeters;
    float initialDepthMeters;
    float incomingDepthMeters;
    double shiftMeters;
    bool verifyDrySubstrate = false;
};

bool submitShiftAndWait(const renderer::GpuSimulationResources& resources, SDL_GPUCommandBuffer* commandBuffer) {
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    return completed;
}

bool submitShift(
    renderer::GpuSimulationResources& resources,
    double eastwardShiftMeters,
    const glm::vec4& fallback,
    double waterEnthalpyKelvin,
    const surface::SurfacePlanetSpatialPatch* planetaryPatch = nullptr
) {
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!renderer::dispatchSurfaceShift(commandBuffer, resources, eastwardShiftMeters, 0.0, fallback,
            waterEnthalpyKelvin, thermalColumnDepthMeters, planetaryPatch)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    return submitShiftAndWait(resources, commandBuffer);
}

bool verifyShiftDepthFixture(renderer::GpuSimulationResources& resources, const ShiftDepthFixture& fixture) {
    const float waterMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)
    );
    const double waterEnthalpyKelvin = material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, material::MaterialIdentifier::Water
    );
    std::vector<surface::GpuSurfaceCellState> states(surface::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0U; domain < surface::gpuSurfaceDomainCount; ++domain) {
        surface::GpuSurfaceCellState column{};
        column.fluidDepthMeters = domain == fixture.inspectedDomain
            ? fixture.initialDepthMeters
            : std::max(0.0f, surface::gpuSurfaceDomainReferenceDepthMeters[domain] + fixture.depthAnomalyMeters);
        column.temperatureKelvin = waterTemperatureKelvin;
        column.bedrockElevationMeters = bedrockElevationMeters;
        column.gpuMaterialIndex = waterMaterialIndex;
        column.thermodynamicMaterialIndex = waterMaterialIndex;
        column.thermalColumnDepthMeters = thermalColumnDepthMeters;
        const double columnEnthalpy = static_cast<double>(column.fluidDepthMeters) * waterEnthalpyKelvin;
        column.depthTemperatureProduct = static_cast<float>(columnEnthalpy);
        column.depthTemperatureProductLow = static_cast<float>(columnEnthalpy - column.depthTemperatureProduct);
        std::fill_n(states.begin() + static_cast<std::ptrdiff_t>(flatSurfaceIndex(domain, 0U, 0U)),
            surface::gpuSurfaceCellsPerDomain, column);
    }
    std::array<renderer::SurfaceDomainLedgerEntry, surface::gpuSurfaceDomainCount> ledger{};
    if (!renderer::uploadActiveSurfaceStatesBlocking(resources, states) ||
        !renderer::uploadSurfaceBoundaryLedgerBlocking(resources, ledger)) {
        return false;
    }

    const std::uint32_t domain = fixture.inspectedDomain;
    const auto initialBudgets = integrateSurfaceBudgets(states);
    const double spacingMeters = surface::gpuSurfaceDomainSpacingMeters[domain];
    const double stripAreaSquareMeters = fixture.shiftMeters * spacingMeters * surface::gpuSurfaceDomainDimension;
    const double expectedVolumeChangeCubicMeters =
        (fixture.incomingDepthMeters - fixture.initialDepthMeters) * stripAreaSquareMeters;
    const double expectedEnthalpyChange = expectedVolumeChangeCubicMeters * waterEnthalpyKelvin;
    // The shift reduces each workgroup in float before the boundary ledger accumulates the result.
    const double enthalpyBudgetTolerance = std::max(0.1, std::abs(expectedEnthalpyChange) * 2.0e-7);
    const glm::vec4 fallback{fixture.depthAnomalyMeters, waterTemperatureKelvin, waterMaterialIndex, bedrockElevationMeters};
    bool allShiftsPassed = true;
    for (const double signedShiftMeters : {fixture.shiftMeters, -fixture.shiftMeters}) {
        if (!submitShift(resources, signedShiftMeters, fallback, waterEnthalpyKelvin) ||
            !renderer::downloadActiveSurfaceStates(resources, states) ||
            !renderer::downloadSurfaceBoundaryLedger(resources, ledger)) {
            return false;
        }
        const std::uint32_t exposedEast = signedShiftMeters > 0.0 ? surface::gpuSurfaceDomainDimension - 1U : 0U;
        const auto& column = states[flatSurfaceIndex(domain, exposedEast, surface::gpuSurfaceDomainHalfDimension)];
        const double columnEnthalpy = static_cast<double>(column.depthTemperatureProduct) + column.depthTemperatureProductLow;
        const auto budgets = integrateSurfaceBudgets(states);
        const double measuredVolumeChange = budgets.volumeCubicMeters[domain] - initialBudgets.volumeCubicMeters[domain];
        const double measuredEnthalpyChange =
            budgets.enthalpyKelvinCubicMeters[domain] - initialBudgets.enthalpyKelvinCubicMeters[domain];
        const double ledgerVolume = renderer::readSurfaceBoundaryVolumeCubicMeters(ledger[domain]);
        const double ledgerEnthalpy = renderer::readSurfaceBoundaryEnthalpyKelvinCubicMeters(ledger[domain]);
        const bool columnMatches = fixture.incomingDepthMeters == 0.0f
            ? column.fluidDepthMeters == 0.0f && columnEnthalpy == 0.0
            : std::abs(column.fluidDepthMeters - fixture.incomingDepthMeters) <= 1.0e-5 &&
              std::abs(columnEnthalpy - fixture.incomingDepthMeters * waterEnthalpyKelvin) <= 1.0e-4;
        const bool drySubstrateMatches =
            std::abs(column.temperatureKelvin - waterTemperatureKelvin) <= 1.0e-4 &&
            column.solidFraction == 0.0f &&
            column.gpuMaterialIndex == waterMaterialIndex &&
            column.thermodynamicMaterialIndex == waterMaterialIndex &&
            column.depthTemperatureProduct == 0.0f && column.depthTemperatureProductLow == 0.0f &&
            std::abs(column.bedrockElevationMeters - bedrockElevationMeters) <= 1.0e-5f &&
            std::abs(column.thermalColumnDepthMeters - thermalColumnDepthMeters) <= 1.0e-5f;
        // Each leg replaces one strip. The return discards the previously reconstructed strip, so
        // the round trip retains one strip of net change even when the incoming water is deeper.
        const bool passes =
            columnMatches &&
            (!fixture.verifyDrySubstrate || drySubstrateMatches) &&
            column.momentumEastMetersSquaredPerSecond == 0.0f && column.momentumNorthMetersSquaredPerSecond == 0.0f &&
            std::abs(measuredVolumeChange - expectedVolumeChangeCubicMeters) <= 1.0e-4 &&
            std::abs(ledgerVolume - expectedVolumeChangeCubicMeters) <= 1.0e-4 &&
            std::abs(measuredEnthalpyChange - expectedEnthalpyChange) <= enthalpyBudgetTolerance &&
            std::abs(ledgerEnthalpy - expectedEnthalpyChange) <= enthalpyBudgetTolerance;
        std::fprintf(passes ? stdout : stderr,
            "[test-gpu] #169 %s shift %+.0f m: depth %.6f m (expected %.6f), "
            "volume %+.6f/ledger %+.6f/expected %+.6f m^3, "
            "enthalpy %+.6f/ledger %+.6f/expected %+.6f K m^3 (%s)\n",
            fixture.description, signedShiftMeters, column.fluidDepthMeters, fixture.incomingDepthMeters,
            measuredVolumeChange, ledgerVolume, expectedVolumeChangeCubicMeters,
            measuredEnthalpyChange, ledgerEnthalpy, expectedEnthalpyChange, passes ? "PASS" : "FAIL");
        if (fixture.verifyDrySubstrate) {
            std::fprintf(drySubstrateMatches ? stdout : stderr,
                "[test-gpu] #333 dry D1 substrate after shift %+.0f m: temperature %.4f K, solid fraction %.3f, "
                "material %.0f/%.0f (%s)\n",
                signedShiftMeters, column.temperatureKelvin, column.solidFraction, column.gpuMaterialIndex,
                waterMaterialIndex, drySubstrateMatches ? "PASS" : "FAIL");
        }
        allShiftsPassed = allShiftsPassed && passes;
    }
    return allShiftsPassed;
}

bool verifyColdWaterShift(
    renderer::GpuSimulationResources& resources,
    engine::world::SimulationWorldState& world
) {
    using material::MaterialIdentifier;
    constexpr float coldWaterTemperatureKelvin = 250.0f;
    constexpr double eastwardShiftMeters = 1.0;
    constexpr auto centerIndex = surface::gpuSurfaceDomainHalfDimension;
    constexpr auto dimension = surface::gpuSurfaceDomainDimension;
    constexpr auto firstExposedColumn = dimension -
        static_cast<std::uint32_t>(eastwardShiftMeters / surface::gpuSurfaceDomainSpacingMeters[0]);
    // The first exposed D0 center is at 32.0625 m in the old frame. Its D1 samples are centered at
    // 31.5 m (wet) and 32.5 m (dry), so the dry bedrock is the nearest material and 7/16 of the depth is wet.
    constexpr auto wetParentColumn = centerIndex + 31U;
    constexpr float wetParentDepthMeters = 32.0f;
    constexpr float wetChildDepthMeters = wetParentDepthMeters * (7.0f / 16.0f) -
        (surface::gpuSurfaceDomainReferenceDepthMeters[1] - surface::gpuSurfaceDomainReferenceDepthMeters[0]);
    const auto materialSlot = [](MaterialIdentifier identifier) {
        return static_cast<float>(material::computeGpuMaterialTableIndex(identifier));
    };
    const float waterSlot = materialSlot(MaterialIdentifier::Water);
    const float iceSlot = materialSlot(MaterialIdentifier::Ice);
    const double waterEnthalpyKelvin = material::computeSpecificEnthalpyEquivalentKelvin(
        coldWaterTemperatureKelvin, MaterialIdentifier::Water
    );
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = coldWaterTemperatureKelvin;
    configuration.minimumTemperatureKelvin = coldWaterTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    engine::world::resetSimulationWorld(world);
    const auto patch = surface::sampleSurfacePlanetSpatialPatch(
        world.planetGrid, configuration, world.currentPlanetState, world.surfaceAnchor
    );
    if (!patch.hasSpatialSamples) {
        return false;
    }

    surface::GpuSurfaceCellState dryBedrock{};
    dryBedrock.fluidDepthMeters = 0.0f;
    dryBedrock.depthTemperatureProduct = 0.0f;
    dryBedrock.temperatureKelvin = coldWaterTemperatureKelvin;
    dryBedrock.bedrockElevationMeters = bedrockElevationMeters;
    dryBedrock.solidFraction = 1.0f;
    dryBedrock.gpuMaterialIndex = materialSlot(MaterialIdentifier::Bedrock);
    dryBedrock.thermodynamicMaterialIndex = waterSlot;
    dryBedrock.thermalColumnDepthMeters = thermalColumnDepthMeters;
    auto iceColumn = dryBedrock;
    iceColumn.fluidDepthMeters = wetParentDepthMeters;
    iceColumn.gpuMaterialIndex = iceSlot;
    const double wetParentEnthalpy = wetParentDepthMeters * waterEnthalpyKelvin;
    iceColumn.depthTemperatureProduct = static_cast<float>(wetParentEnthalpy);
    iceColumn.depthTemperatureProductLow = static_cast<float>(
        wetParentEnthalpy - static_cast<double>(iceColumn.depthTemperatureProduct)
    );

    struct ColdWaterShiftCase {
        const char* description;
        bool wetParent;
        const surface::SurfacePlanetSpatialPatch* patch;
    };
    const std::array cases{
        ColdWaterShiftCase{"mixed shore without patch", true, nullptr},
        ColdWaterShiftCase{"mixed shore with matching water patch", true, &patch},
        ColdWaterShiftCase{"all-dry parent with matching water patch", false, &patch},
    };
    const glm::vec4 fallback{0.0f, coldWaterTemperatureKelvin, waterSlot, bedrockElevationMeters};
    std::vector<surface::GpuSurfaceCellState> states(surface::gpuSurfaceTotalCellCount);
    bool allCasesPassed = true;
    for (const auto& testCase : cases) {
        resources.domainShiftRemainderEastMeters.fill(0.0);
        resources.domainShiftRemainderNorthMeters.fill(0.0);
        std::fill(states.begin(), states.end(), dryBedrock);
        if (testCase.wetParent) {
            for (std::uint32_t north = 0U; north < dimension; ++north) {
                states[flatSurfaceIndex(1U, wetParentColumn, north)] = iceColumn;
            }
        }
        if (!renderer::uploadActiveSurfaceStatesBlocking(resources, states) ||
            !renderer::uploadSurfaceBoundaryLedgerBlocking(resources, {}) ||
            !submitShift(resources, eastwardShiftMeters, fallback, waterEnthalpyKelvin, testCase.patch) ||
            !renderer::downloadActiveSurfaceStates(resources, states)) {
            return false;
        }
        const auto& column = states[flatSurfaceIndex(0U, firstExposedColumn, centerIndex)];
        const float expectedDepth = testCase.wetParent ? wetChildDepthMeters : 0.0f;
        const double enthalpy = static_cast<double>(column.depthTemperatureProduct) + column.depthTemperatureProductLow;
        const bool passed = column.gpuMaterialIndex == iceSlot && column.thermodynamicMaterialIndex == waterSlot &&
            std::abs(column.fluidDepthMeters - expectedDepth) < 1.0e-5f && column.solidFraction == 1.0f &&
            std::abs(column.temperatureKelvin - coldWaterTemperatureKelvin) < 0.001f &&
            std::abs(enthalpy - expectedDepth * waterEnthalpyKelvin) < 0.001;
        std::fprintf(passed ? stdout : stderr,
            "[test-gpu] #358 %s: depth %.5f/%.5f m, material %.0f/%.0f, parent %.0f/%.0f, "
            "temperature %.5f K, solid %.3f, enthalpy %.6f K m (%s)\n",
            testCase.description, column.fluidDepthMeters, expectedDepth, column.gpuMaterialIndex, iceSlot,
            column.thermodynamicMaterialIndex, waterSlot, column.temperatureKelvin, column.solidFraction, enthalpy,
            passed ? "PASS" : "FAIL");
        allCasesPassed &= passed;
    }
    return allCasesPassed;
}

bool submitShiftWithEqualReferenceDepths(renderer::GpuSimulationResources& resources, double eastwardShiftMeters) {
    // The production reference-depth difference makes a child of a submillimeter parent dry.
    // Equal reference depths isolate the parent-to-child reconstruction with liquid in both columns.
    renderer::SurfaceShiftUniforms uniforms{};
    uniforms.domainReferenceDepthsMeters.x = 0.0f;
    uniforms.domainReferenceDepthsMeters.y = 0.0f;
    uniforms.shiftColumnsEastPerDomain.x =
        static_cast<int>(eastwardShiftMeters / surface::gpuSurfaceDomainSpacingMeters[0]);
    const std::uint32_t outputIndex = renderer::selectWritableSurfaceBufferIndex(resources);
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    const SDL_GPUStorageBufferReadWriteBinding outputs[] = {
        {resources.surfaceCellStateBuffers[outputIndex], false},
        {resources.groupFluxScratchBuffer, false},
    };
    auto* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputs, 2U);
    if (pass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUBuffer* inputs[] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.materialTableBuffer,
        resources.surfacePlanetPatchBuffer,
    };
    SDL_BindGPUComputePipeline(pass, resources.surfaceFluidShiftPipeline);
    SDL_BindGPUComputeStorageBuffers(pass, 0U, inputs, 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    constexpr std::uint32_t shiftThreadGroupWidth = 8U;
    constexpr std::uint32_t groupsPerAxis = surface::gpuSurfaceDomainDimension / shiftThreadGroupWidth;
    SDL_DispatchGPUCompute(pass, groupsPerAxis, groupsPerAxis, 1U);
    SDL_EndGPUComputePass(pass);
    if (!submitShiftAndWait(resources, commandBuffer)) {
        return false;
    }
    resources.activeSurfaceBufferIndex = outputIndex;
    return true;
}

bool verifyShallowFilmShift(
    renderer::GpuSimulationResources& resources,
    engine::world::SimulationWorldState& world
) {
    constexpr float filmDepthMeters = 0.0001f;
    constexpr double eastwardShiftMeters = 1.0;
    constexpr float eastVelocityMetersPerSecond = 1.0f;
    constexpr float northVelocityMetersPerSecond = -0.5f;
    const float waterMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)
    );
    const double waterEnthalpyKelvin = material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, material::MaterialIdentifier::Water
    );
    surface::GpuSurfaceCellState film{};
    film.fluidDepthMeters = filmDepthMeters;
    film.momentumEastMetersSquaredPerSecond = filmDepthMeters * eastVelocityMetersPerSecond;
    film.momentumNorthMetersSquaredPerSecond = filmDepthMeters * northVelocityMetersPerSecond;
    film.temperatureKelvin = waterTemperatureKelvin;
    film.gpuMaterialIndex = waterMaterialIndex;
    film.thermodynamicMaterialIndex = waterMaterialIndex;
    film.bedrockElevationMeters = bedrockElevationMeters;
    film.thermalColumnDepthMeters = thermalColumnDepthMeters;
    const double filmEnthalpyKelvinMeters = filmDepthMeters * waterEnthalpyKelvin;
    film.depthTemperatureProduct = static_cast<float>(filmEnthalpyKelvinMeters);
    film.depthTemperatureProductLow = static_cast<float>(filmEnthalpyKelvinMeters - film.depthTemperatureProduct);
    auto dry = film;
    dry.fluidDepthMeters = 0.0f;
    dry.momentumEastMetersSquaredPerSecond = 0.0f;
    dry.momentumNorthMetersSquaredPerSecond = 0.0f;
    dry.depthTemperatureProduct = 0.0f;
    dry.depthTemperatureProductLow = 0.0f;
    std::vector<surface::GpuSurfaceCellState> states(surface::gpuSurfaceTotalCellCount, film);
    constexpr std::uint32_t coastalNorth = surface::gpuSurfaceDomainHalfDimension;
    constexpr std::uint32_t uniformNorth = coastalNorth + 8U;
    // At the last new D0 column and coastalNorth, D1 coordinates are (288 + 7/16, 255 + 9/16).
    // Only the southwest contributor is dry, with weight (9/16)*(7/16). The row 1 m farther north is all wet.
    constexpr double coastalWetWeight = 1.0 - 63.0 / 256.0;
    states[flatSurfaceIndex(1U, 288U, 255U)] = dry;
    const glm::vec4 fallback{0.0f, waterTemperatureKelvin, waterMaterialIndex, bedrockElevationMeters};
    // A uniform cooler planetary base makes the local film carry a known positive thermal anomaly.
    constexpr double baseTemperatureKelvin = 280.0;
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = baseTemperatureKelvin;
    configuration.minimumTemperatureKelvin = baseTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    engine::world::resetSimulationWorld(world);
    const auto patch = surface::sampleSurfacePlanetSpatialPatch(
        world.planetGrid, configuration, world.currentPlanetState, world.surfaceAnchor
    );
    if (!patch.hasSpatialSamples) {
        return false;
    }

    struct ShallowFilmShiftCase {
        const char* description;
        bool equalReferenceDepths;
        const surface::SurfacePlanetSpatialPatch* patch;
    };
    const std::array cases{
        ShallowFilmShiftCase{"production reference depths", false, nullptr},
        ShallowFilmShiftCase{"production reference depths with matching water patch", false, &patch},
        ShallowFilmShiftCase{"equal reference depths", true, nullptr},
    };
    const std::array<renderer::SurfaceDomainLedgerEntry, surface::gpuSurfaceDomainCount> ledger{};
    bool passes = true;
    for (const auto& testCase : cases) {
        resources.domainShiftRemainderEastMeters.fill(0.0);
        resources.domainShiftRemainderNorthMeters.fill(0.0);
        if (!renderer::uploadActiveSurfaceStatesBlocking(resources, states) ||
            !renderer::uploadSurfaceBoundaryLedgerBlocking(resources, ledger)) {
            return false;
        }
        const bool submitted = testCase.equalReferenceDepths
            ? submitShiftWithEqualReferenceDepths(resources, eastwardShiftMeters)
            : submitShift(resources, eastwardShiftMeters, fallback, waterEnthalpyKelvin, testCase.patch);
        std::vector<surface::GpuSurfaceCellState> shifted;
        if (!submitted || !renderer::downloadActiveSurfaceStates(resources, shifted)) {
            return false;
        }
        for (const std::uint32_t north : {uniformNorth, coastalNorth}) {
            const bool atShore = north == coastalNorth;
            const auto& column = shifted[flatSurfaceIndex(0U, surface::gpuSurfaceDomainDimension - 1U, north)];
            const double expectedDepthMeters = testCase.equalReferenceDepths
                ? filmDepthMeters * (atShore ? coastalWetWeight : 1.0)
                : 0.0;
            const double enthalpyKelvinMeters =
                static_cast<double>(column.depthTemperatureProduct) + column.depthTemperatureProductLow;
            const double eastVelocity = column.fluidDepthMeters > 0.0f
                ? column.momentumEastMetersSquaredPerSecond / column.fluidDepthMeters
                : 0.0;
            const double northVelocity = column.fluidDepthMeters > 0.0f
                ? column.momentumNorthMetersSquaredPerSecond / column.fluidDepthMeters
                : 0.0;
            // Allow rounding of the GPU interpolation and phase conversion; the dry depth is exact.
            const bool mobileStateMatches = testCase.equalReferenceDepths
                ? std::abs(column.fluidDepthMeters - expectedDepthMeters) <= 1.0e-10 &&
                  std::abs(enthalpyKelvinMeters - expectedDepthMeters * waterEnthalpyKelvin) <= 1.0e-8 &&
                  std::abs(eastVelocity - eastVelocityMetersPerSecond) <= 2.0e-6 &&
                  std::abs(northVelocity - northVelocityMetersPerSecond) <= 2.0e-6
                : column.fluidDepthMeters == 0.0f && enthalpyKelvinMeters == 0.0 &&
                  column.momentumEastMetersSquaredPerSecond == 0.0f &&
                  column.momentumNorthMetersSquaredPerSecond == 0.0f;
            const bool matches = mobileStateMatches && column.solidFraction == 0.0f &&
                column.gpuMaterialIndex == waterMaterialIndex && column.thermodynamicMaterialIndex == waterMaterialIndex &&
                std::abs(column.temperatureKelvin - waterTemperatureKelvin) <= 1.0e-4;
            std::fprintf(matches ? stdout : stderr,
                "[test-gpu] #356 %s, %s: depth %.9f m (expected %.9f), temperature %.5f K, "
                "solid fraction %.3f, material %.0f, velocity (%+.6f,%+.6f) m/s, enthalpy %.9f K m (%s)\n",
                testCase.description,
                atShore ? "dry southwest contributor" : "uniform film", column.fluidDepthMeters, expectedDepthMeters,
                column.temperatureKelvin, column.solidFraction, column.gpuMaterialIndex, eastVelocity, northVelocity,
                enthalpyKelvinMeters, matches ? "PASS" : "FAIL");
            passes = matches && passes;
        }
    }
    return passes;
}

bool verifyShiftedBoundaryEnthalpy(renderer::GpuSimulationResources& resources) {
    struct EnthalpyShiftFixture {
        std::uint32_t radiatingColumns;
        float columnResidual;
        float radiatedResidual;
        float geothermalResidual;
    };
    constexpr std::uint32_t domain = 0U;
    constexpr double spacingMeters = surface::gpuSurfaceDomainSpacingMeters[domain];
    constexpr double exposedStripAreaSquareMeters = spacingMeters * spacingMeters * surface::gpuSurfaceDomainDimension;
    constexpr float departingColumnEnthalpy = 1000.0f;
    constexpr float columnRadiatedEnthalpy = 1000.0f;
    constexpr float departingGeothermalEnthalpy = 1000.0f;
    constexpr float departingWaterDepthMeters = 4.0f;
    constexpr auto wideStripColumns = surface::gpuSurfaceDomainDimension - 1U;
    constexpr float subSpacingResidual = 1.0e-5f;
    constexpr std::array<EnthalpyShiftFixture, 4> fixtures = {{
        {wideStripColumns, 0.0f, 0.0f, 0.0f},
        {wideStripColumns, subSpacingResidual, subSpacingResidual, -subSpacingResidual},
        {wideStripColumns, subSpacingResidual, -subSpacingResidual, -subSpacingResidual},
        {1U, -subSpacingResidual, subSpacingResidual, subSpacingResidual},
    }};
    constexpr double ledgerToleranceKelvinCubicMeters = 1.0e-8;
    // The CPU witness subtracts two domain totals. The 512 fractional additions to a
    // running total below 2^22 can accumulate up to 2^-23 K m^3 of binary64 rounding.
    constexpr double stateToleranceKelvinCubicMeters = 2.0e-7;
    const float waterMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)
    );
    const double waterEnthalpyKelvin = material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, material::MaterialIdentifier::Water
    );
    const glm::vec4 fallback{0.0f, waterTemperatureKelvin, waterMaterialIndex, bedrockElevationMeters};
    // Choose an exactly reducible leading part so the witness isolates residual loss.
    const auto departingPhase = material::equilibratePhaseFromEnthalpy(
        departingColumnEnthalpy / departingWaterDepthMeters, material::MaterialIdentifier::Water
    );
    const float departingMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(departingPhase.effectiveMaterialIdentifier)
    );
    surface::GpuSurfaceCellState dryColumn{};
    dryColumn.temperatureKelvin = waterTemperatureKelvin;
    dryColumn.gpuMaterialIndex = waterMaterialIndex;
    dryColumn.thermodynamicMaterialIndex = waterMaterialIndex;
    dryColumn.bedrockElevationMeters = bedrockElevationMeters;
    std::vector<surface::GpuSurfaceCellState> states(surface::gpuSurfaceTotalCellCount);
    bool allCasesPassed = true;
    for (const auto& fixture : fixtures) {
        // The west strip leaves the domain and dry parents supply the incoming strip.
        // Keep the residual signs distinct across cases to detect swapped scratch channels.
        std::fill(states.begin(), states.end(), dryColumn);
        for (std::uint32_t north = 0; north < surface::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0; east < surface::gpuSurfaceDomainDimension; ++east) {
                auto& column = states[flatSurfaceIndex(domain, east, north)];
                column.cumulativeRadiatedDepthTemperature =
                    east < fixture.radiatingColumns ? columnRadiatedEnthalpy : 0.0f;
                if (east == 0U) {
                    column.fluidDepthMeters = departingWaterDepthMeters;
                    column.thermalColumnDepthMeters = departingWaterDepthMeters;
                    column.temperatureKelvin = static_cast<float>(departingPhase.temperatureKelvin);
                    column.solidFraction = static_cast<float>(departingPhase.solidFraction);
                    column.gpuMaterialIndex = departingMaterialIndex;
                    column.depthTemperatureProduct = departingColumnEnthalpy;
                    column.depthTemperatureProductLow = fixture.columnResidual;
                    column.cumulativeRadiatedDepthTemperatureLow = fixture.radiatedResidual;
                    column.cumulativeGeothermalDepthEnthalpyHigh = departingGeothermalEnthalpy;
                    column.cumulativeGeothermalDepthEnthalpyLow = fixture.geothermalResidual;
                }
            }
        }
        resources.domainShiftRemainderEastMeters.fill(0.0);
        resources.domainShiftRemainderNorthMeters.fill(0.0);
        std::array<renderer::SurfaceDomainLedgerEntry, surface::gpuSurfaceDomainCount> ledger{};
        const auto initialBudgets = integrateSurfaceBudgets(states);
        if (!renderer::uploadActiveSurfaceStatesBlocking(resources, states) ||
            !renderer::uploadSurfaceBoundaryLedgerBlocking(resources, ledger) ||
            !submitShift(resources, spacingMeters, fallback, waterEnthalpyKelvin) ||
            !renderer::downloadActiveSurfaceStates(resources, states) ||
            !renderer::downloadSurfaceBoundaryLedger(resources, ledger)) {
            return false;
        }
        const auto finalBudgets = integrateSurfaceBudgets(states);
        const auto verifyTransfer = [&](const char* quantity, double measured, double recorded,
                                        float departingLeadingPart, float departingResidual) {
            const double expected =
                -(static_cast<double>(departingLeadingPart) + departingResidual) * exposedStripAreaSquareMeters;
            const bool passes = std::abs(measured - expected) <= stateToleranceKelvinCubicMeters &&
                std::abs(recorded - expected) <= ledgerToleranceKelvinCubicMeters;
            std::fprintf(passes ? stdout : stderr,
                "[test-gpu] #357 %s, %u radiating columns, departing residual %+.5f K m: "
                "delta %+.9f/ledger %+.9f/expected %+.9f K m^3 (%s)\n",
                quantity, fixture.radiatingColumns, departingResidual, measured, recorded, expected, passes ? "PASS" : "FAIL");
            return passes;
        };
        const bool columnPasses = verifyTransfer("column",
            finalBudgets.enthalpyKelvinCubicMeters[domain] - initialBudgets.enthalpyKelvinCubicMeters[domain],
            renderer::readSurfaceBoundaryEnthalpyKelvinCubicMeters(ledger[domain]),
            departingColumnEnthalpy, fixture.columnResidual);
        const bool radiatedPasses = verifyTransfer("radiated",
            finalBudgets.radiatedEnthalpyKelvinCubicMeters[domain] - initialBudgets.radiatedEnthalpyKelvinCubicMeters[domain],
            renderer::readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(ledger[domain]),
            columnRadiatedEnthalpy, fixture.radiatedResidual);
        const bool geothermalPasses = verifyTransfer("geothermal",
            finalBudgets.geothermalEnthalpyKelvinCubicMeters[domain] - initialBudgets.geothermalEnthalpyKelvinCubicMeters[domain],
            renderer::readSurfaceShiftedGeothermalEnthalpyKelvinCubicMeters(ledger[domain]),
            departingGeothermalEnthalpy, fixture.geothermalResidual);
        const double expectedVolume = -departingWaterDepthMeters * exposedStripAreaSquareMeters;
        const bool passes = columnPasses && radiatedPasses && geothermalPasses &&
            finalBudgets.volumeCubicMeters[domain] - initialBudgets.volumeCubicMeters[domain] == expectedVolume &&
            renderer::readSurfaceBoundaryVolumeCubicMeters(ledger[domain]) == expectedVolume &&
            ledger[domain].accountingEventCount == 1.0f;
        allCasesPassed = allCasesPassed && passes;
    }
    return allCasesPassed;
}

} // namespace

bool verifySurfaceShiftDepth(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    ScopedShiftResources resources;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, world, resources.state)) {
        return false;
    }
    constexpr std::array<ShiftDepthFixture, 5> fixtures = {{
        {"parent shallows", 0U, -3.75f, 0.25f, 0.25f, 1.0},
        {"parent dry", 0U, -4.25f, 0.0f, 0.0f, 1.0},
        {"dry parent substrate", 0U, -16.25f, 0.0f, 0.0f, 1.0, true},
        {"fallback shallows", 3U, -255.75f, 0.125f, 0.25f, 64.0},
        {"fallback dry", 3U, -256.25f, 0.0f, 0.0f, 64.0},
    }};
    // Run every control so an early regression also reports the independent fallback behavior.
    bool passes = true;
    for (const auto& fixture : fixtures) {
        passes = verifyShiftDepthFixture(resources.state, fixture) && passes;
    }
    passes = verifyShiftedBoundaryEnthalpy(resources.state) && passes;
    passes = verifyColdWaterShift(resources.state, world) && passes;
    return verifyShallowFilmShift(resources.state, world) && passes;
}

} // namespace derivean::application::test
