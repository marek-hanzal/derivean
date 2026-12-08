#include "SurfaceShiftDepthTests.hpp"

#include "GpuContractTestHelpers.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>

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

bool submitShift(
    renderer::GpuSimulationResources& resources,
    double eastwardShiftMeters,
    const glm::vec4& fallback,
    double waterEnthalpyKelvin
) {
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!renderer::dispatchSurfaceShift(commandBuffer, resources, eastwardShiftMeters, 0.0, fallback,
            waterEnthalpyKelvin, thermalColumnDepthMeters)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    return completed;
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
    return passes;
}

} // namespace derivean::application::test
