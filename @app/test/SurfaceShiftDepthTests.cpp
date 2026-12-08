// Cohesive GPU surface-shift depth, dry material and boundary ledger regressions sharing one fixture (315 lines).
#include "SurfaceShiftDepthTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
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
    return verifyShiftedBoundaryEnthalpy(resources.state) && passes;
}

} // namespace derivean::application::test
