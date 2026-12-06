#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyMixedPhaseBoundaryCouplingConservation77(const render::device::GraphicsDevice& graphicsDevice) {
    using derivean::simulation::material::MaterialIdentifier;
    using derivean::simulation::material::computeGpuMaterialTableIndex;
    using derivean::simulation::material::makeMoltenMaterial;

    const MaterialIdentifier moltenPeridotite = makeMoltenMaterial(MaterialIdentifier::Peridotite);
    const float moltenSlot = static_cast<float>(computeGpuMaterialTableIndex(moltenPeridotite));
    const float solidSlot = static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Peridotite));
    const float moltenTheta = static_cast<float>(
        derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(2250.0, moltenPeridotite)
    );
    const float solidTheta = static_cast<float>(
        derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(1000.0, moltenPeridotite)
    );

    auto buildCenteredMixedFixture = [&](float coveredDomain1DepthMeters) {
        std::vector<engine::gpu::GpuSurfaceCellState> fixture(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    const bool isMolten =
                        (domainIndex == 0U) ||
                        (domainIndex == 1U && east >= 224U && east < 288U && north >= 224U && north < 288U);
                    const float depth = (domainIndex == 1U && isMolten) ? coveredDomain1DepthMeters : refDepth;
                    const float temp = isMolten ? 2250.0f : 1000.0f;
                    const float theta = isMolten ? moltenTheta : solidTheta;
                    const float solid = isMolten ? 0.0f : 1.0f;
                    const float slot = isMolten ? moltenSlot : solidSlot;
                    fixture[flatSurfaceIndex(domainIndex, east, north)] = engine::gpu::GpuSurfaceCellState{
                        depth, 0.0f, 0.0f, temp, depth * theta, 0.0f, 0.0f, solid, 0.0f, slot, 0.0f, 0.0f
                    };
                }
            }
        }
        return fixture;
    };

    auto integrateDomain0Totals = [](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                     double& outVolume,
                                     double& outEnthalpy) {
        outVolume = 0.0;
        outEnthalpy = 0.0;
        const double cellArea =
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0]) *
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0]);
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            outVolume += static_cast<double>(states[idx].fluidDepthMeters) * cellArea;
            outEnthalpy += static_cast<double>(states[idx].depthTemperatureProduct) * cellArea;
        }
    };

    auto runCouplingFixture = [&](const char* label,
                                  const std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
                                  bool expectZeroFineExchange,
                                  std::vector<engine::gpu::GpuSurfaceCellState>& outAfterStates) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(77ULL);
        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world) || !engine.uploadSurfaceStatesBlocking(initialStates)) {
            engine.shutdown();
            return false;
        }
        SDL_GPUCommandBuffer* coupleCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchTwoWaySurfaceCoupling(coupleCmd);
        SDL_SubmitGPUCommandBuffer(coupleCmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool downloaded = engine.downloadActiveSurfaceStates(outAfterStates);
        engine.shutdown();
        if (!downloaded) {
            return false;
        }

        double fineVolBefore = 0.0, fineEnthBefore = 0.0;
        double fineVolAfter = 0.0, fineEnthAfter = 0.0;
        integrateDomain0Totals(initialStates, fineVolBefore, fineEnthBefore);
        integrateDomain0Totals(outAfterStates, fineVolAfter, fineEnthAfter);
        const double fineDeltaV = fineVolAfter - fineVolBefore;
        const double fineDeltaH = fineEnthAfter - fineEnthBefore;

        const CompositePhysicalBudget beforeBudget = integrateCompositeNonOverlappingBudget(initialStates);
        const CompositePhysicalBudget afterBudget = integrateCompositeNonOverlappingBudget(outAfterStates);
        const double compositeDeltaV = afterBudget.volumeCubicMeters - beforeBudget.volumeCubicMeters;
        const double compositeDeltaH = afterBudget.enthalpyKelvinCubicMeters - beforeBudget.enthalpyKelvinCubicMeters;

        if (expectZeroFineExchange) {
            if (std::abs(fineDeltaV) > 1.0e-6 || std::abs(compositeDeltaV) > 1.0e-6 || std::abs(compositeDeltaH) > 1.0e-3) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s): fineDeltaV=%+.6f compositeDeltaV=%+.6f compositeDeltaH=%+.4f\n",
                    label, fineDeltaV, compositeDeltaV, compositeDeltaH
                );
                return false;
            }
            return true;
        }

        if (std::abs(fineDeltaV) < 1.0e-4) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 %s): expected non-zero fine exchange, got %+.6e m^3\n", label, fineDeltaV);
            return false;
        }
        // Assert conservation strictly against the local exchange magnitude (NOT diluted by Domain 3's total volume).
        const double localRelVolErr = std::abs(compositeDeltaV) / std::abs(fineDeltaV);
        const double localRelEnthErr = std::abs(compositeDeltaH) / std::max(std::abs(fineDeltaH), 1.0);
        if (localRelVolErr > 1.0e-4 || localRelEnthErr > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#77 %s): fineDeltaV=%+.6f m^3 compositeDeltaV=%+.6f m^3 (localRel=%.3e) | fineDeltaH=%+.2f compositeDeltaH=%+.4f (localRel=%.3e)\n",
                label, fineDeltaV, compositeDeltaV, localRelVolErr, fineDeltaH, compositeDeltaH, localRelEnthErr
            );
            return false;
        }

        // Verify every initially locked exposed cell stayed strictly unchanged.
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                        continue;
                    }
                    const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                    if (initialStates[idx].solidFraction >= 0.60f &&
                        std::abs(outAfterStates[idx].fluidDepthMeters - initialStates[idx].fluidDepthMeters) > 0.0f) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#77 %s): locked cell D%u(%u,%u) moved from %.6f to %.6f m\n",
                            label, domainIndex, east, north,
                            initialStates[idx].fluidDepthMeters, outAfterStates[idx].fluidDepthMeters
                        );
                        return false;
                    }
                }
            }
        }
        return true;
    };

    // 1. Sealed solid ring around molten interior -> exact zero exchange and zero composite drift.
    {
        const auto sealedFixture = buildCenteredMixedFixture(17.0f);
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("sealed-frozen-ring", sealedFixture, true, afterStates)) {
            return false;
        }
    }

    // 2. Partially open ring with severely unequal donor capacities (#77 review exact fixture):
    //    Domain 1 (223,256) molten 3.20001 m (0.00001 m headroom) and (288,256) molten 20 m (16.8 m headroom).
    {
        auto unequalFixture = buildCenteredMixedFixture(25.0f);
        auto setMoltenRingCell = [&](std::uint32_t east, std::uint32_t north, float depth) {
            unequalFixture[flatSurfaceIndex(1U, east, north)] = engine::gpu::GpuSurfaceCellState{
                depth, 0.0f, 0.0f, 2250.0f, depth * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
            };
        };
        setMoltenRingCell(223U, 256U, 3.20001f);
        setMoltenRingCell(288U, 256U, 20.0f);

        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("partially-open-unequal-donors", unequalFixture, false, afterStates)) {
            return false;
        }
        const float shallowAfter = afterStates[flatSurfaceIndex(1U, 223U, 256U)].fluidDepthMeters;
        const float deepAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].fluidDepthMeters;
        const CompositePhysicalBudget beforeUnequal = integrateCompositeNonOverlappingBudget(unequalFixture);
        const CompositePhysicalBudget afterUnequal = integrateCompositeNonOverlappingBudget(afterStates);
        double fBeforeV = 0.0, fBeforeH = 0.0, fAfterV = 0.0, fAfterH = 0.0;
        integrateDomain0Totals(unequalFixture, fBeforeV, fBeforeH);
        integrateDomain0Totals(afterStates, fAfterV, fAfterH);
        std::printf(
            "[test-gpu] #77 partially-open unequal donors: fineDeltaV=%+.6f m^3 compositeDeltaV=%+.3e m^3 (localRel=%.3e) shallow=%.6f m deep=%.6f m\n",
            fAfterV - fBeforeV,
            afterUnequal.volumeCubicMeters - beforeUnequal.volumeCubicMeters,
            std::abs(afterUnequal.volumeCubicMeters - beforeUnequal.volumeCubicMeters) / std::abs(fAfterV - fBeforeV),
            shallowAfter,
            deepAfter
        );
        if (shallowAfter < 3.2f || deepAfter < 3.2f || deepAfter >= 20.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#77 unequal-donors depths): shallow=%.6f m deep=%.6f m\n",
                shallowAfter, deepAfter
            );
            return false;
        }
    }

    // 3. Single shallow open donor at (288,256) with only 0.01 m headroom (3.21 m) -> capped fine draw, exact local closure.
    {
        auto shallowOnlyFixture = buildCenteredMixedFixture(25.0f);
        shallowOnlyFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            3.21f, 0.0f, 0.0f, 2250.0f, 3.21f * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("single-shallow-donor", shallowOnlyFixture, false, afterStates)) {
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
