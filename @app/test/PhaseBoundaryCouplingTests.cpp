// Cohesive GPU contract test suite for #77 mixed melt/crust AMR coupling and reflux conservation across unequal donors and receivers (344 lines).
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
                                  double configuredMaxTempKelvin,
                                  bool expectZeroVolumeExchange,
                                  bool expectZeroEnthalpyExchange,
                                  std::vector<engine::gpu::GpuSurfaceCellState>& outAfterStates) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(77ULL);
        world.planetConfiguration.maximumTemperatureKelvin = configuredMaxTempKelvin;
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

        // Integrate exact cell-by-cell exposed composite deltas to avoid FP64 cancellation against Domain 3's ~2.75e14 K*m^3 total.
        double compositeDeltaV = 0.0;
        double compositeDeltaH = 0.0;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double cellArea = spacing * spacing;
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                        continue;
                    }
                    const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                    compositeDeltaV +=
                        (static_cast<double>(outAfterStates[idx].fluidDepthMeters) -
                         static_cast<double>(initialStates[idx].fluidDepthMeters)) *
                        cellArea;
                    compositeDeltaH +=
                        (static_cast<double>(outAfterStates[idx].depthTemperatureProduct) -
                         static_cast<double>(initialStates[idx].depthTemperatureProduct)) *
                        cellArea;
                }
            }
        }

        if (expectZeroVolumeExchange) {
            if (std::abs(fineDeltaV) > 1.0e-5 || std::abs(compositeDeltaV) > 1.0e-5) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s zero-vol): fineDeltaV=%+.6f compositeDeltaV=%+.6f\n",
                    label, fineDeltaV, compositeDeltaV
                );
                return false;
            }
        } else {
            if (std::abs(fineDeltaV) < 1.0e-4) {
                std::fprintf(stderr, "[test-gpu] FAILED (#77 %s): expected non-zero fine volume exchange, got %+.6e m^3\n", label, fineDeltaV);
                return false;
            }
            const double localRelVolErr = std::abs(compositeDeltaV) / std::abs(fineDeltaV);
            if (localRelVolErr > 1.0e-4) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s vol): fineDeltaV=%+.6f m^3 compositeDeltaV=%+.6f m^3 (localRel=%.3e)\n",
                    label, fineDeltaV, compositeDeltaV, localRelVolErr
                );
                return false;
            }
        }

        if (expectZeroEnthalpyExchange) {
            if (std::abs(fineDeltaH) > 1.0e-2 || std::abs(compositeDeltaH) > 1.0e-2) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s zero-enth): fineDeltaH=%+.4f compositeDeltaH=%+.4f\n",
                    label, fineDeltaH, compositeDeltaH
                );
                return false;
            }
        } else {
            if (std::abs(fineDeltaH) < 1.0e-2) {
                std::fprintf(stderr, "[test-gpu] FAILED (#77 %s): expected non-zero fine enthalpy exchange, got %+.6e K*m^3\n", label, fineDeltaH);
                return false;
            }
            const double localRelEnthErr = std::abs(compositeDeltaH) / std::abs(fineDeltaH);
            if (localRelEnthErr > 1.0e-4) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s enth): fineDeltaH=%+.4f compositeDeltaH=%+.4f (localRel=%.3e)\n",
                    label, fineDeltaH, compositeDeltaH, localRelEnthErr
                );
                return false;
            }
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
        if (!runCouplingFixture("sealed-frozen-ring", sealedFixture, 3200.0, true, true, afterStates)) {
            return false;
        }
    }

    // 2. Partially open ring with severely unequal donor capacities (#77 review):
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
        if (!runCouplingFixture("partially-open-unequal-donors", unequalFixture, 3200.0, false, false, afterStates)) {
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
        if (shallowAfter < 2.4f || deepAfter < 2.4f || deepAfter >= 20.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#77 unequal-donors depths): shallow=%.6f m deep=%.6f m\n",
                shallowAfter, deepAfter
            );
            return false;
        }
    }

    // 3. Single shallow open donor at (288,256) with 2.41 m depth (0.01 m above 2.4 m floor).
    {
        auto shallowOnlyFixture = buildCenteredMixedFixture(25.0f);
        shallowOnlyFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            2.41f, 0.0f, 0.0f, 2250.0f, 2.41f * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("single-shallow-donor", shallowOnlyFixture, 3200.0, false, false, afterStates)) {
            return false;
        }
    }

    // 4. Shallow receiver below old 3.2 m reflux floor (#77 review):
    //    Domain 0 molten 4 m, covered Domain 1 molten 16 m, exposed solid except (288,256) at 2.5 m ->
    //    fine loses ~0.373 m^3, receiver grows to ~2.873 m (NOT lifted to 3.2 m), composite dV == 0.
    {
        auto shallowReceiverFixture = buildCenteredMixedFixture(16.0f);
        shallowReceiverFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            2.5f, 0.0f, 0.0f, 2250.0f, 2.5f * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("shallow-receiver-2.5m", shallowReceiverFixture, 3200.0, false, false, afterStates)) {
            return false;
        }
        const float receiverAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].fluidDepthMeters;
        std::printf("[test-gpu] #77 shallow receiver 2.5m: receiverAfter=%.6f m\n", receiverAfter);
        if (receiverAfter <= 2.5f || receiverAfter >= 3.1f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 shallow-receiver-2.5m): receiverAfter=%.6f m\n", receiverAfter);
            return false;
        }
    }

    // 5. Heat-only near-cap receiver (#77 review):
    //    cap = 3400 K, Domain 0 molten 3200 K / 4 m, covered Domain 1 molten 2250 K / 16 m,
    //    exposed solid except (288,256) molten 3399.95 K / 16 m (0.80 K*m^3 headroom).
    {
        auto heatCapFixture = buildCenteredMixedFixture(16.0f);
        const float hot3200Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3200.0, moltenPeridotite)
        );
        const float near3400Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3399.95, moltenPeridotite)
        );
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            heatCapFixture[idx].temperatureKelvin = 3200.0f;
            heatCapFixture[idx].depthTemperatureProduct = heatCapFixture[idx].fluidDepthMeters * hot3200Theta;
        }
        heatCapFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            16.0f, 0.0f, 0.0f, 3399.95f, 16.0f * near3400Theta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("heat-only-near-cap-3400K", heatCapFixture, 3400.0, true, false, afterStates)) {
            return false;
        }
        const float receiverTempAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].temperatureKelvin;
        std::printf("[test-gpu] #77 heat-only near-cap 3400K: receiverTempAfter=%.5f K\n", receiverTempAfter);
        if (receiverTempAfter < 3399.95f || receiverTempAfter > 3400.001f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 heat-only-near-cap): T=%.4f K\n", receiverTempAfter);
            return false;
        }
    }

    // 6. Heat-only at-cap receiver (#77 review):
    //    default 3200 K cap, Domain 0 3200 K / 32 m, covered Domain 1 2000 K / 44 m, (288,256) 3200 K / 44 m ->
    //    zero receiver headroom -> exact zero unbacked heat loss.
    {
        auto atCapFixture = buildCenteredMixedFixture(44.0f);
        const float hot3200Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3200.0, moltenPeridotite)
        );
        const float hot2000Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(2000.0, moltenPeridotite)
        );
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            atCapFixture[idx].fluidDepthMeters = 32.0f;
            atCapFixture[idx].temperatureKelvin = 3200.0f;
            atCapFixture[idx].depthTemperatureProduct = 32.0f * hot3200Theta;
        }
        for (std::uint32_t north = 224U; north < 288U; ++north) {
            for (std::uint32_t east = 224U; east < 288U; ++east) {
                auto& cell = atCapFixture[flatSurfaceIndex(1U, east, north)];
                cell.fluidDepthMeters = 44.0f;
                cell.temperatureKelvin = 2000.0f;
                cell.depthTemperatureProduct = 44.0f * hot2000Theta;
            }
        }
        atCapFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            44.0f, 0.0f, 0.0f, 3200.0f, 44.0f * hot3200Theta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("heat-only-at-cap-3200K", atCapFixture, 3200.0, true, true, afterStates)) {
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
