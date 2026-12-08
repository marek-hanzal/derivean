// Local GPU halo and reflux fixtures verify paired transfers, anchor shifts, and isothermal wetting (314 lines).
#include "SurfaceLocalRefluxTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceCoupling.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace derivean::application::test {

namespace {

constexpr auto waterMaterial = simulation::material::MaterialIdentifier::Water;

engine::gpu::GpuSurfaceCellState makeWaterColumn(float depthMeters, float temperatureKelvin) {
    engine::gpu::GpuSurfaceCellState column{};
    column.fluidDepthMeters = depthMeters;
    column.temperatureKelvin = temperatureKelvin;
    const double depthEnthalpy = depthMeters *
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, waterMaterial);
    column.depthTemperatureProduct = static_cast<float>(depthEnthalpy);
    column.depthTemperatureProductLow = static_cast<float>(depthEnthalpy - column.depthTemperatureProduct);
    column.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    column.thermodynamicMaterialIndex = column.gpuMaterialIndex;
    return column;
}

double measureEnthalpyChange(
    const engine::gpu::GpuSurfaceCellState& before,
    const engine::gpu::GpuSurfaceCellState& after
) {
    return (static_cast<double>(after.depthTemperatureProduct) - before.depthTemperatureProduct) +
        (static_cast<double>(after.depthTemperatureProductLow) - before.depthTemperatureProductLow);
}

bool runSurfaceCoupling(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& resources,
    const std::vector<engine::gpu::GpuSurfaceCellState>& before,
    std::vector<engine::gpu::GpuSurfaceCellState>& after,
    double& couplingMilliseconds
) {
    if (!render::simulation::uploadActiveSurfaceStatesBlocking(resources, before)) {
        return false;
    }
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    render::simulation::dispatchTwoWaySurfaceCoupling(commandBuffer, resources);
    const auto submissionNanoseconds = SDL_GetTicksNS();
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1);
    couplingMilliseconds = static_cast<double>(SDL_GetTicksNS() - submissionNanoseconds) * 1.0e-6;
    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
    return completed && render::simulation::downloadActiveSurfaceStates(resources, after) &&
        after.size() == engine::gpu::gpuSurfaceTotalCellCount;
}

std::vector<engine::gpu::GpuSurfaceCellState> makeUniformWaterSurface(float temperatureKelvin) {
    using namespace engine::gpu;
    std::vector<GpuSurfaceCellState> surface(gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0; domain < gpuSurfaceDomainCount; ++domain) {
        std::fill_n(surface.begin() + domain * gpuSurfaceCellsPerDomain, gpuSurfaceCellsPerDomain,
            makeWaterColumn(gpuSurfaceDomainReferenceDepthMeters[domain], temperatureKelvin));
    }
    return surface;
}

bool verifyDryWestHaloReflux(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& resources
) {
    using namespace engine::gpu;
    constexpr float initialTemperatureKelvin = 290.0f;
    constexpr std::uint32_t haloWidth = 16U;
    constexpr std::uint32_t fineCellsPerCoarseCell = 8U;
    constexpr std::uint32_t segmentStartNorth = gpuSurfaceDomainHalfDimension;
    constexpr double fineSpacingMeters = gpuSurfaceDomainSpacingMeters[0];
    constexpr double coarseSpacingMeters = gpuSurfaceDomainSpacingMeters[1];
    constexpr double fineAreaSquareMeters = fineSpacingMeters * fineSpacingMeters;
    constexpr double coarseAreaSquareMeters = coarseSpacingMeters * coarseSpacingMeters;
    // Both grids reach the same temperature exactly in the isothermal limit. Allow
    // 0.001 K for temperature reconstruction and phase evaluation in single precision.
    constexpr double temperatureToleranceKelvin = 1.0e-3;
    const auto dryColumn = makeWaterColumn(0.0f, initialTemperatureKelvin);
    auto before = makeUniformWaterSurface(initialTemperatureKelvin);
    resources.domainShiftRemainderEastMeters[1] = 0.0;
    resources.domainShiftRemainderNorthMeters[1] = 0.0;
    for (std::uint32_t north = 0; north < gpuSurfaceDomainDimension; ++north) {
        std::fill_n(before.begin() + flatSurfaceIndex(0, 0, north), haloWidth, dryColumn);
    }

    std::vector<GpuSurfaceCellState> after;
    double couplingMilliseconds = 0.0;
    if (!runSurfaceCoupling(graphicsDevice, resources, before, after, couplingMilliseconds)) {
        return false;
    }

    const auto donorIndex = flatSurfaceIndex(1, 223, 256);
    const auto& donor = after[donorIndex];
    const auto remainsLiquidAtInitialTemperature = [&](const GpuSurfaceCellState& cell) {
        return std::abs(cell.temperatureKelvin - initialTemperatureKelvin) <= temperatureToleranceKelvin &&
            cell.solidFraction == 0.0f && cell.gpuMaterialIndex == dryColumn.gpuMaterialIndex;
    };
    double fineVolumeGain = 0.0;
    double fineEnthalpyGain = 0.0;
    bool fineRewettedIsothermally = true;
    for (std::uint32_t north = segmentStartNorth; north < segmentStartNorth + fineCellsPerCoarseCell; ++north) {
        for (std::uint32_t east = 0; east < haloWidth; ++east) {
            const auto& fine = after[flatSurfaceIndex(0, east, north)];
            fineRewettedIsothermally = fineRewettedIsothermally && fine.fluidDepthMeters > 0.0f &&
                remainsLiquidAtInitialTemperature(fine);
            fineVolumeGain += static_cast<double>(fine.fluidDepthMeters) * fineAreaSquareMeters;
            fineEnthalpyGain += measureEnthalpyChange(dryColumn, fine) * fineAreaSquareMeters;
        }
    }
    const double donorVolumeChange =
        (static_cast<double>(donor.fluidDepthMeters) - before[donorIndex].fluidDepthMeters) * coarseAreaSquareMeters;
    const double donorEnthalpyChange = measureEnthalpyChange(before[donorIndex], donor) * coarseAreaSquareMeters;
    const double volumeResidual = fineVolumeGain + donorVolumeChange;
    const double enthalpyResidual = fineEnthalpyGain + donorEnthalpyChange;
    const bool passed = fineRewettedIsothermally && remainsLiquidAtInitialTemperature(donor) &&
        std::abs(volumeResidual) < 5.0e-6 && std::abs(enthalpyResidual) < 1.0e-3;
    const auto& outerHalo = after[flatSurfaceIndex(0, 0, segmentStartNorth)];
    const auto& innerHalo = after[flatSurfaceIndex(0, haloWidth - 1, segmentStartNorth)];
    std::printf(
        "[test-gpu] #331 dry west halo: outer %.6f m at %.5f K, inner %.6f m at %.5f K, donor %.6f m at %.5f K | "
        "pair residual V=%+.3e m^3 H=%+.3e K*m^3 submit-to-fence %.3f ms (%s)\n",
        outerHalo.fluidDepthMeters, outerHalo.temperatureKelvin, innerHalo.fluidDepthMeters, innerHalo.temperatureKelvin,
        donor.fluidDepthMeters, donor.temperatureKelvin, volumeResidual, enthalpyResidual, couplingMilliseconds,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyRefluxSide(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& resources,
    bool shifted
) {
    using namespace engine::gpu;
    constexpr float backgroundTemperatureKelvin = 290.0f;
    constexpr float warmTemperatureKelvin = 320.0f;
    constexpr std::uint32_t fineSourceStart = 224U;
    constexpr std::uint32_t fineSourceEnd = 288U;
    constexpr double coarseSpacingMeters = gpuSurfaceDomainSpacingMeters[1];
    constexpr double fineSpacingMeters = gpuSurfaceDomainSpacingMeters[0];
    constexpr double fineArea = fineSpacingMeters * fineSpacingMeters;
    constexpr double coarseArea = coarseSpacingMeters * coarseSpacingMeters;

    // Both footprint axes are fractional in the shifted case, within their production remainder bounds.
    resources.domainShiftRemainderEastMeters[1] = shifted ? 0.3125 : 0.0;
    resources.domainShiftRemainderNorthMeters[1] = shifted ? -0.21875 : 0.0;
    const double fineMinimumEast = 224.0 + resources.domainShiftRemainderEastMeters[1] / coarseSpacingMeters;
    const double fineMinimumNorth = 224.0 + resources.domainShiftRemainderNorthMeters[1] / coarseSpacingMeters;
    const auto faceNormalIndex = static_cast<std::uint32_t>(
        shifted ? std::ceil(fineMinimumNorth + 64.0) : (std::floor(fineMinimumEast) - 1.0)
    );
    auto coarseFaceIndex = [&](std::uint32_t tangentIndex) {
        return shifted
            ? flatSurfaceIndex(1, tangentIndex, faceNormalIndex)
            : flatSurfaceIndex(1, faceNormalIndex, tangentIndex);
    };

    auto before = makeUniformWaterSurface(backgroundTemperatureKelvin);

    const auto perturbedFine = makeWaterColumn(gpuSurfaceDomainReferenceDepthMeters[0], shifted ? 280.0f : warmTemperatureKelvin);
    for (std::uint32_t tangent = fineSourceStart; tangent < fineSourceEnd; ++tangent) {
        for (std::uint32_t distance = 0; distance < 16U; ++distance) {
            const auto fineIndex = shifted
                ? flatSurfaceIndex(0, tangent, gpuSurfaceDomainDimension - 1U - distance)
                : flatSurfaceIndex(0, distance, tangent);
            before[fineIndex] = perturbedFine;
        }
    }
    if (shifted) {
        before[coarseFaceIndex(253)] = makeWaterColumn(17.0f, backgroundTemperatureKelvin);
        before[coarseFaceIndex(256)] = makeWaterColumn(0.0f, backgroundTemperatureKelvin);
        before[coarseFaceIndex(258)] = makeWaterColumn(20.0f, backgroundTemperatureKelvin);
    } else {
        const auto coveredWarm = makeWaterColumn(gpuSurfaceDomainReferenceDepthMeters[1], warmTemperatureKelvin);
        for (std::uint32_t north = 252U; north < 260U; ++north) {
            before[flatSurfaceIndex(1, 224, north)] = coveredWarm;
            before[flatSurfaceIndex(1, 225, north)] = coveredWarm;
        }
    }

    std::vector<engine::gpu::GpuSurfaceCellState> after;
    double couplingMilliseconds = 0.0;
    if (!runSurfaceCoupling(graphicsDevice, resources, before, after, couplingMilliseconds)) {
        return false;
    }

    std::array<double, gpuSurfaceDomainDimension> fineVolume{};
    std::array<double, gpuSurfaceDomainDimension> fineEnthalpy{};
    for (std::uint32_t tangent = 0; tangent < gpuSurfaceDomainDimension; ++tangent) {
        const double fineMinimumTangent = shifted ? fineMinimumEast : fineMinimumNorth;
        const auto faceIndex = static_cast<std::uint32_t>(std::floor(
            fineMinimumTangent + (static_cast<double>(tangent) + 0.5) * fineSpacingMeters / coarseSpacingMeters
        ));
        for (std::uint32_t distance = 0; distance < 16U; ++distance) {
            const auto fineIndex = shifted
                ? flatSurfaceIndex(0, tangent, gpuSurfaceDomainDimension - 1U - distance)
                : flatSurfaceIndex(0, distance, tangent);
            fineVolume[faceIndex] += (static_cast<double>(after[fineIndex].fluidDepthMeters) - before[fineIndex].fluidDepthMeters) * fineArea;
            fineEnthalpy[faceIndex] += measureEnthalpyChange(before[fineIndex], after[fineIndex]) * fineArea;
        }
    }

    double localCoarseEnthalpy = 0.0;
    double maximumEnthalpyResidual = 0.0;
    double maximumVolumeResidual = 0.0;
    for (std::uint32_t tangent = 245U; tangent <= 266U; ++tangent) {
        const auto cellIndex = coarseFaceIndex(tangent);
        const double coarseEnthalpy = measureEnthalpyChange(before[cellIndex], after[cellIndex]) * coarseArea;
        const double coarseVolume =
            (static_cast<double>(after[cellIndex].fluidDepthMeters) - before[cellIndex].fluidDepthMeters) * coarseArea;
        localCoarseEnthalpy += coarseEnthalpy;
        maximumEnthalpyResidual = std::max(maximumEnthalpyResidual, std::abs(coarseEnthalpy + fineEnthalpy[tangent]));
        maximumVolumeResidual = std::max(maximumVolumeResidual, std::abs(coarseVolume + fineVolume[tangent]));
    }

    const auto oppositeFaceIndex = shifted ? flatSurfaceIndex(1, 256, 222) : flatSurfaceIndex(1, 288, 256);
    const double oppositeHeat = measureEnthalpyChange(before[oppositeFaceIndex], after[oppositeFaceIndex]) * coarseArea;
    const auto minimumRingEast = static_cast<std::uint32_t>(std::floor(fineMinimumEast) - 1.0);
    const auto maximumRingEast = static_cast<std::uint32_t>(std::ceil(fineMinimumEast + 64.0));
    const auto minimumRingNorth = static_cast<std::uint32_t>(std::floor(fineMinimumNorth) - 1.0);
    const auto maximumRingNorth = static_cast<std::uint32_t>(std::ceil(fineMinimumNorth + 64.0));
    double maximumRemoteEnthalpy = 0.0;
    for (std::uint32_t north = minimumRingNorth; north <= maximumRingNorth; ++north) {
        for (std::uint32_t east = minimumRingEast; east <= maximumRingEast; ++east) {
            const bool exterior = east == minimumRingEast || east == maximumRingEast ||
                north == minimumRingNorth || north == maximumRingNorth;
            const std::uint32_t tangent = shifted ? east : north;
            const bool nearSource = (shifted ? north == faceNormalIndex : east == faceNormalIndex) &&
                tangent >= 245U && tangent <= 266U;
            if (exterior && !nearSource) {
                const auto cellIndex = flatSurfaceIndex(1, east, north);
                maximumRemoteEnthalpy = std::max(
                    maximumRemoteEnthalpy, std::abs(measureEnthalpyChange(before[cellIndex], after[cellIndex]) * coarseArea)
                );
            }
        }
    }

    const auto dryFaceIndex = coarseFaceIndex(256U);
    const bool dryFaceHeld = !shifted ||
        (after[dryFaceIndex].fluidDepthMeters == 0.0f && measureEnthalpyChange(before[dryFaceIndex], after[dryFaceIndex]) == 0.0);

    // Integrate the measured differences so the much larger unchanged columns cannot mask a residual.
    auto differences = std::move(after);
    for (std::size_t cellIndex = 0; cellIndex < differences.size(); ++cellIndex) {
        auto& difference = differences[cellIndex];
        const auto& original = before[cellIndex];
        difference.fluidDepthMeters -= original.fluidDepthMeters;
        difference.depthTemperatureProduct -= original.depthTemperatureProduct;
        difference.depthTemperatureProductLow -= original.depthTemperatureProductLow;
    }
    const glm::vec4 remainderEast{0.0f, static_cast<float>(resources.domainShiftRemainderEastMeters[1]), 0.0f, 0.0f};
    const glm::vec4 remainderNorth{0.0f, static_cast<float>(resources.domainShiftRemainderNorthMeters[1]), 0.0f, 0.0f};
    const auto compositeChange = integrateCompositeNonOverlappingBudget(differences, remainderEast, remainderNorth);
    const bool passed = (shifted ? localCoarseEnthalpy < -10.0 : localCoarseEnthalpy > 10.0) && dryFaceHeld &&
        maximumRemoteEnthalpy < 1.0e-4 && maximumEnthalpyResidual < 1.0e-3 && maximumVolumeResidual < 5.0e-6 &&
        std::abs(compositeChange.volumeCubicMeters) < 5.0e-5 && std::abs(compositeChange.enthalpyKelvinCubicMeters) < 2.0e-3;
    std::printf(
        "[test-gpu] #206 %s: local=%.6f K*m^3 opposite=%+.6f K*m^3 maxRemoteH=%.3e maxPairH=%.3e maxPairV=%.3e "
        "compositeH=%+.3e compositeV=%+.3e dry=%s submit-to-fence %.3f ms (%s)\n",
        shifted ? "shifted north" : "aligned west", localCoarseEnthalpy, oppositeHeat,
        maximumRemoteEnthalpy, maximumEnthalpyResidual, maximumVolumeResidual,
        compositeChange.enthalpyKelvinCubicMeters, compositeChange.volumeCubicMeters,
        dryFaceHeld ? "PASS" : "FAIL", couplingMilliseconds, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifyLocalSurfaceReflux(const render::device::GraphicsDevice& graphicsDevice) {
    const auto world = engine::world::createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        return false;
    }
    const bool alignedPassed = verifyRefluxSide(graphicsDevice, resources, false);
    const bool shiftedPassed = verifyRefluxSide(graphicsDevice, resources, true);
    const bool dryHaloPassed = verifyDryWestHaloReflux(graphicsDevice, resources);
    render::simulation::releaseGpuSimulationResources(resources);
    if (!alignedPassed || !shiftedPassed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#206): local surface reflux or conservation check failed\n");
    }
    return alignedPassed && shiftedPassed && dryHaloPassed;
}

} // namespace derivean::application::test
