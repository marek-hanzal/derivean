#include "SurfaceProbeSamplingTests.hpp"
#include "GpuContractTestHelpers.hpp"

#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {

namespace {

struct ProbeSamplingCase {
    const char* name;
    float eastMeters;
    float northMeters;
    std::uint32_t domainIndex;
    float surfaceHeightMeters;
    float depthMeters;
    float bedrockAnomalyMeters;
    bool oblique;
};

std::vector<engine::gpu::GpuSurfaceCellState> createProbeSamplingFixture() {
    using namespace engine;
    std::vector<gpu::GpuSurfaceCellState> states(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domainIndex = 0; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
        const float halfExtentMeters = static_cast<float>(gpu::computeGpuSurfaceDomainHalfExtentMeters(domainIndex));
        const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        for (std::uint32_t northIndex = 0; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
            for (std::uint32_t eastIndex = 0; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                const float eastMeters = (static_cast<float>(eastIndex) + 0.5f) * spacingMeters - halfExtentMeters;
                auto& cell = states[flatSurfaceIndex(domainIndex, eastIndex, northIndex)];
                cell.fluidDepthMeters = 0.25f;
                cell.bedrockElevationMeters = referenceDepthMeters;
                if (domainIndex == 1) {
                    if (eastMeters == 31.5f || eastMeters == 32.5f) {
                        // Smooth grade at the fine domain boundary, with independent variation along both axes.
                        if (eastMeters > 32.0f) {
                            cell.fluidDepthMeters = 0.75f;
                            cell.bedrockElevationMeters += 0.5f;
                        }
                        if (northIndex >= gpu::gpuSurfaceDomainHalfDimension) {
                            cell.bedrockElevationMeters += 0.25f;
                        }
                    } else {
                        // Flat dry-to-wet shoreline at 40 m, then a cliff at 50 m.
                        cell.fluidDepthMeters = eastMeters < 40.0f ? 0.0f : 1.0f;
                        if (eastMeters >= 50.0f) {
                            cell.fluidDepthMeters = 1.5f;
                            cell.bedrockElevationMeters += 12.0f;
                        }
                    }
                } else if (domainIndex > 1 && eastMeters >= 40.0f * spacingMeters) {
                    cell.fluidDepthMeters = 1.25f;
                }
                cell.momentumEastMetersSquaredPerSecond = 2.0f * cell.fluidDepthMeters;
            }
        }
    }
    return states;
}

bool verifyProbeSamplingCase(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUDevice* gpuDevice,
    const ProbeSamplingCase& samplingCase
) {
    // Oblique rays start one meter west and two meters above the expected hit. At their target
    // distances the spherical drop shifts the intersection by less than the 2 mm spatial tolerance.
    const glm::vec3 originMeters{
        samplingCase.eastMeters - (samplingCase.oblique ? 1.0f : 0.0f),
        samplingCase.surfaceHeightMeters + 2.0f,
        -samplingCase.northMeters
    };
    const glm::vec3 directionUnit = samplingCase.oblique
        ? glm::normalize(glm::vec3{1.0f, -2.0f, 0.0f})
        : glm::vec3{0.0f, -1.0f, 0.0f};
    worldState.cameraState.surfacePositionMeters = originMeters;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#229 acquire probe): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, originMeters, directionUnit, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#229 submit probe): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.trackSubmittedFence(fence, false);
    simulationEngine.pollCompletedReadbacks(worldState, true);

    const auto& probe = worldState.latestSurfaceProbeResult;
    const auto report = engine::world::buildFrameDiagnosticReport(worldState, probe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
    const auto& column = report.inspectedVoxelColumn;
    const double bedrockAnomalyMeters =
        column.bedrockElevationMeters - engine::gpu::gpuSurfaceDomainReferenceDepthMeters[samplingCase.domainIndex];
    // Tolerance covers the existing geometry's 1 mm dry-column offset and the oblique ray's
    // submillimeter curvature correction. It is far below the shore and seam depth variation.
    constexpr double toleranceMeters = 0.002;
    const bool passed = column.hasValidHit && probe.hasRayMetadata &&
        probe.hitDomainIndex == static_cast<float>(samplingCase.domainIndex) &&
        std::abs(column.localEastMeters - samplingCase.eastMeters) < toleranceMeters &&
        std::abs(column.localNorthMeters - samplingCase.northMeters) < toleranceMeters &&
        std::abs(column.continuousSurfaceHeightMeters - samplingCase.surfaceHeightMeters) < toleranceMeters &&
        std::abs(column.fluidDepthMeters - samplingCase.depthMeters) < toleranceMeters &&
        std::abs(bedrockAnomalyMeters - samplingCase.bedrockAnomalyMeters) < toleranceMeters &&
        std::abs(column.flowEastMetersPerSecond - 2.0) < 1.0e-5;
    std::printf(
        "[test-gpu] #229 %s: D%.0f E=%.5f N=%.5f height=%.5f depth=%.5f bedrock anomaly=%.5f flow=%.5f (%s)\n",
        samplingCase.name, probe.hitDomainIndex, column.localEastMeters, column.localNorthMeters,
        column.continuousSurfaceHeightMeters, column.fluidDepthMeters, bedrockAnomalyMeters,
        column.flowEastMetersPerSecond, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifySurfaceProbeSampling(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = false;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.uploadSurfaceStatesBlocking(createProbeSamplingFixture())) {
        return false;
    }

    // The D1 shoreline has wet weights 0.4 and 0.6. At the domain seam, 0.75 of the
    // east-side depth and grade combine with 0.75 of the north-side grade.
    constexpr std::array samplingCases{
        ProbeSamplingCase{"shore dry side vertical", 39.9f, 0.0f, 1, 0.4006f, 0.4f, 0.0f, false},
        ProbeSamplingCase{"shore wet side vertical", 40.1f, 0.0f, 1, 0.6004f, 0.6f, 0.0f, false},
        ProbeSamplingCase{"shore dry side oblique", 39.9f, 0.0f, 1, 0.4006f, 0.4f, 0.0f, true},
        ProbeSamplingCase{"shore wet side oblique", 40.1f, 0.0f, 1, 0.6004f, 0.6f, 0.0f, true},
        ProbeSamplingCase{"fine side of domain seam", 31.75f, 0.25f, 0, 0.25f, 0.25f, 0.0f, false},
        ProbeSamplingCase{"coarse side of domain seam", 32.25f, 0.25f, 1, 1.1875f, 0.625f, 0.5625f, false},
        ProbeSamplingCase{"oblique ray crossing domain seam", 32.25f, 0.25f, 1, 1.1875f, 0.625f, 0.5625f, true},
        ProbeSamplingCase{"lower side of cliff", 49.75f, 0.0f, 1, 1.0f, 1.0f, 0.0f, false},
        ProbeSamplingCase{"upper side of cliff", 50.25f, 0.0f, 1, 13.5f, 1.5f, 12.0f, true},
        ProbeSamplingCase{"D2 smooth column", 322.0f, 0.0f, 2, 1.0f, 1.0f, 0.0f, false},
        ProbeSamplingCase{"D3 smooth column", 2576.0f, 0.0f, 3, 1.0f, 1.0f, 0.0f, false},
    };
    bool passed = true;
    for (const auto& samplingCase : samplingCases) {
        passed = verifyProbeSamplingCase(simulationEngine, worldState, graphicsDevice.deviceHandle(), samplingCase) && passed;
    }
    return passed;
}

} // namespace derivean::application::test
