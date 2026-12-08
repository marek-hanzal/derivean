#include "GeometryProbeFixtures.hpp"

#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/type/GpuPlanetDelaunayTriangleTopology.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <cstdio>
#include <filesystem>

int main(int argumentCount, char** arguments) {
    using namespace derivean;
    if (argumentCount > 2) {
        std::fprintf(stderr, "Usage: derivean-sphere-geometry-tests [compiled compute probe]\n");
        return 2;
    }
#if defined(__APPLE__)
    constexpr auto probeFilename = "SphereSurfaceGeometryProbe.metallib";
#else
    constexpr auto probeFilename = "SphereSurfaceGeometryProbe.dxil";
#endif
    const auto defaultProbePath = std::filesystem::path(arguments[0]).parent_path().parent_path() / "geometry" / probeFilename;
    const auto probePath = argumentCount == 2 ? std::string(arguments[1]) : defaultProbePath.string();
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "%s\n", SDL_GetError());
        return 1;
    }
    const bool passed = [&] {
        render::device::GraphicsDevice device;
        if (!device.initialize(nullptr)) {
            return false;
        }
        const auto world = engine::world::createInitialSimulationWorld();
        render::simulation::GpuSimulationResources resources;
        if (!render::simulation::initializeGpuSimulationResources(device, world, resources)) {
            return false;
        }
        auto* topology = resources.planetDelaunayTopologyBuffer;
        std::printf("Sphere geometry backend %s, %u resident Delaunay triangles (%zu bytes)\n",
            SDL_GetGPUDeviceDriver(device.deviceHandle()), resources.planetDelaunayTriangleCount,
            resources.planetDelaunayTriangleCount * sizeof(engine::gpu::GpuPlanetDelaunayTriangleTopology));
        const bool metric = application::test::verifySphereSurfaceMetric(device, topology, probePath.c_str());
        const bool seams = application::test::verifySphereSurfaceSeamProjection(device, topology, probePath.c_str());
        const bool weights = application::test::verifyPlanetDelaunayWeights(world, device, topology, probePath.c_str());
        const bool count = resources.planetDelaunayTriangleCount == world.planetGrid.triangles.size();
        render::simulation::releaseGpuSimulationResources(resources);
        return count && metric && seams && weights;
    }();
    if (!passed) {
        std::fprintf(stderr, "Sphere GPU geometry contracts failed (last SDL status: %s).\n", SDL_GetError());
    }
    SDL_Quit();
    return passed ? 0 : 1;
}
