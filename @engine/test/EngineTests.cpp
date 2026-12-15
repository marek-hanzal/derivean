#include "calculation-acceptance/CheckCalculationAcceptance.hpp"
#include "calculation-execution/CheckActivation.hpp"
#include "calculation-execution/CheckExecution.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "flight-camera/CheckFlightCamera.hpp"
#include "gravity-graph/CheckGravityGraph.hpp"
#include "hydrostatic-graph/CheckHydrostaticGraph.hpp"
#include "initial-planet/CheckInitialPlanet.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "motion-accuracy/CheckMotionAccuracy.hpp"
#include "planet-archive/CheckPlanetArchive.hpp"
#include "planet-diagnostics/CheckEndpointBalance.hpp"
#include "planet-file/CheckPlanetFile.hpp"
#include "planet-restoration/CheckPlanetRestoration.hpp"
#include "planet-run/CheckPlanetRun.hpp"
#include "planet-storage/CheckPlanetStorage.hpp"
#include "seeded-planet/CheckSeededPlanet.hpp"
#include "terrain-detail/CheckTerrainDetail.hpp"
#include "terrain-detail/MeasureTerrainDetail.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "thermodynamic-graph/CheckThermodynamicGraph.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-control/CheckVoxelControls.hpp"
#include "work-queue/WorkQueueTests.hpp"

#include <cmath>
#include <cstdio>
#include <exception>
#include <glm/geometric.hpp>
#include <string_view>
#include <thread>

namespace {
bool checkCamera() {
    using namespace derivean::engine::camera;
    const CameraState camera;
    const auto ray = computeCameraRayFromNormalizedScreen(camera, 1.5f, 0.5f, 0.5f);
    const auto view = computeCameraViewMatrix(camera);
    const auto projection = computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, 1.5f, 1.0f, 100.0f);
    const auto depth = [&](float distance) {
        const auto clip = projection * glm::vec4(0, 0, -distance, 1);
        return clip.z / clip.w;
    };
    constexpr float tolerance = 0.00001f;
    return glm::length(ray.origin + camera.orbitalDistanceUnits * ray.directionUnit) < tolerance &&
           glm::length(glm::vec3(view * glm::vec4(ray.origin, 1))) < tolerance && std::abs(depth(1) - 1) < tolerance &&
           std::abs(depth(100)) < tolerance;
}

bool checkJolt() {
    {
        derivean::engine::jolt::JoltLibrary library;
        if (!JPH::Factory::sInstance || JPH::Factory::sInstance->GetAllClasses().empty()) {
            return false;
        }
    }
    return JPH::Factory::sInstance == nullptr;
}
} // namespace

int main(int argumentCount, char* arguments[]) {
    if (argumentCount > 1) {
        const std::span options(arguments + 1, static_cast<std::size_t>(argumentCount - 1));
        if (std::string_view(options.front()) == "--planet-query") {
            return derivean::engine::test::queryPlanet(options) ? 0 : 1;
        }
        if (options.size() == 1 && std::string_view(options.front()) == "--planet-history") {
            return derivean::engine::test::checkPlanetHistory() ? 0 : 1;
        }
        if (options.size() == 1 && std::string_view(options.front()) == "--planet-controls") {
            return derivean::engine::test::checkPlanetControls() ? 0 : 1;
        }
        if (options.size() == 1 && std::string_view(options.front()) == "--flight-safety") {
            try {
                derivean::engine::test::voxelControl::checkFlightSafety();
                derivean::engine::test::checkFlightContinuation();
                std::puts("S10f | flight safety and physical continuation PASS");
                return 0;
            } catch (const std::exception& failure) {
                std::fprintf(stderr, "S10f | flight safety FAIL | %s\n", failure.what());
                return 1;
            }
        }
        if (options.size() == 1 && std::string_view(options.front()) == "--measure-terrain-detail") {
            return derivean::engine::test::measureTerrainDetail() ? 0 : 1;
        }
        const bool passed = std::string_view(options.front()).starts_with("--seeded")
                                ? derivean::engine::test::checkSeededPlanet(options)
                                : derivean::engine::test::checkInitialPlanet(options);
        return passed ? 0 : 1;
    }
    using namespace derivean::engine::threading;
    std::jthread worker([] {
        applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
        applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    });
    worker.join();
    const bool camera = checkCamera() && derivean::engine::test::checkFlightCamera();
    const bool initialized = checkJolt();
    const bool registration = initialized && checkJolt();
    std::printf("Worker joined, camera %s, Jolt registration and shutdown %s\n", camera ? "PASS" : "FAIL",
                registration ? "PASS" : "FAIL");
    const bool queue = derivean::engine::test::checkWorkQueue();
    const bool terrain = derivean::engine::test::checkTerrainDetail();
    const bool activation = derivean::engine::test::checkActivation();
    const bool execution = derivean::engine::test::checkExecution();
    const bool acceptance = derivean::engine::test::checkCalculationAcceptance();
    const bool thermodynamics = derivean::engine::test::checkThermodynamicGraph();
    const bool gravity = derivean::engine::test::checkGravityGraph();
    const bool hydrostatic = derivean::engine::test::checkHydrostaticGraph();
    try {
        derivean::engine::test::checkSeededControls();
        std::puts("S08 | seeded controls PASS");
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "S08 controls failed | %s\n", failure.what());
        return 1;
    }
    const bool motionAccuracy = derivean::engine::test::checkMotionAccuracy();
    const bool planet = derivean::engine::test::checkPlanetControls();
    const bool planetEndpointBalance = derivean::engine::test::checkPlanetEndpointBalance();
    const bool planetArchive = derivean::engine::test::checkPlanetArchive();
    const bool planetFile = derivean::engine::test::checkPlanetFile();
    const bool planetRestoration = derivean::engine::test::checkPlanetRestoration();
    const bool planetStorage = derivean::engine::test::checkPlanetStorage();
    const bool voxelControls = derivean::engine::test::voxelControl::checkVoxelControls();
    const bool passed = camera && registration && queue && activation && execution && acceptance && thermodynamics &&
                        gravity && hydrostatic && motionAccuracy && planet && planetEndpointBalance && planetArchive &&
                        planetFile && planetRestoration && planetStorage && voxelControls && terrain;
    return passed ? 0 : 1;
}
