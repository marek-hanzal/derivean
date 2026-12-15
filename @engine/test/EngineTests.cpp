#include "camera/fn/CameraOperations.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-file/CheckPlanetFile.hpp"
#include "planet-run/PlanetEngineTests.hpp"
#include "surface-explorer/SurfaceExplorerTests.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/WorkQueueTests.hpp"

#include <Jolt/Core/Factory.h>
#include <Jolt/Jolt.h>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <thread>

namespace {

bool checkCamera() {
    using namespace derivean::engine::camera;
    const CameraState camera{};
    const auto ray = computeCameraRayFromNormalizedScreen(camera, 1.5f, 0.5f, 0.5f);
    const auto view = computeCameraViewMatrix(camera);
    const auto projection = computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, 1.5f, 1.0f, 100.0f);
    const auto depth = [&](float distance) {
        const auto clip = projection * glm::vec4(0.0f, 0.0f, -distance, 1.0f);
        return clip.z / clip.w;
    };
    constexpr float tolerance = 0.00001f;
    return glm::length(ray.origin + camera.orbitalDistanceUnits * ray.directionUnit) < tolerance &&
           glm::length(glm::vec3(view * glm::vec4(ray.origin, 1.0f))) < tolerance &&
           std::abs(depth(1.0f) - 1.0f) < tolerance && std::abs(depth(100.0f)) < tolerance;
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

int main() {
    using namespace derivean::engine::threading;
    std::jthread worker([] {
        applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
        applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    });
    worker.join();
    const bool camera = checkCamera();
    const bool registration = checkJolt() && checkJolt();
    const bool queue = derivean::engine::test::checkWorkQueue();
    const bool planetFile = derivean::engine::test::checkPlanetFile();
    const bool planetEngine = derivean::engine::test::checkPlanetEngine();
    const bool surface = derivean::engine::test::checkSurfaceExplorer();
    std::printf("Engine tests | camera=%s jolt=%s queue=%s file=%s planet=%s surface=%s\n", camera ? "PASS" : "FAIL",
                registration ? "PASS" : "FAIL", queue ? "PASS" : "FAIL", planetFile ? "PASS" : "FAIL",
                planetEngine ? "PASS" : "FAIL", surface ? "PASS" : "FAIL");
    return (camera && registration && queue && planetFile && planetEngine && surface) ? 0 : 1;
}
