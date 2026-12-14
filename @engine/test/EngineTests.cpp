#include "calculation-acceptance/CheckCalculationAcceptance.hpp"
#include "calculation-execution/CheckActivation.hpp"
#include "calculation-execution/CheckExecution.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "gravity-graph/CheckGravityGraph.hpp"
#include "hydrostatic-graph/CheckHydrostaticGraph.hpp"
#include "initial-planet/CheckInitialPlanet.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "thermodynamic-graph/CheckThermodynamicGraph.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/WorkQueueTests.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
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
        return derivean::engine::test::checkInitialPlanet(
                   std::span(arguments + 1, static_cast<std::size_t>(argumentCount - 1)))
                   ? 0
                   : 1;
    }
    using namespace derivean::engine::threading;
    std::jthread worker([] {
        applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
        applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    });
    worker.join();
    const bool camera = checkCamera();
    const bool initialized = checkJolt();
    const bool registration = initialized && checkJolt();
    std::printf("Worker joined, camera %s, Jolt registration and shutdown %s\n", camera ? "PASS" : "FAIL",
                registration ? "PASS" : "FAIL");
    const bool queue = derivean::engine::test::checkWorkQueue();
    const bool activation = derivean::engine::test::checkActivation();
    const bool execution = derivean::engine::test::checkExecution();
    const bool acceptance = derivean::engine::test::checkCalculationAcceptance();
    const bool thermodynamics = derivean::engine::test::checkThermodynamicGraph();
    const bool gravity = derivean::engine::test::checkGravityGraph();
    const bool hydrostatic = derivean::engine::test::checkHydrostaticGraph();
    const bool passed = camera && registration && queue && activation && execution && acceptance && thermodynamics &&
                        gravity && hydrostatic;
    return passed ? 0 : 1;
}
