// Cohesive GPU & live-timing contract suite (286 lines) for Issue #859 (VRR / ProMotion 120 Hz frame pacing,
// precision hybrid sleep + SDL_DelayPrecise cadence jitter, Quiet Laptop Mode and audio UI/MCP controls, and
// zero-validation swapchain negotiation).
#include "GpuContractTests.hpp"

#include "FramePacingAndQuietModeUnitChecks.hpp"
#include "desktop/fn/DesktopFramePacingController.hpp"
#include "desktop/fn/DesktopPrecisionFramePacer.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/schema/McpTools.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_timer.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool verifyRealTimePrecisionFramePacerLoop() {
    DesktopPrecisionFramePacerState pacer{};
    constexpr double targetHertz = 120.0;
    constexpr std::uint64_t targetIntervalNanoseconds = 8'333'333ULL;
    constexpr double targetIntervalMilliseconds = 1000.0 / targetHertz;
    constexpr int measuredFrameCount = 20;

    // Prime the deadline so frame 0 starts aligned, then pace 20 consecutive frames (~167 ms total).
    static_cast<void>(waitUntilDesktopPrecisionFrameDeadline(pacer, targetIntervalNanoseconds, false));
    recordDesktopPresentedFrameTimestamp(pacer, SDL_GetTicksNS(), targetIntervalMilliseconds, false);

    for (int frameIndex = 0; frameIndex < measuredFrameCount; ++frameIndex) {
        static_cast<void>(waitUntilDesktopPrecisionFrameDeadline(pacer, targetIntervalNanoseconds, false));
        recordDesktopPresentedFrameTimestamp(pacer, SDL_GetTicksNS(), targetIntervalMilliseconds, true);
    }

    const auto& jitter = pacer.jitterRingBuffer;
    const bool jitterBounded =
        jitter.sampleCount == static_cast<std::size_t>(measuredFrameCount) &&
        std::isfinite(jitter.ninetyFifthPercentileJitterMilliseconds) &&
        std::isfinite(jitter.ninetyNinthPercentileJitterMilliseconds) &&
        jitter.ninetyFifthPercentileJitterMilliseconds >= 0.0 &&
        jitter.ninetyNinthPercentileJitterMilliseconds >= jitter.ninetyFifthPercentileJitterMilliseconds &&
        jitter.ninetyNinthPercentileJitterMilliseconds < 3.5;
    std::printf("[frame-pacing-test] real-20-frame(120Hz) samples=%zu p95=%.3fms p99=%.3fms -> %s\n",
                jitter.sampleCount, jitter.ninetyFifthPercentileJitterMilliseconds,
                jitter.ninetyNinthPercentileJitterMilliseconds, jitterBounded ? "PASS" : "FAIL");
    return jitterBounded;
}

[[nodiscard]] bool verifySwapchainNegotiationAndZeroValidationErrors() {
    using namespace render::device;
    SDL_Window* testWindow = SDL_CreateWindow("DeRivean Swapchain Pacing Test", 640, 360, SDL_WINDOW_HIDDEN);
    if (testWindow == nullptr) {
        std::fprintf(stderr, "[frame-pacing-test] Failed creating hidden test window: %s\n", SDL_GetError());
        return false;
    }

    render::device::GraphicsDevice validatedDevice;
    const bool initialized = validatedDevice.initialize(testWindow, true);
    if (!initialized) {
        std::fprintf(stderr, "[frame-pacing-test] Failed initializing validation-enabled GraphicsDevice: %s\n",
                     SDL_GetError());
        SDL_DestroyWindow(testWindow);
        return false;
    }

    const auto displayMetrics = validatedDevice.refreshDisplayMetrics();
    const auto capabilities = validatedDevice.swapchainPresentCapabilities();
    const auto initialConfiguration = validatedDevice.swapchainPacingConfiguration();

    bool passed = displayMetrics.refreshRateHertz >= minimumValidDisplayRefreshRateHertz &&
                  displayMetrics.refreshRateHertz <= maximumValidDisplayRefreshRateHertz &&
                  capabilities.supportsVsync &&
                  initialConfiguration.policy == FramePacingPolicy::AdaptiveDisplayRefresh &&
                  initialConfiguration.allowedFramesInFlight == defaultActiveAllowedFramesInFlight &&
                  initialConfiguration.tearFree;

    constexpr std::array<std::pair<FramePacingPolicy, std::uint32_t>, 5U> policySequence{{
        {FramePacingPolicy::AdaptiveDisplayRefresh, defaultActiveAllowedFramesInFlight},
        {FramePacingPolicy::LowLatencyCap60, defaultActiveAllowedFramesInFlight},
        {FramePacingPolicy::LowLatencyCap120, defaultActiveAllowedFramesInFlight},
        {FramePacingPolicy::QuietLaptop, quietLaptopAllowedFramesInFlight},
        {FramePacingPolicy::AdaptiveDisplayRefresh, defaultActiveAllowedFramesInFlight},
    }};
    for (const auto& [policy, expectedFramesInFlight] : policySequence) {
        if (!validatedDevice.configureSwapchainPacing(policy)) {
            std::fprintf(stderr, "[frame-pacing-test] configureSwapchainPacing(%.*s) failed: %s\n",
                         static_cast<int>(framePacingPolicyIdentifier(policy).size()),
                         framePacingPolicyIdentifier(policy).data(), SDL_GetError());
            passed = false;
            break;
        }
        const auto activeConfiguration = validatedDevice.swapchainPacingConfiguration();
        if (activeConfiguration.policy != policy ||
            activeConfiguration.allowedFramesInFlight != expectedFramesInFlight || !activeConfiguration.tearFree) {
            std::fprintf(stderr, "[frame-pacing-test] Negotiated swapchain configuration mismatch for policy %.*s.\n",
                         static_cast<int>(framePacingPolicyIdentifier(policy).size()),
                         framePacingPolicyIdentifier(policy).data());
            passed = false;
            break;
        }
    }

    // Submit a real GPU command buffer after swapchain parameter negotiation to verify zero validation errors.
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(validatedDevice.deviceHandle());
    if (commandBuffer == nullptr || !SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        std::fprintf(stderr, "[frame-pacing-test] Post-negotiation GPU command submission failed: %s\n",
                     SDL_GetError());
        passed = false;
    }

    std::printf("[frame-pacing-test] swapchain driver=%s display=%.2fHz(os=%d) capabilities(vsync=%d mailbox=%d "
                "immediate=%d) mode=%.*s inFlight=%u -> %s\n",
                SDL_GetGPUDeviceDriver(validatedDevice.deviceHandle()), displayMetrics.refreshRateHertz,
                displayMetrics.detectedFromOperatingSystem ? 1 : 0, capabilities.supportsVsync ? 1 : 0,
                capabilities.supportsMailbox ? 1 : 0, capabilities.supportsImmediate ? 1 : 0,
                static_cast<int>(swapchainPresentModeIdentifier(initialConfiguration.presentMode).size()),
                swapchainPresentModeIdentifier(initialConfiguration.presentMode).data(),
                initialConfiguration.allowedFramesInFlight, passed ? "PASS" : "FAIL");

    validatedDevice.shutdown();
    SDL_DestroyWindow(testWindow);
    return passed;
}

[[nodiscard]] bool verifyPauseMenuF3BadgeAndMcpStateExposure() {
    using namespace render::device;
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> desktopWindow(
        SDL_CreateWindow("DeRivean Pacing UI Test", 1280, 720, SDL_WINDOW_HIDDEN), SDL_DestroyWindow);
    if (!desktopWindow) {
        std::fprintf(stderr, "[frame-pacing-test] Failed creating 1280x720 hidden UI window: %s\n", SDL_GetError());
        return false;
    }
    render::device::GraphicsDevice desktopGraphics;
    if (!desktopGraphics.initialize(desktopWindow.get())) {
        std::fprintf(stderr, "[frame-pacing-test] Failed initializing 1280x720 UI graphics device: %s\n",
                     SDL_GetError());
        return false;
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        DesktopScene scene;
        auto cleanupAndFail = [&](const char* message) {
            std::fprintf(stderr, "[frame-pacing-test] %s\n", message);
            scene.releaseRenderResources();
            return false;
        };
        if (!desktop.initialize(desktopGraphics, 1280U, 720U, 1.0f, false, true)) {
            return cleanupAndFail("Failed initializing DiagnosticHud at 1280x720.");
        }
        desktop.bindPlanet(scene.planet);
        if (!scene.planet.start(makeFastSandboxTestConfiguration(2U, 42U, 4U)) || !waitPlanetReady(scene.planet) ||
            !drawTestFrame(desktopGraphics, desktop, scene)) {
            return cleanupAndFail("Failed preparing fast sandbox planet for UI/MCP frame pacing verification.");
        }

        // Open Pause Menu and click Quiet Laptop policy + Quiet: On buttons.
        sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
        auto* quietPolicyButton = desktop.document()->GetElementById("framePacingPolicy_quietLaptop");
        auto* quietOnButton = desktop.document()->GetElementById("quietLaptopMode_on");
        auto* audioOnButton = desktop.document()->GetElementById("audioEnabled_on");
        auto* audioOffButton = desktop.document()->GetElementById("audioEnabled_off");
        if (quietPolicyButton == nullptr || quietOnButton == nullptr || audioOnButton == nullptr ||
            audioOffButton == nullptr || !quietPolicyButton->IsVisible(true) || !quietOnButton->IsVisible(true) ||
            !audioOnButton->IsVisible(true) || !audioOffButton->IsVisible(true)) {
            return cleanupAndFail("Pause Menu frame pacing, Quiet Laptop, or Sound buttons are missing or hidden.");
        }
        const auto clickButtonByIdentifier = [&](const char* elementIdentifier) {
            const auto bounds = readElementBoundsLogical(desktop, elementIdentifier);
            sendMouseMotion(desktop, bounds.left + bounds.width * 0.5f, bounds.top + bounds.height * 0.5f);
            sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, bounds.left + bounds.width * 0.5f,
                            bounds.top + bounds.height * 0.5f);
            sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, bounds.left + bounds.width * 0.5f,
                            bounds.top + bounds.height * 0.5f);
        };
        clickButtonByIdentifier("framePacingPolicy_quietLaptop");
        clickButtonByIdentifier("quietLaptopMode_on");
        clickButtonByIdentifier("audioEnabled_off");
        if (scene.planet.framePacingPolicy() != FramePacingPolicy::QuietLaptop ||
            !quietPolicyButton->IsClassSet("chosen") ||
            scene.planet.quietLaptopModeSetting() != QuietLaptopModeSetting::Enabled ||
            !quietOnButton->IsClassSet("chosen") || scene.planet.audioEnabled() ||
            !audioOffButton->IsClassSet("chosen") || audioOnButton->IsClassSet("chosen")) {
            return cleanupAndFail(
                "Clicking Pause Menu frame pacing / Quiet Laptop / Sound buttons did not update state.");
        }
        clickButtonByIdentifier("audioEnabled_on");
        if (!scene.planet.audioEnabled() || !audioOnButton->IsClassSet("chosen") ||
            audioOffButton->IsClassSet("chosen")) {
            return cleanupAndFail("Clicking Pause Menu Sound: On button did not re-enable audio.");
        }

        // Close Pause Menu, enable F3 overlay, push live pacing telemetry, and verify #performanceOverlayPacingLine.
        sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
        const DesktopFramePacingTelemetry liveTelemetry{
            .policy = FramePacingPolicy::AdaptiveDisplayRefresh,
            .quietLaptopModeSetting = QuietLaptopModeSetting::Automatic,
            .throttleState = QuietThrottleState::ModalQuiet,
            .presentMode = SDL_GPU_PRESENTMODE_VSYNC,
            .allowedFramesInFlight = 2U,
            .powerSupplyState = DesktopPowerSupplyState::PluggedIn,
            .detectedDisplayRefreshHertz = 120.0,
            .activeTargetFrameRateHertz = 30.0,
            .frameTimeJitterMilliseconds = 0.2,
            .ninetyFifthPercentileJitterMilliseconds = 0.15,
            .ninetyNinthPercentileJitterMilliseconds = 0.2,
            .jitterSampleCount = 20U,
            .displayRefreshDetectedFromOperatingSystem = true,
            .quietLaptopModeActive = true,
        };
        desktop.setFramePacingTelemetry(liveTelemetry);
        scene.planet.updateDesktopFramePacingTelemetry(liveTelemetry);
        sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3);
        if (!drawTestFrame(desktopGraphics, desktop, scene)) {
            return cleanupAndFail("Failed drawing frame with F3 pacing badge enabled.");
        }
        auto* pacingLineElement = desktop.document()->GetElementById("performanceOverlayPacingLine");
        if (pacingLineElement == nullptr || pacingLineElement->GetInnerRML().find("30/120 Hz") == std::string::npos ||
            pacingLineElement->GetInnerRML().find("QUIET (Menu)") == std::string::npos) {
            return cleanupAndFail("F3 #performanceOverlayPacingLine did not reflect live Quiet Laptop pacing badge.");
        }

        // Verify MCP game_set_view + game_get_state exposure for frame pacing and Quiet Laptop Mode.
        const auto snapshot = scene.planet.read().snapshot;
        const auto editOutcome = editPlanetView(
            scene.planet,
            nlohmann::json{{"framePacingPolicy", "cap120"}, {"quietLaptopMode", "off"}, {"audioEnabled", false}},
            snapshot);
        if (!editOutcome.has_value()) {
            return cleanupAndFail("MCP editPlanetView rejected valid framePacingPolicy/quietLaptopMode/audioEnabled.");
        }
        const McpTools tools{
            .planet = scene.planet,
            .headless = false,
            .screenshot = []() -> nlohmann::json {
                return nullptr;
            },
        };
        const nlohmann::json described = describePlanetState(tools);
        passed = described.contains("framePacing") && described["framePacing"].at("policy") == "cap120" &&
                 described["framePacing"].at("quietLaptopMode") == "off" &&
                 described["framePacing"].at("detectedDisplayRefreshHertz").get<double>() == 120.0 &&
                 described["framePacing"].at("activeTargetFrameRateHertz").get<double>() == 30.0 &&
                 described["framePacing"].at("quietLaptopModeActive").get<bool>() == true &&
                 described.contains("audio") && described["audio"].at("enabled").get<bool>() == false &&
                 std::abs(described["framePacing"].at("frameTimeJitterMilliseconds").get<double>() - 0.2) < 1.0e-9;
        if (!passed) {
            std::fprintf(stderr, "[frame-pacing-test] MCP framePacing state mismatch: %s\n", described.dump().c_str());
        }
        scene.releaseRenderResources();
    }
    desktopGraphics.shutdown();
    return passed;
}

} // namespace

bool verifyFramePacingAndQuietModeGpu(render::device::GraphicsDevice& graphicsDevice) {
    static_cast<void>(graphicsDevice);
    const bool refreshAndPolicyPassed = verifyDisplayRefreshAndPolicyMathContracts();
    const bool quietAndHybridPassed = verifyQuietLaptopStateTransitionsAndPrecisionPacerUnitContracts();
    const bool realTimerPassed = verifyRealTimePrecisionFramePacerLoop();
    const bool swapchainPassed = verifySwapchainNegotiationAndZeroValidationErrors();
    const bool interfaceAndMcpPassed = verifyPauseMenuF3BadgeAndMcpStateExposure();
    std::printf("[frame-pacing-test] summary refreshPolicy=%d quietHybrid=%d realTimer=%d swapchain=%d "
                "interfaceAndMcp=%d\n",
                refreshAndPolicyPassed ? 1 : 0, quietAndHybridPassed ? 1 : 0, realTimerPassed ? 1 : 0,
                swapchainPassed ? 1 : 0, interfaceAndMcpPassed ? 1 : 0);
    return refreshAndPolicyPassed && quietAndHybridPassed && realTimerPassed && swapchainPassed &&
           interfaceAndMcpPassed;
}

} // namespace derivean::application::test
