// Cohesive F3 performance overlay, frame profiler, MCP telemetry, & F4 clay geometry UI/GPU contract tests (276 lines).
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/schema/McpTools.hpp"
#include "resource/fn/ApplicationBuildMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "ui/DesktopPerformanceOverlayUnitTests.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <cstdio>
#include <string>
#include <string_view>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool boundsOverlap(const ElementBounds& first, const ElementBounds& second) noexcept {
    const bool separatedHorizontally =
        (first.left + first.width) <= second.left || (second.left + second.width) <= first.left;
    const bool separatedVertically =
        (first.top + first.height) <= second.top || (second.top + second.height) <= first.top;
    return !separatedHorizontally && !separatedVertically;
}

[[nodiscard]] bool containsKnownArchetypeDisplayLabel(std::string_view text) noexcept {
    for (const auto identifier : engine::terrainArchetypes::orderedArchetypeIdentifiers) {
        if (text.find(engine::terrainArchetypes::archetypeIdentifierDisplayLabel(identifier)) !=
            std::string_view::npos) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool verifyPerformanceOverlayDesktopAndSurfaceLayout(render::device::GraphicsDevice& graphicsDevice,
                                                                   std::uint32_t widthPixels,
                                                                   std::uint32_t heightPixels, bool checkTextAndKeys) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, widthPixels, heightPixels, 1.0f, false, true)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[perf-overlay-test] (%ux%u) %s\n", widthPixels, heightPixels, message);
        scene.releaseRenderResources();
        return false;
    };

    auto* overlayElement = desktop.document()->GetElementById("performanceOverlay");
    auto* frameLineElement = desktop.document()->GetElementById("performanceOverlayFrameLine");
    auto* rendererLineElement = desktop.document()->GetElementById("performanceOverlayRendererLine");
    auto* profilerLineElement = desktop.document()->GetElementById("performanceOverlayProfilerLine");
    auto* zonesLineElement = desktop.document()->GetElementById("performanceOverlayZonesLine");
    auto* contextLineElement = desktop.document()->GetElementById("performanceOverlayContextLine");
    if (overlayElement == nullptr || frameLineElement == nullptr || rendererLineElement == nullptr ||
        profilerLineElement == nullptr || zonesLineElement == nullptr || contextLineElement == nullptr) {
        return fail("Missing #performanceOverlay elements in desktop.rml.");
    }
    if (desktop.performanceOverlayVisible() || scene.planet.performanceOverlayVisible() ||
        overlayElement->IsVisible(true) || desktop.clayGeometryMode() || scene.planet.clayGeometryMode()) {
        return fail("Performance overlay and clay geometry mode must be disabled by default.");
    }

    if (checkTextAndKeys) {
        // F3 toggles ON (repeat & Ctrl-modified ignored) and never collides with F1 / F4 / F5 / F9.
        sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3, 0U, false);
        if (!desktop.performanceOverlayVisible() || !scene.planet.performanceOverlayVisible() ||
            !overlayElement->IsVisible(true) || desktop.helpVisible() || desktop.clayGeometryMode()) {
            return fail("F3 failed to enable performance overlay cleanly.");
        }
        sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3, 0U, true);
        sendKeyDown(desktop, SDLK_F3, SDL_KMOD_CTRL, SDL_SCANCODE_F3, 0U, false);
        if (!desktop.performanceOverlayVisible()) {
            return fail("F3 repeat or Ctrl+F3 unexpectedly toggled performance overlay.");
        }
        // F4 toggles Clay Mode ON/OFF cleanly (repeat & Ctrl/Alt/Gui ignored) without colliding with F1/F3/F5/F9.
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_NONE, SDL_SCANCODE_F4, 0U, false);
        if (!desktop.clayGeometryMode() || !scene.planet.clayGeometryMode() || !desktop.performanceOverlayVisible() ||
            desktop.helpVisible()) {
            return fail("F4 failed to enable clay geometry mode cleanly without colliding with F1/F3.");
        }
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_NONE, SDL_SCANCODE_F4, 0U, true);
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_CTRL, SDL_SCANCODE_F4, 0U, false);
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_ALT, SDL_SCANCODE_F4, 0U, false);
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_GUI, SDL_SCANCODE_F4, 0U, false);
        if (!desktop.clayGeometryMode() || !scene.planet.clayGeometryMode()) {
            return fail("F4 repeat or modified F4 unexpectedly toggled clay geometry mode.");
        }
        sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1, 0U, false);
        if (!desktop.helpVisible() || !desktop.performanceOverlayVisible() || !desktop.clayGeometryMode()) {
            return fail("F1 Help collided with performance overlay or clay mode state.");
        }
        sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1, 0U, false);
        sendKeyDown(desktop, SDLK_F5, SDL_KMOD_NONE, SDL_SCANCODE_F5, 0U, false);
        sendKeyDown(desktop, SDLK_F9, SDL_KMOD_NONE, SDL_SCANCODE_F9, 0U, false);
        if (desktop.helpVisible() || !desktop.performanceOverlayVisible() || !desktop.clayGeometryMode()) {
            return fail("F1/F5/F9 collided with performance overlay or clay mode state.");
        }
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_NONE, SDL_SCANCODE_F4, 0U, false);
        if (desktop.clayGeometryMode() || scene.planet.clayGeometryMode() || !desktop.performanceOverlayVisible()) {
            return fail("Second F4 failed to disable clay geometry mode cleanly.");
        }
        sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3, 0U, false);
        if (desktop.performanceOverlayVisible() || scene.planet.performanceOverlayVisible() ||
            overlayElement->IsVisible(true)) {
            return fail("Second F3 failed to hide performance overlay.");
        }
    }

    // Start fast sandbox planet and land in 3D surface mode.
    if (!scene.planet.start(makeFastSandboxTestConfiguration(2U, 597U, 10U)) || !waitPlanetReady(scene.planet) ||
        !scene.planet.enterLocalSurface(core::Vector3Double{1.0, 0.0, 0.0}).has_value() ||
        !drawTestFrame(graphicsDevice, desktop, scene)) {
        return fail("Failed entering 3D surface mode for performance overlay test.");
    }
    if (desktop.performanceOverlayVisible() || overlayElement->IsVisible(true)) {
        return fail("Performance overlay unexpectedly appeared while toggled off.");
    }

    // Enable overlay with F3 and draw two frames to populate rolling FPS/p99 and live renderer telemetry.
    sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3, 0U, false);
    for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
        if (!drawTestFrame(graphicsDevice, desktop, scene)) {
            return fail("Failed drawing 3D surface frames with performance overlay enabled.");
        }
    }

    const std::string frameLineText = frameLineElement->GetInnerRML();
    const std::string rendererLineText = rendererLineElement->GetInnerRML();
    const std::string profilerLineText = profilerLineElement->GetInnerRML();
    const std::string zonesLineText = zonesLineElement->GetInnerRML();
    const std::string contextLineText = contextLineElement->GetInnerRML();
    const std::string expectedResolution = std::to_string(widthPixels) + "x" + std::to_string(heightPixels);
    const std::string_view commitHash = applicationBuildCommitShortHash();

    if (checkTextAndKeys) {
        const bool frameLineValid =
            frameLineText.find("FPS") != std::string::npos && frameLineText.find("-- FPS") == std::string::npos &&
            frameLineText.find("ms") != std::string::npos && frameLineText.find("(p99 ") != std::string::npos &&
            frameLineText.find("CPU ") != std::string::npos && frameLineText.find("GPU enc ") != std::string::npos;
        const bool rendererLineValid = rendererLineText.find("Adaptive GPU (") != std::string::npos &&
                                       rendererLineText.find("max patches)") != std::string::npos &&
                                       rendererLineText.find(expectedResolution) != std::string::npos;
        const bool profilerLineValid = profilerLineText.find("Profiler p99 ") != std::string::npos &&
                                       profilerLineText.find("malloc ") != std::string::npos &&
                                       profilerLineText.find("WorkQ ") != std::string::npos;
        const bool zonesLineValid =
            zonesLineText.find("CPU: ") != std::string::npos && zonesLineText.find(" ms") != std::string::npos;
        const bool contextLineValid = !commitHash.empty() && contextLineText.find("Seed 597") != std::string::npos &&
                                      contextLineText.find(commitHash) != std::string::npos &&
                                      containsKnownArchetypeDisplayLabel(contextLineText);
        if (!frameLineValid || !rendererLineValid || !profilerLineValid || !zonesLineValid || !contextLineValid) {
            std::fprintf(stderr,
                         "[perf-overlay-test] Rendered text contract failed:\n  frame='%s'\n  renderer='%s'\n  "
                         "profiler='%s'\n  zones='%s'\n  context='%s'\n  commit='%.*s'\n",
                         frameLineText.c_str(), rendererLineText.c_str(), profilerLineText.c_str(),
                         zonesLineText.c_str(), contextLineText.c_str(), static_cast<int>(commitHash.size()),
                         commitHash.data());
            scene.releaseRenderResources();
            return false;
        }
        const McpTools mcpTools{.planet = scene.planet, .headless = true, .screenshot = {}};
        const nlohmann::json mcpState = describePlanetState(mcpTools);
        if (!mcpState.contains("frameProfiler") || !mcpState["frameProfiler"].at("compileTimeEnabled").get<bool>() ||
            mcpState["frameProfiler"].at("frameSequenceNumber").get<std::uint64_t>() == 0U ||
            mcpState["frameProfiler"].at("topCpuZones").empty() ||
            !mcpState["frameProfiler"].contains("mallocCountPerFrame") ||
            !mcpState["frameProfiler"].contains("workQueueUtilization")) {
            std::fprintf(stderr, "[perf-overlay-test] MCP game_get_state frameProfiler telemetry missing/invalid.\n");
            scene.releaseRenderResources();
            return false;
        }
        std::printf("[perf-overlay-test] %ux%u | %s | %s | %s | %s\n", widthPixels, heightPixels, frameLineText.c_str(),
                    rendererLineText.c_str(), profilerLineText.c_str(), zonesLineText.c_str());
    }

    const auto overlayBounds = readElementBoundsLogical(desktop, "performanceOverlay");
    const auto clockBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
    if (!overlayElement->IsVisible(true) || overlayBounds.width < 100.0f || overlayBounds.height < 28.0f ||
        boundsOverlap(overlayBounds, clockBounds)) {
        std::fprintf(stderr,
                     "[perf-overlay-test] Layout/overlap failed at %ux%u: overlay=(%.1f,%.1f %.1fx%.1f) "
                     "clock=(%.1f,%.1f %.1fx%.1f)\n",
                     widthPixels, heightPixels, overlayBounds.left, overlayBounds.top, overlayBounds.width,
                     overlayBounds.height, clockBounds.left, clockBounds.top, clockBounds.width, clockBounds.height);
        scene.releaseRenderResources();
        return false;
    }

    if (checkTextAndKeys) {
        // Top-left corner contract on standard desktop width: strictly top-left and clear of top-center clock bar.
        if (overlayBounds.left > 16.0f || overlayBounds.top > 16.0f ||
            overlayBounds.left + overlayBounds.width >= clockBounds.left - 4.0f) {
            return fail("Performance overlay did not anchor cleanly in top-left corner clear of top-center clock.");
        }
        // Non-interactive pass-through check (pointer-events: none).
        sendMouseMotion(desktop, overlayBounds.left + overlayBounds.width * 0.5f,
                        overlayBounds.top + overlayBounds.height * 0.5f);
        if (const auto* hovered = desktop.context() != nullptr ? desktop.context()->GetHoverElement() : nullptr;
            hovered != nullptr &&
            (hovered->GetId() == "performanceOverlay" || hovered->GetId().starts_with("performanceOverlay"))) {
            return fail("Performance overlay intercepted pointer hover instead of passing events through.");
        }
        // Opening Inspector shrinks stage width; overlay must remain non-overlapping with top-center clock.
        sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I, 0U, false);
        if (!drawTestFrame(graphicsDevice, desktop, scene)) {
            return fail("Failed drawing frame with Inspector open.");
        }
        const auto inspectorOverlayBounds = readElementBoundsLogical(desktop, "performanceOverlay");
        const auto inspectorClockBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
        if (boundsOverlap(inspectorOverlayBounds, inspectorClockBounds)) {
            return fail("Performance overlay overlapped top-center clock while Inspector was open.");
        }
        sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I, 0U, false);

        // Verify PlanetControl -> DiagnosticHud synchronization path used by MCP game_set_view.
        scene.planet.setPerformanceOverlayVisible(false);
        if (!drawTestFrame(graphicsDevice, desktop, scene) || desktop.performanceOverlayVisible() ||
            overlayElement->IsVisible(true)) {
            return fail("PlanetControl::setPerformanceOverlayVisible(false) did not hide overlay.");
        }
        scene.planet.setPerformanceOverlayVisible(true);
        if (!drawTestFrame(graphicsDevice, desktop, scene) || !desktop.performanceOverlayVisible() ||
            !overlayElement->IsVisible(true)) {
            return fail("PlanetControl::setPerformanceOverlayVisible(true) did not show overlay.");
        }

        // Verify F4 and PlanetControl::setClayGeometryMode update both F3 overlay and bottom terrain status bar.
        auto* statusElement = desktop.document()->GetElementById("localTerrainStatus");
        if (statusElement == nullptr || statusElement->GetInnerRML().find("CLAY") != std::string::npos ||
            contextLineElement->GetInnerRML().find("CLAY") != std::string::npos) {
            return fail("CLAY indicator unexpectedly appeared while clay geometry mode was disabled.");
        }
        sendKeyDown(desktop, SDLK_F4, SDL_KMOD_NONE, SDL_SCANCODE_F4, 0U, false);
        if (!drawTestFrame(graphicsDevice, desktop, scene) || !desktop.clayGeometryMode() ||
            !scene.planet.clayGeometryMode() || statusElement->GetInnerRML().find("CLAY") == std::string::npos ||
            contextLineElement->GetInnerRML().find("CLAY") == std::string::npos) {
            return fail("F4 in 3D surface mode did not activate CLAY indicators on HUD and F3 overlay.");
        }
        scene.planet.setClayGeometryMode(false);
        if (!drawTestFrame(graphicsDevice, desktop, scene) || desktop.clayGeometryMode() ||
            statusElement->GetInnerRML().find("CLAY") != std::string::npos ||
            contextLineElement->GetInnerRML().find("CLAY") != std::string::npos) {
            return fail("PlanetControl::setClayGeometryMode(false) did not clear CLAY indicators.");
        }
    }

    scene.releaseRenderResources();
    return true;
}

} // namespace

bool verifyPerformanceOverlayAndTelemetry(render::device::GraphicsDevice& graphicsDevice) {
    const bool unitMathPassed = verifyPerformanceOverlayRollingMetricsUnitContracts();
    bool desktopLayoutPassed = false;
    if (SDL_Window* hiddenWindow =
            SDL_CreateWindow("DeRivean Performance Overlay Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice desktopGraphics;
        if (desktopGraphics.initialize(hiddenWindow)) {
            desktopLayoutPassed = verifyPerformanceOverlayDesktopAndSurfaceLayout(desktopGraphics, 1280U, 720U, true);
            desktopGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenWindow);
    }
    const bool narrowLayoutPassed = verifyPerformanceOverlayDesktopAndSurfaceLayout(graphicsDevice, 640U, 360U, false);
    return unitMathPassed && desktopLayoutPassed && narrowLayoutPassed;
}

} // namespace derivean::application::test
