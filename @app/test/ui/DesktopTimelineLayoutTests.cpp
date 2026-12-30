// Cohesive timeline layout anchor-invariance, progress/ETA visibility, and planetary age formatting test (392 lines).
#include "chronology/constant/JulianTime.hpp"
#include "ui/DeepTimeProgressEstimatorTests.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>

namespace derivean::application::test {
namespace {

struct TimelineAnchors {
    ElementBounds stepOne{};
    ElementBounds timeMode{};
    ElementBounds fastGeneration{};
    ElementBounds step{};
    ElementBounds age{};
    ElementBounds progress{};
    ElementBounds generationProgress{};
    ElementBounds destination{};
    ElementBounds playback{};
};

TimelineAnchors measureTimelineAnchors(ui::DiagnosticHud& desktop) {
    return {
        .stepOne = readElementBoundsLogical(desktop, "one"),
        .timeMode = readElementBoundsLogical(desktop, "timeMode"),
        .fastGeneration = readElementBoundsLogical(desktop, "fastGeneration"),
        .step = readElementBoundsLogical(desktop, "step"),
        .age = readElementBoundsLogical(desktop, "age"),
        .progress = readElementBoundsLogical(desktop, "progress"),
        .generationProgress = readElementBoundsLogical(desktop, "generationProgress"),
        .destination = readElementBoundsLogical(desktop, "destination"),
        .playback = readElementBoundsLogical(desktop, "playback"),
    };
}

bool anchorsMatchExactly(const TimelineAnchors& reference, const TimelineAnchors& candidate, const char* stateLabel,
                         bool checkGenerationProgress = true) {
    const float oneDelta = std::abs(candidate.stepOne.left - reference.stepOne.left);
    const float modeDelta = std::abs(candidate.timeMode.left - reference.timeMode.left);
    const float modeWidthDelta = std::abs(candidate.timeMode.width - reference.timeMode.width);
    const float fastDelta = std::abs(candidate.fastGeneration.left - reference.fastGeneration.left);
    const float fastWidthDelta = std::abs(candidate.fastGeneration.width - reference.fastGeneration.width);
    const float stepDelta = std::abs(candidate.step.left - reference.step.left);
    const float ageDelta = std::abs(candidate.age.left - reference.age.left);
    const float progressDelta = std::abs(candidate.progress.left - reference.progress.left);
    const float progressWidthDelta =
        checkGenerationProgress ? std::abs(candidate.progress.width - reference.progress.width) : 0.0f;
    const float estimateLeftDelta =
        checkGenerationProgress ? std::abs(candidate.generationProgress.left - reference.generationProgress.left)
                                : 0.0f;
    const float estimateWidthDelta =
        checkGenerationProgress ? std::abs(candidate.generationProgress.width - reference.generationProgress.width)
                                : 0.0f;
    const float destinationLeftDelta = std::abs(candidate.destination.left - reference.destination.left);
    const float playbackLeftDelta = std::abs(candidate.playback.left - reference.playback.left);
    const float playbackWidthDelta = std::abs(candidate.playback.width - reference.playback.width);
    if (oneDelta > 1.0e-4f || modeDelta > 1.0e-4f || modeWidthDelta > 1.0e-4f || fastDelta > 1.0e-4f ||
        fastWidthDelta > 1.0e-4f || stepDelta > 1.0e-4f || ageDelta > 1.0e-4f || progressDelta > 1.0e-4f ||
        progressWidthDelta > 1.0e-4f || estimateLeftDelta > 1.0e-4f || estimateWidthDelta > 1.0e-4f ||
        destinationLeftDelta > 1.0e-4f || playbackLeftDelta > 1.0e-4f || playbackWidthDelta > 1.0e-4f) {
        std::fprintf(stderr,
                     "[timeline-layout-test] Horizontal jump in %s: dOne=%.4f dMode=%.4f dModeW=%.4f dFast=%.4f "
                     "dFastW=%.4f dStep=%.4f dAge=%.4f dProgress=%.4f dProgressW=%.4f dEstimateX=%.4f dEstimateW=%.4f "
                     "dDestX=%.4f dPlaybackX=%.4f dPlaybackW=%.4f\n",
                     stateLabel, oneDelta, modeDelta, modeWidthDelta, fastDelta, fastWidthDelta, stepDelta, ageDelta,
                     progressDelta, progressWidthDelta, estimateLeftDelta, estimateWidthDelta, destinationLeftDelta,
                     playbackLeftDelta, playbackWidthDelta);
        return false;
    }
    return true;
}

bool clickTimelineAndWait(render::device::GraphicsDevice& graphics, ui::DiagnosticHud& desktop, DesktopScene& scene,
                          const char* identifier) {
    const auto bounds = readElementBoundsLogical(desktop, identifier);
    const float centerX = bounds.left + bounds.width * 0.5f;
    const float centerY = bounds.top + bounds.height * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY);
    return waitPlanetReady(scene.planet) && drawTestFrame(graphics, desktop, scene);
}

bool verifyDayTimeToggleInvariance(render::device::GraphicsDevice& graphics, ui::DiagnosticHud& desktop,
                                   DesktopScene& scene, const TimelineAnchors& baseline,
                                   const std::string& expectedSettledAge) {
    if (!clickTimelineAndWait(graphics, desktop, scene, "timeMode")) {
        return false;
    }
    const auto entered = scene.planet.read();
    auto* generationProgressElement = desktop.document()->GetElementById("generationProgress");
    if (!entered.snapshot || entered.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime ||
        desktop.document()->GetElementById("timeMode")->GetInnerRML() != "Deep Time" ||
        desktop.document()->GetElementById("two")->GetInnerRML() != "+1h" || !generationProgressElement ||
        generationProgressElement->IsVisible(true) ||
        !anchorsMatchExactly(baseline, measureTimelineAnchors(desktop), "DayTimePaused", false)) {
        return false;
    }
    if (!clickTimelineAndWait(graphics, desktop, scene, "two")) {
        return false;
    }
    const std::string ageText = desktop.document()->GetElementById("age")->GetInnerRML();
    if (scene.planet.read().snapshot->sample->time.elapsedSeconds !=
            entered.snapshot->sample->time.elapsedSeconds + simulation::time::ExactSeconds{3600} ||
        ageText != (expectedSettledAge + " +1h 00m") || generationProgressElement->IsVisible(true) ||
        !anchorsMatchExactly(baseline, measureTimelineAnchors(desktop), "DayTimePlusHour", false)) {
        return false;
    }
    if (!clickTimelineAndWait(graphics, desktop, scene, "timeMode")) {
        return false;
    }
    return scene.planet.read().snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
           desktop.document()->GetElementById("timeMode")->GetInnerRML() == "Day Time" &&
           desktop.document()->GetElementById("two")->GetInnerRML() == "+2" &&
           generationProgressElement->IsVisible(true) && generationProgressElement->GetInnerRML() == "100%" &&
           anchorsMatchExactly(baseline, measureTimelineAnchors(desktop), "ReturnedToDeepTime");
}

bool waitReachedStep(PlanetControl& planet, std::uint64_t minimumStep) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while (std::chrono::steady_clock::now() < deadline) {
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot &&
            status.snapshot->sample->time.step >= minimumStep) {
            return true;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

void saveTimelineComparisonStrip(const SDL_Surface& pausedSurface, const SDL_Surface& runningSurface,
                                 const SDL_Surface& advancedSurface, const std::filesystem::path& outputPath) {
    constexpr int barHeight = 64;
    const int width = pausedSurface.w;
    auto* combined = SDL_CreateSurface(width, barHeight * 3, SDL_PIXELFORMAT_RGB24);
    if (!combined) {
        return;
    }
    const auto blitBar = [&](const SDL_Surface& source, int destinationY) {
        const SDL_Rect sourceRectangle{0, source.h - barHeight, width, barHeight};
        const SDL_Rect destinationRectangle{0, destinationY, width, barHeight};
        SDL_BlitSurface(const_cast<SDL_Surface*>(&source), &sourceRectangle, combined, &destinationRectangle);
    };
    blitBar(pausedSurface, 0);
    blitBar(runningSurface, barHeight);
    blitBar(advancedSurface, barHeight * 2);
    SDL_SavePNG(combined, outputPath.string().c_str());
    SDL_DestroySurface(combined);
}

bool verifyTimelineAtResolution(render::device::GraphicsDevice& graphics, int widthPixels, int heightPixels,
                                float expectedPlaybackWidth, bool captureComparison) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, widthPixels, heightPixels, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.05;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
        scene.releaseRenderResources();
        return false;
    }

    PresentedFrame pausedFrame;
    if (drawDesktop(graphics, desktop, &pausedFrame, &scene) != DesktopFrameResult::Complete) {
        scene.releaseRenderResources();
        return false;
    }
    auto* playbackElement = desktop.document()->GetElementById("playback");
    auto* stepElement = desktop.document()->GetElementById("step");
    auto* generationProgressElement = desktop.document()->GetElementById("generationProgress");
    if (desktop.document()->GetElementById("phaseBadge") != nullptr ||
        desktop.document()->GetElementById("runTo") != nullptr || !playbackElement ||
        !playbackElement->IsVisible(true) || !playbackElement->IsClassSet("inactive") ||
        playbackElement->IsClassSet("primary") || playbackElement->GetInnerRML() != "Run" || !stepElement ||
        stepElement->GetInnerRML() != "0 / 4568" || !generationProgressElement ||
        !generationProgressElement->IsVisible(true) || generationProgressElement->GetInnerRML() != "0.0%") {
        std::fprintf(stderr,
                     "[timeline-layout-test] Expected streamlined timeline (no #phaseBadge/#runTo, step='0 / 4568', "
                     "generationProgress='0.0%%', inactive 'Run' #playback at Step 0).\n");
        scene.releaseRenderResources();
        return false;
    }
    const TimelineAnchors baseline = measureTimelineAnchors(desktop);
    const bool targetVisible = desktop.document()->GetElementById("targetControls")->IsVisible(true);
    const bool progressOverlapsEstimate =
        baseline.progress.left + baseline.progress.width > baseline.generationProgress.left + 0.5f;
    const bool estimateOverlapsTarget =
        targetVisible &&
        (baseline.generationProgress.left + baseline.generationProgress.width > baseline.destination.left + 0.5f);
    const bool playbackOverflowsViewport =
        targetVisible && (baseline.playback.left + baseline.playback.width > static_cast<float>(widthPixels) + 0.5f);
    const bool playbackToRightOfDestination = baseline.playback.left > baseline.destination.left + 1.0f;
    if (std::abs(baseline.playback.width - expectedPlaybackWidth) > 0.5f || baseline.progress.width < 12.0f ||
        baseline.generationProgress.width < 80.0f || progressOverlapsEstimate || estimateOverlapsTarget ||
        playbackOverflowsViewport || !playbackToRightOfDestination) {
        std::fprintf(stderr,
                     "[timeline-layout-test] Unexpected fixed widths or overflow at %dx%d: playback=%.2f "
                     "progress=[%.1f, %.1f] estimate=[%.1f, %.1f] destX=%.1f playbackRight=%.1f\n",
                     widthPixels, heightPixels, baseline.playback.width, baseline.progress.left,
                     baseline.progress.left + baseline.progress.width, baseline.generationProgress.left,
                     baseline.generationProgress.left + baseline.generationProgress.width, baseline.destination.left,
                     baseline.playback.left + baseline.playback.width);
        scene.releaseRenderResources();
        return false;
    }

    // Enter Running state toward a distant target so we capture active Pause on far right.
    if (!scene.planet.runTo(4568U)) {
        scene.releaseRenderResources();
        return false;
    }
    PresentedFrame runningFrame;
    if (drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
        scene.releaseRenderResources();
        return false;
    }
    const TimelineAnchors runningAnchors = measureTimelineAnchors(desktop);
    const std::string runningProgressText = generationProgressElement->GetInnerRML();
    const bool runningStatePassed =
        playbackElement->IsVisible(true) && playbackElement->IsClassSet("primary") &&
        !playbackElement->IsClassSet("inactive") && playbackElement->GetInnerRML() == "Pause" &&
        generationProgressElement->IsVisible(true) && runningProgressText.find('%') != std::string::npos &&
        runningProgressText.find("·") != std::string::npos && anchorsMatchExactly(baseline, runningAnchors, "Running");

    // Pause before target -> verify active Run, percentage-only display (no ETA), and 0.0 px horizontal shift.
    if (!scene.planet.pause() || !waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    const TimelineAnchors pausedBelowTargetAnchors = measureTimelineAnchors(desktop);
    const std::string pausedProgressText = generationProgressElement->GetInnerRML();
    const bool pausedBelowTargetPassed = playbackElement->IsVisible(true) && playbackElement->IsClassSet("primary") &&
                                         playbackElement->GetInnerRML() == "Run" &&
                                         generationProgressElement->IsVisible(true) && !pausedProgressText.empty() &&
                                         pausedProgressText.back() == '%' &&
                                         pausedProgressText.find("·") == std::string::npos &&
                                         anchorsMatchExactly(baseline, pausedBelowTargetAnchors, "PausedBelowTarget");

    // Ensure we reach at least Step 15 (15 000 000 yr) and settle cleanly at the active targetStep in Paused state.
    const auto postPauseStatus = scene.planet.read();
    const std::uint64_t currentStep = postPauseStatus.snapshot->sample->time.step;
    const std::uint64_t completionTarget =
        currentStep < 15U ? 15U : std::min<std::uint64_t>(currentStep + 1U, postPauseStatus.configuration.stepCount);
    if (!scene.planet.runTo(completionTarget) || !waitReachedStep(scene.planet, completionTarget)) {
        scene.releaseRenderResources();
        return false;
    }
    PresentedFrame stepFifteenFrame;
    if (drawDesktop(graphics, desktop, &stepFifteenFrame, &scene) != DesktopFrameResult::Complete) {
        scene.releaseRenderResources();
        return false;
    }
    const TimelineAnchors stepFifteenAnchors = measureTimelineAnchors(desktop);
    const std::uint64_t settledStep = scene.planet.read().snapshot->sample->time.step;
    const std::string expectedSettledAge =
        ui::ageLabel(engine::planetRun::ExactYears{static_cast<std::int64_t>(settledStep) * 1'000'000LL});
    const std::string stepFifteenAgeText = desktop.document()->GetElementById("age")->GetInnerRML();
    const bool stepFifteenPassed =
        settledStep >= 15U && stepFifteenAgeText == expectedSettledAge && generationProgressElement->IsVisible(true) &&
        generationProgressElement->GetInnerRML() == "100%" && generationProgressElement->IsClassSet("completed") &&
        anchorsMatchExactly(baseline, stepFifteenAnchors, "PausedStep15");
    const bool dayTimeTogglePassed =
        verifyDayTimeToggleInvariance(graphics, desktop, scene, baseline, expectedSettledAge);

    // Sandbox planets hide #generationProgress cleanly without disturbing timeline anchors.
    bool sandboxHiddenPassed = true;
    if (scene.planet.start(makeFastSandboxTestConfiguration(2U)) && waitPlanetReady(scene.planet) &&
        drawTestFrame(graphics, desktop, scene)) {
        sandboxHiddenPassed = !generationProgressElement->IsVisible(true) &&
                              anchorsMatchExactly(baseline, measureTimelineAnchors(desktop), "SandboxHidden", false);
    } else {
        sandboxHiddenPassed = false;
    }

    if (captureComparison) {
        if (const char* captureDirectory = std::getenv("DERIVEAN_CAPTURE_OPTICS_DIR");
            captureDirectory && *captureDirectory != '\0') {
            const auto pausedSurface = pausedFrame.download();
            const auto runningSurface = runningFrame.download();
            const auto advancedSurface = stepFifteenFrame.download();
            if (pausedSurface && runningSurface && advancedSurface) {
                std::filesystem::create_directories(captureDirectory);
                saveTimelineComparisonStrip(*pausedSurface, *runningSurface, *advancedSurface,
                                            std::filesystem::path(captureDirectory) /
                                                "04_timeline_locked_paused_vs_running.png");
            }
        }
    }

    const bool resolutionPassed = runningStatePassed && pausedBelowTargetPassed && stepFifteenPassed &&
                                  dayTimeTogglePassed && sandboxHiddenPassed;
    std::printf("[timeline-layout-test] %dx%d oneX=%.1f progress=[%.1f,%.1f] estimate=[%.1f,%.1f] playbackX=%.1f "
                "shift=0.0px passed=%d\n",
                widthPixels, heightPixels, baseline.stepOne.left, baseline.progress.left,
                baseline.progress.left + baseline.progress.width, baseline.generationProgress.left,
                baseline.generationProgress.left + baseline.generationProgress.width, baseline.playback.left,
                resolutionPassed ? 1 : 0);
    scene.releaseRenderResources();
    return resolutionPassed;
}

bool verifyCompactPlanetaryAgeFormatting() {
    using engine::planetRun::ExactYears;
    using simulation::chronology::secondsPerJulianDay;
    using simulation::chronology::secondsPerJulianYear;
    using simulation::time::ExactSeconds;
    using simulation::time::SampleTime;
    using simulation::time::TimeMode;

    const auto checkText = [](const std::string& actual, const char* expected) {
        if (actual != expected) {
            std::fprintf(stderr, "[timeline-layout-test] Compact age mismatch: got='%s' expected='%s'\n",
                         actual.c_str(), expected);
            return false;
        }
        return true;
    };

    bool passed = true;
    passed &= checkText(ui::ageLabel(ExactYears{0}), "0 yr");
    passed &= checkText(ui::ageLabel(ExactYears{250}), "250 yr");
    passed &= checkText(ui::ageLabel(ExactYears{1'000}), "1 kyr");
    passed &= checkText(ui::ageLabel(ExactYears{12'500}), "12.5 kyr");
    passed &= checkText(ui::ageLabel(ExactYears{250'000}), "250 kyr");
    passed &= checkText(ui::ageLabel(ExactYears{1'250'000}), "1.25 Myr");
    passed &= checkText(ui::ageLabel(ExactYears{5'000'000}), "5 Myr");
    passed &= checkText(ui::ageLabel(ExactYears{149'250'000}), "149.25 Myr");
    passed &= checkText(ui::ageLabel(ExactYears{1'000'000'000}), "1 Gyr");
    passed &= checkText(ui::ageLabel(ExactYears{1'250'000'000}), "1.25 Gyr");
    passed &= checkText(ui::ageLabel(ExactYears{std::int64_t{4'568'000'000}}), "4.57 Gyr");

    const std::int64_t fiveMyrSeconds = 5'000'000LL * static_cast<std::int64_t>(secondsPerJulianYear);
    SampleTime dayTimeDays{};
    dayTimeDays.mode = TimeMode::DayTime;
    dayTimeDays.elapsedSeconds =
        ExactSeconds{fiveMyrSeconds + 2LL * static_cast<std::int64_t>(secondsPerJulianDay) + 4LL * 3600LL};
    passed &= checkText(ui::timelineAgeLabel(dayTimeDays), "5 Myr +2d 4h");

    SampleTime dayTimeSeconds{};
    dayTimeSeconds.mode = TimeMode::DayTime;
    dayTimeSeconds.elapsedSeconds = ExactSeconds{fiveMyrSeconds + 12LL};
    passed &= checkText(ui::timelineAgeLabel(dayTimeSeconds), "5 Myr +12s");
    return passed;
}

} // namespace

bool verifyTimelineLayoutInvariance(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyDeepTimeProgressEstimatorContracts() || !verifyCompactPlanetaryAgeFormatting()) {
        return false;
    }
    bool desktopPassed = false;
    if (SDL_Window* hiddenDesktopWindow = SDL_CreateWindow("DeRivean Timeline Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice desktopGraphics;
        if (desktopGraphics.initialize(hiddenDesktopWindow)) {
            desktopPassed = verifyTimelineAtResolution(desktopGraphics, 1280, 720, 78.0f, true);
            desktopGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenDesktopWindow);
    }
    bool mediumPassed = false;
    if (SDL_Window* hiddenMediumWindow =
            SDL_CreateWindow("DeRivean Timeline Medium Test", 768, 480, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice mediumGraphics;
        if (mediumGraphics.initialize(hiddenMediumWindow)) {
            mediumPassed = verifyTimelineAtResolution(mediumGraphics, 768, 480, 70.0f, false);
            mediumGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenMediumWindow);
    }
    const bool narrowPassed = verifyTimelineAtResolution(graphicsDevice, 640, 360, 64.0f, false);
    return desktopPassed && mediumPassed && narrowPassed;
}

} // namespace derivean::application::test
