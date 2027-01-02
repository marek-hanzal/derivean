#include "application/service/SandboxApplication.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "checklist/fn/FormatSandboxChecklistBugReport.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"

#include <SDL3/SDL_clipboard.h>
#include <algorithm>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::sandbox {

render::device::HighDynamicRangePreference SandboxApplication::effectiveHighDynamicRangePreference() const noexcept {
    return world_.requestedHighDynamicRangePreference().value_or(userHighDynamicRangePreference_);
}

render::device::SwapchainColorSpaceConfiguration SandboxApplication::effectiveDisplayColorSpaceConfiguration()
    const noexcept {
    auto configuration = graphicsDevice_.swapchainColorSpaceConfiguration();
    if (!graphicsInitialized_) {
        configuration.preference = effectiveHighDynamicRangePreference();
    }
    return configuration;
}

void SandboxApplication::synchronizeEffectiveHighDynamicRangePreference() {
    if (!graphicsInitialized_) {
        return;
    }
    const auto targetPreference = effectiveHighDynamicRangePreference();
    if (graphicsDevice_.highDynamicRangePreference() != targetPreference) {
        static_cast<void>(graphicsDevice_.configureSwapchainColorSpace(targetPreference));
    }
}

void SandboxApplication::applyHighDynamicRangePreference(render::device::HighDynamicRangePreference preference) {
    userHighDynamicRangePreference_ = preference;
    world_.clearRequestedHighDynamicRangePreference();
    synchronizeEffectiveHighDynamicRangePreference();
    synchronizeInterface();
}

void SandboxApplication::toggleHighDynamicRangePreference() {
    const auto currentPreference = effectiveDisplayColorSpaceConfiguration().preference;
    const auto nextPreference = currentPreference == render::device::HighDynamicRangePreference::Automatic
                                    ? render::device::HighDynamicRangePreference::ForceSdr
                                    : render::device::HighDynamicRangePreference::Automatic;
    applyHighDynamicRangePreference(nextPreference);
    const auto configuration = effectiveDisplayColorSpaceConfiguration();
    showToast(std::format("Display output: {} (pref: {})",
                          render::device::displayOutputModeShortBadge(configuration.activeOutputMode),
                          render::device::highDynamicRangePreferenceIdentifier(configuration.preference)));
}

void SandboxApplication::selectSceneInteractive(std::size_t sceneIndex) {
    if (auto outcome = world_.selectScene(sceneIndex); !outcome) {
        showToast(outcome.error(), true);
        return;
    }
    pendingImmediateExposureSnap_ = true;
    surfaceInspectorVisible_ = false;
    surfaceInspectionReport_.reset();
    ++surfaceInspectionReportRevision_;
    synchronizeEffectiveHighDynamicRangePreference();
    synchronizeInterface();
    showToast("Teleported to " + std::string(world_.activeSceneDescriptor().displayName));
}

void SandboxApplication::resetActivePoseAndSynchronize() {
    if (const auto outcome = world_.resetActiveScenePose(); !outcome) {
        showToast(outcome.error(), true);
        return;
    }
    pendingImmediateExposureSnap_ = true;
    synchronizeEffectiveHighDynamicRangePreference();
    synchronizeInterface();
    const std::string_view activeName =
        world_.checklistState().checklistSceneActive
            ? lookupSandboxChecklistItem(world_.checklistState().activeItemIndex).displayName
            : world_.activeSceneDescriptor().displayName;
    showToast("Reset camera pose for " + std::string(activeName));
}

SandboxWorldController::Result SandboxApplication::selectChecklistItem(std::size_t itemIndex, std::size_t variantIndex,
                                                                       bool switchToChecklistTab) {
    auto outcome = world_.selectChecklistItem(itemIndex, variantIndex);
    if (!outcome) {
        return outcome;
    }
    pendingImmediateExposureSnap_ = true;
    surfaceInspectorVisible_ = false;
    surfaceInspectionReport_.reset();
    ++surfaceInspectionReportRevision_;
    synchronizeEffectiveHighDynamicRangePreference();
    if (switchToChecklistTab) {
        userInterface_.setActiveDrawerTab(SandboxDrawerTab::VisualChecklist);
    }
    synchronizeInterface();
    return {};
}

bool SandboxApplication::captureChecklistBugScreenshot(std::size_t itemIndex, std::filesystem::path& outputPathOut) {
    outputPathOut.clear();
    if (!graphicsInitialized_) {
        if (!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) {
            std::fprintf(stderr, "[sandbox] Headless SDL video init failed during bug capture: %s\n", SDL_GetError());
            return false;
        }
        if (!initializeGraphicsAndSubsystems(nullptr, activeOptions_.viewportWidthPixels,
                                             activeOptions_.viewportHeightPixels, 1.0f, true)) {
            return false;
        }
    }

    std::uint32_t widthPixels = 1U;
    std::uint32_t heightPixels = 1U;
    resolveActiveTargetPixelDimensions(widthPixels, heightPixels);
    SDL_GPUTexture* colorTarget = offscreenTarget_.prepare(
        graphicsDevice_.deviceHandle(), graphicsDevice_.swapchainFormat(), widthPixels, heightPixels);
    if (colorTarget == nullptr) {
        return false;
    }

    const bool hideOverlay = activeOptions_.hideUserInterface || activeWindow_ == nullptr;
    constexpr int minimumWarmupFrames = 4;
    constexpr int maximumConvergenceFrames = 32;
    for (int frameIndex = 0; frameIndex < maximumConvergenceFrames; ++frameIndex) {
        if (!renderFrameToTexture(colorTarget, widthPixels, heightPixels, hideOverlay, true)) {
            return false;
        }
        if (frameIndex + 1 >= minimumWarmupFrames && !surfaceRenderer_.hasPendingProgressiveChunks()) {
            break;
        }
    }

    const auto surface = offscreenTarget_.downloadRgb24();
    if (!surface) {
        return false;
    }

    const SandboxChecklistItemDescriptor& item = lookupSandboxChecklistItem(itemIndex);
    const std::filesystem::path outputDirectory = std::filesystem::path(".out") / "sandbox" / "checklist";
    const std::filesystem::path outputPath =
        outputDirectory / std::format("bug_{}_{}.png", item.identifier, ++checklistBugScreenshotSequence_);
    std::string errorMessage;
    if (!render::device::writeSurfaceToPngFile(surface.get(), outputPath, &errorMessage)) {
        std::fprintf(stderr, "[sandbox] Checklist bug screenshot export failed: %s\n", errorMessage.c_str());
        return false;
    }
    outputPathOut = outputPath;
    return true;
}

SandboxWorldController::Result SandboxApplication::applyChecklistItemStatus(std::size_t itemIndex,
                                                                            SandboxChecklistStatus status,
                                                                            bool captureBugArtifacts) {
    if (itemIndex >= sandboxChecklistItemCount) {
        return std::unexpected("Checklist item index out of range.");
    }
    if (status == SandboxChecklistStatus::Failed && captureBugArtifacts) {
        const bool alreadyActiveItem =
            world_.checklistState().checklistSceneActive && world_.checklistState().activeItemIndex == itemIndex;
        if (!alreadyActiveItem) {
            if (auto selected = selectChecklistItem(itemIndex, 0U, false); !selected) {
                return selected;
            }
        }
    }

    auto outcome = world_.setChecklistItemStatus(itemIndex, status);
    if (!outcome) {
        return outcome;
    }
    const SandboxChecklistItemDescriptor& item = lookupSandboxChecklistItem(itemIndex);

    if (status == SandboxChecklistStatus::Failed && captureBugArtifacts) {
        synchronizeInterface();
        std::filesystem::path screenshotPath;
        const bool captured = captureChecklistBugScreenshot(itemIndex, screenshotPath);
        const std::size_t variantIndex =
            (world_.checklistState().checklistSceneActive && world_.checklistState().activeItemIndex == itemIndex)
                ? world_.checklistState().activeVariantIndex
                : 0U;
        const std::string reportText =
            formatSandboxChecklistBugReport(itemIndex, variantIndex, world_, effectiveDisplayColorSpaceConfiguration(),
                                            captured ? screenshotPath : std::filesystem::path("<capture-failed>"));
        world_.recordChecklistBugArtifact(captured ? screenshotPath.string() : std::string{}, reportText);

        bool copiedClipboard = false;
        if (SDL_WasInit(SDL_INIT_VIDEO)) {
            copiedClipboard = SDL_SetClipboardText(reportText.c_str());
        }
        synchronizeInterface();
        if (captured && copiedClipboard) {
            showToast("BUG saved " + screenshotPath.filename().string() + " · repro copied to clipboard", true);
        } else if (captured) {
            showToast("BUG saved " + screenshotPath.filename().string(), true);
        } else if (copiedClipboard) {
            showToast("BUG logged (repro copied to clipboard)", true);
        } else {
            showToast("BUG logged (screenshot & clipboard unavailable)", true);
        }
        return {};
    }

    synchronizeInterface();
    if (status == SandboxChecklistStatus::Passed) {
        showToast("Marked OK: " + std::string(item.displayName));
    } else if (status == SandboxChecklistStatus::Failed) {
        showToast("Marked BUG: " + std::string(item.displayName), true);
    } else {
        showToast("Cleared status: " + std::string(item.displayName));
    }
    return {};
}

void SandboxApplication::navigateChecklistByDelta(int delta) {
    const std::size_t currentIndex = world_.checklistState().activeItemIndex;
    const std::size_t wrappedIndex = (currentIndex + sandboxChecklistItemCount +
                                      static_cast<std::size_t>((delta % static_cast<int>(sandboxChecklistItemCount)) +
                                                               static_cast<int>(sandboxChecklistItemCount))) %
                                     sandboxChecklistItemCount;
    if (auto outcome = selectChecklistItem(wrappedIndex, 0U, true); !outcome) {
        showToast(outcome.error(), true);
    } else {
        const auto& item = lookupSandboxChecklistItem(wrappedIndex);
        showToast(std::format("Checklist {}/{}: {}", wrappedIndex + 1U, sandboxChecklistItemCount, item.displayName));
    }
}

} // namespace derivean::sandbox
