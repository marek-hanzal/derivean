// Cohesive HUD archive browser and storage status presentation (285 lines): owns storage button availability,
// archive/checkpoint picker list rendering, and quick-save/load action dispatch on DiagnosticHud.
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/constant/NoticeTimings.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <SDL3/SDL_timer.h>
#include <charconv>
#include <format>
#include <string>

namespace derivean::application::ui {
namespace {

[[nodiscard]] std::string formatAgeLabel(double ageYears) {
    if (ageYears >= 1.0e9) {
        return std::format("{:.3f} Gyr", ageYears * 1.0e-9);
    }
    if (ageYears >= 1.0e6) {
        return std::format("{:.1f} Myr", ageYears * 1.0e-6);
    }
    return std::format("{:.0f} yr", ageYears);
}

template <typename UnsignedInteger>
[[nodiscard]] std::optional<UnsignedInteger> parseTrailingUnsigned(std::string_view suffix) noexcept {
    if (suffix.empty()) {
        return std::nullopt;
    }
    UnsignedInteger parsed = 0U;
    const auto result = std::from_chars(suffix.data(), suffix.data() + suffix.size(), parsed);
    if (result.ec != std::errc{} || result.ptr != suffix.data() + suffix.size()) {
        return std::nullopt;
    }
    return parsed;
}

} // namespace

void DiagnosticHud::clearStorageNotice() {
    noticeBanner_.storageNoticeDeadlineNanoseconds.reset();
    auto& notice = element(*document_, "storageNotice");
    notice.SetClass("error", false);
    notice.SetClass("pending", false);
    label(*document_, "storageNoticeText", "");
    show(*document_, "storageNotice", false);
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::showStorageNotice(const std::string& message, bool isError) {
    auto& notice = element(*document_, "storageNotice");
    notice.SetClass("error", isError);
    notice.SetClass("pending", false);
    label(*document_, "storageNoticeText", message);
    show(*document_, "storageNotice", !message.empty());
    if (message.empty()) {
        noticeBanner_.storageNoticeDeadlineNanoseconds.reset();
    } else {
        noticeBanner_.storageNoticeDeadlineNanoseconds =
            SDL_GetTicksNS() + (isError ? errorNoticeDurationNanoseconds : infoNoticeDurationNanoseconds);
    }
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::requestQuit() {
    running_ = false;
}

void DiagnosticHud::updateStorageButtons(bool refreshDirectoryListing) {
    const bool hasCommittedSnapshot = planet_ != nullptr && planet_->read().snapshot != nullptr;
    if (planet_ == nullptr) {
        archiveBrowser_.hasSavedArchives = false;
        archiveBrowser_.archiveAvailabilityLoaded = false;
        archiveBrowser_.lastObservedStorageGeneration = 0U;
    } else {
        const std::uint64_t currentGeneration = planet_->storageGeneration();
        const bool generationChanged = currentGeneration != archiveBrowser_.lastObservedStorageGeneration;
        if (refreshDirectoryListing || !archiveBrowser_.archiveAvailabilityLoaded || generationChanged) {
            archiveBrowser_.hasSavedArchives = !planet_->listSavedPlanetArchives().empty();
            archiveBrowser_.archiveAvailabilityLoaded = true;
            archiveBrowser_.lastObservedStorageGeneration = currentGeneration;
        }
    }
    element(*document_, "menuSavePlanet").SetClass("inactive", !hasCommittedSnapshot);
    element(*document_, "loadPlanet").SetClass("inactive", !archiveBrowser_.hasSavedArchives);
    element(*document_, "menuLoadPlanet").SetClass("inactive", !archiveBrowser_.hasSavedArchives);
}

void DiagnosticHud::openArchiveBrowser() {
    if (planet_ == nullptr) {
        return;
    }
    archiveBrowser_.archives = planet_->listSavedPlanetArchives();
    archiveBrowser_.hasSavedArchives = !archiveBrowser_.archives.empty();
    archiveBrowser_.archiveAvailabilityLoaded = true;
    archiveBrowser_.lastObservedStorageGeneration = planet_->storageGeneration();
    element(*document_, "loadPlanet").SetClass("inactive", !archiveBrowser_.hasSavedArchives);
    element(*document_, "menuLoadPlanet").SetClass("inactive", !archiveBrowser_.hasSavedArchives);
    archiveBrowser_.selectedArchiveIndex = 0U;
    archiveBrowser_.selectedCheckpointStep.reset();
    if (!archiveBrowser_.archives.empty() && !archiveBrowser_.archives[0].summary.checkpoints.empty()) {
        archiveBrowser_.selectedCheckpointStep = archiveBrowser_.archives[0].summary.checkpoints.back().step;
    }
    archiveBrowser_.visible = true;
    panelVisibility_.homeMenuVisible = false;
    panelVisibility_.helpVisible = false;
    refreshArchiveBrowser();
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::closeArchiveBrowser() {
    if (!archiveBrowser_.visible) {
        return;
    }
    archiveBrowser_.visible = false;
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::refreshArchiveBrowser() {
    auto& document = *document_;
    const bool hasArchives = !archiveBrowser_.archives.empty();
    show(document, "archiveBrowserEmpty", !hasArchives);
    show(document, "archiveBrowserBody", hasArchives);
    element(document, "confirmLoadArchive").SetClass("inactive", !hasArchives);
    if (!hasArchives) {
        markup(document, "archiveList", "");
        markup(document, "checkpointList", "");
        label(document, "archiveSelectionSummary", "");
        return;
    }

    if (archiveBrowser_.selectedArchiveIndex >= archiveBrowser_.archives.size()) {
        archiveBrowser_.selectedArchiveIndex = 0U;
    }
    std::string archiveMarkup;
    for (std::size_t index = 0U; index < archiveBrowser_.archives.size(); ++index) {
        const auto& item = archiveBrowser_.archives[index];
        const auto& header = item.summary.header;
        const double megabytes = static_cast<double>(item.summary.totalFileSizeBytes) / (1024.0 * 1024.0);
        const bool selected = index == archiveBrowser_.selectedArchiveIndex;
        archiveMarkup +=
            std::format("<button id=\"selectArchive_{}\" class=\"archiveRow{}\"><span>{}</span>"
                        "<span class=\"archiveRowMeta\">Seed {} · L{} · {} ckpt · {:.1f} MB</span></button>",
                        index, selected ? " chosen" : "", Rml::StringUtilities::EncodeRml(item.displayName),
                        static_cast<unsigned long long>(header.seed), header.surfaceRefinements,
                        item.summary.checkpoints.size(), megabytes);
    }
    markup(document, "archiveList", archiveMarkup);

    const auto& selectedArchive = archiveBrowser_.archives[archiveBrowser_.selectedArchiveIndex];
    const auto& checkpoints = selectedArchive.summary.checkpoints;
    if (!archiveBrowser_.selectedCheckpointStep.has_value() && !checkpoints.empty()) {
        archiveBrowser_.selectedCheckpointStep = checkpoints.back().step;
    }

    std::string checkpointMarkup;
    for (auto iterator = checkpoints.rbegin(); iterator != checkpoints.rend(); ++iterator) {
        const auto& entry = *iterator;
        const bool selected =
            archiveBrowser_.selectedCheckpointStep.has_value() && *archiveBrowser_.selectedCheckpointStep == entry.step;
        const bool isFinal = (entry.entryFlags & engine::planetPersistence::checkpointEntryFlagFinalState) != 0U;
        const double megabytes = static_cast<double>(entry.compressedSizeBytes) / (1024.0 * 1024.0);
        checkpointMarkup +=
            std::format("<button id=\"selectCheckpoint_{}\" class=\"checkpointRow{}\"><span>Step {} · {}{}</span>"
                        "<span class=\"archiveRowMeta\">{:.2f} MB</span></button>",
                        static_cast<unsigned long long>(entry.step), selected ? " chosen" : "",
                        static_cast<unsigned long long>(entry.step), formatAgeLabel(entry.ageYears),
                        isFinal ? " · Final" : "", megabytes);
    }
    markup(document, "checkpointList", checkpointMarkup);

    const std::uint64_t chosenStep =
        archiveBrowser_.selectedCheckpointStep.value_or(checkpoints.empty() ? 0U : checkpoints.back().step);
    label(document, "archiveSelectionSummary",
          std::format("{} · Step {}", selectedArchive.displayName, static_cast<unsigned long long>(chosenStep)));
}

bool DiagnosticHud::handleStorageAction(const std::string& action) {
    if (action == "closeArchiveBrowser" || action == "cancelArchiveBrowser") {
        closeArchiveBrowser();
        return true;
    }
    if (action == "savePlanet" || action == "menuSavePlanet") {
        auto saved = planet_->savePlanetArchive();
        if (!saved) {
            showStorageNotice(saved.error(), true);
        } else {
            const double megabytes = static_cast<double>(saved->totalArchiveSizeBytes) / (1024.0 * 1024.0);
            showStorageNotice(std::format("Saved '{}' · Step {} ({} checkpoints, {:.1f} MB)",
                                          engine::planetPersistence::defaultPlanetStorageSlotName,
                                          static_cast<unsigned long long>(saved->checkpointStep),
                                          static_cast<unsigned long long>(saved->checkpointCount), megabytes),
                              false);
            panelVisibility_.homeMenuVisible = false;
            archiveBrowser_.hasSavedArchives = true;
            archiveBrowser_.archiveAvailabilityLoaded = true;
            archiveBrowser_.lastObservedStorageGeneration = planet_->storageGeneration();
            updateStorageButtons(false);
            updateLayout();
        }
        return true;
    }
    if (action == "quickLoadPlanet") {
        auto loaded = planet_->loadPlanetArchive();
        if (!loaded) {
            showStorageNotice(loaded.error(), true);
        } else {
            archiveBrowser_.visible = false;
            panelVisibility_.homeMenuVisible = false;
            showSetup(false);
            showStorageNotice(std::format("Loaded '{}' · Step {} in {:.1f} ms",
                                          engine::planetPersistence::defaultPlanetStorageSlotName,
                                          static_cast<unsigned long long>(loaded->checkpointStep),
                                          loaded->loadDurationMilliseconds),
                              false);
        }
        return true;
    }
    if (action == "loadPlanet" || action == "menuLoadPlanet") {
        openArchiveBrowser();
        return true;
    }
    if (action.starts_with("selectArchive_")) {
        if (auto index = parseTrailingUnsigned<std::size_t>(std::string_view(action).substr(14U));
            index.has_value() && *index < archiveBrowser_.archives.size()) {
            archiveBrowser_.selectedArchiveIndex = *index;
            const auto& checkpoints = archiveBrowser_.archives[*index].summary.checkpoints;
            archiveBrowser_.selectedCheckpointStep =
                checkpoints.empty() ? std::nullopt : std::optional<std::uint64_t>{checkpoints.back().step};
            refreshArchiveBrowser();
            if (context_ != nullptr) {
                context_->Update();
            }
        }
        return true;
    }
    if (action.starts_with("selectCheckpoint_")) {
        if (auto step = parseTrailingUnsigned<std::uint64_t>(std::string_view(action).substr(17U)); step.has_value()) {
            archiveBrowser_.selectedCheckpointStep = step;
            refreshArchiveBrowser();
            if (context_ != nullptr) {
                context_->Update();
            }
        }
        return true;
    }
    if (action == "confirmLoadArchive") {
        if (archiveBrowser_.selectedArchiveIndex >= archiveBrowser_.archives.size()) {
            showStorageNotice("Select a planet archive to load.", true);
            return true;
        }
        const auto& chosen = archiveBrowser_.archives[archiveBrowser_.selectedArchiveIndex];
        PlanetStorageTarget target{};
        if (chosen.slotName.has_value()) {
            target.slotName = *chosen.slotName;
        } else {
            target.archivePath = chosen.summary.archivePath;
        }
        target.checkpointStep = archiveBrowser_.selectedCheckpointStep;
        auto loaded = planet_->loadPlanetArchive(target);
        if (!loaded) {
            showStorageNotice(loaded.error(), true);
        } else {
            archiveBrowser_.visible = false;
            panelVisibility_.homeMenuVisible = false;
            showSetup(false);
            showStorageNotice(std::format("Loaded '{}' · Step {} in {:.1f} ms", chosen.displayName,
                                          static_cast<unsigned long long>(loaded->checkpointStep),
                                          loaded->loadDurationMilliseconds),
                              false);
        }
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
