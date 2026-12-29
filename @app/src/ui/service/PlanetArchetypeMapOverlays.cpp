#include "planet/service/PlanetControl.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "ui/planet/fn/ArchetypeMapOverlays.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/MapOverlayFormatting.hpp"
#include "ui/planet/fn/ProjectArchetypePins.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_timer.h>
#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::terrainArchetypes::archetypeIdentifierFromKey;
using engine::terrainArchetypes::archetypeIdentifierIndex;
using engine::terrainArchetypes::PlanetArchetypeCatalog;

[[nodiscard]] const ProjectedArchetypePin* findProjectedPinByStableIdentifier(
    const std::vector<ProjectedArchetypePin>& projectedPins, const PlanetArchetypeCatalog* catalog,
    std::string_view stableIdentifier) noexcept {
    if (catalog == nullptr || stableIdentifier.empty()) {
        return nullptr;
    }
    for (const ProjectedArchetypePin& projected : projectedPins) {
        if (projected.catalogIndex < catalog->pins.size() &&
            catalog->pins[projected.catalogIndex].stableIdentifier == stableIdentifier) {
            return &projected;
        }
    }
    return nullptr;
}

} // namespace

void DiagnosticHud::closeArchetypePopover() {
    if (!mapOverlay_.openArchetypePopoverPinIdentifier.empty()) {
        mapOverlay_.openArchetypePopoverPinIdentifier.clear();
        mapOverlay_.lastActivatedArchetypePinCatalogIndex.reset();
        refreshMapOverlays();
    }
}

void DiagnosticHud::toggleArchetypesPanel() {
    panelVisibility_.archetypesPanelVisible = !panelVisibility_.archetypesPanelVisible;
    if (panelVisibility_.archetypesPanelVisible) {
        panelVisibility_.legendPanelVisible = false;
        panelVisibility_.mapLayersPanelVisible = false;
        mapOverlay_.archetypePinsMutedInPanel = false;
    }
    refreshMapOverlays();
}

void DiagnosticHud::refreshArchetypeMapOverlays(double stageWidthLogical, double stageHeightLogical,
                                                bool inMapOrOrbital) {
    if (document_ == nullptr) {
        return;
    }
    auto& overlay = mapOverlay_;
    const auto& visibility = panelVisibility_;
    if (!inMapOrOrbital) {
        overlay.visibleArchetypePins.clear();
        renderArchetypePinLayer(*document_, nullptr, {}, {}, false);
        renderArchetypePopover(*document_, nullptr, nullptr, 0.0, 0.0, false);
        renderArchetypesPanel(*document_, nullptr, overlay.enabledArchetypes, false, std::nullopt, false);
        return;
    }

    const bool pinsVisibleNow = archetypePinsVisible();
    if (pinsVisibleNow && overlay.lastArchetypeCatalog != nullptr && !overlay.lastArchetypeCatalog->pins.empty()) {
        overlay.visibleArchetypePins =
            projectArchetypePins(*overlay.lastArchetypeCatalog, overlay.enabledArchetypes, overlay.lastOverlayView,
                                 stageWidthLogical, stageHeightLogical);
    } else {
        overlay.visibleArchetypePins.clear();
    }

    const ProjectedArchetypePin* activePin = findProjectedPinByStableIdentifier(
        overlay.visibleArchetypePins, overlay.lastArchetypeCatalog.get(), overlay.openArchetypePopoverPinIdentifier);
    if (activePin == nullptr) {
        overlay.openArchetypePopoverPinIdentifier.clear();
    }

    element(*document_, "toggleArchetypesPanel").SetClass("chosen", visibility.archetypesPanelVisible);
    renderArchetypePinLayer(*document_, overlay.lastArchetypeCatalog.get(), overlay.visibleArchetypePins,
                            activePin != nullptr ? overlay.openArchetypePopoverPinIdentifier : std::string_view{},
                            pinsVisibleNow);
    renderArchetypePopover(*document_, overlay.lastArchetypeCatalog.get(), activePin, stageWidthLogical,
                           stageHeightLogical, pinsVisibleNow && activePin != nullptr);
    renderArchetypesPanel(*document_, overlay.lastArchetypeCatalog.get(), overlay.enabledArchetypes, pinsVisibleNow,
                          overlay.lastSelectedColumnIndex, visibility.archetypesPanelVisible);
}

bool DiagnosticHud::handleArchetypeMapOverlayAction(const std::string& action) {
    auto& overlay = mapOverlay_;
    if (action == "toggleArchetypesPanel") {
        toggleArchetypesPanel();
        return true;
    }
    if (action == "closeArchetypesPanel") {
        panelVisibility_.archetypesPanelVisible = false;
        refreshMapOverlays();
        return true;
    }
    if (action == "closeArchetypePopover") {
        closeArchetypePopover();
        return true;
    }
    if (action == "archetypeFilterAll" || action == "archetypeFilterNone") {
        const bool enableAll = action == "archetypeFilterAll";
        overlay.enabledArchetypes.fill(enableAll);
        if (enableAll) {
            overlay.archetypePinsMutedInPanel = false;
        } else {
            overlay.openArchetypePopoverPinIdentifier.clear();
            overlay.lastActivatedArchetypePinCatalogIndex.reset();
        }
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleArchetypePins") {
        if (archetypePinsVisible()) {
            overlay.archetypePinsVisible = false;
            overlay.archetypePinsMutedInPanel = true;
            overlay.openArchetypePopoverPinIdentifier.clear();
            overlay.lastActivatedArchetypePinCatalogIndex.reset();
        } else {
            overlay.archetypePinsVisible = true;
            overlay.archetypePinsMutedInPanel = false;
        }
        refreshMapOverlays();
        return true;
    }
    if (action.starts_with("archetypeFilter_")) {
        if (const auto identifier = archetypeIdentifierFromKey(std::string_view{action}.substr(16U)); identifier) {
            const std::size_t slotIndex = archetypeIdentifierIndex(*identifier);
            overlay.enabledArchetypes[slotIndex] = !overlay.enabledArchetypes[slotIndex];
            if (overlay.enabledArchetypes[slotIndex]) {
                overlay.archetypePinsMutedInPanel = false;
            }
            refreshMapOverlays();
        }
        return true;
    }

    const auto travelToArchetypeCatalogIndex = [this](std::size_t catalogIndex) {
        if (planet_ == nullptr || mapOverlay_.lastArchetypeCatalog == nullptr ||
            catalogIndex >= mapOverlay_.lastArchetypeCatalog->pins.size()) {
            return;
        }
        auto outcome = planet_->travelToArchetypePin(mapOverlay_.lastArchetypeCatalog->pins[catalogIndex]);
        if (outcome) {
            panelVisibility_.surfaceModeActive = planet_->surfaceActive();
            panelVisibility_.surfaceMapOverlayOpen = planet_->surfaceMapOverlayOpen();
            closeAllMapOverlays();
            updateLayout();
        }
        setFeedback(outcome ? std::string{} : outcome.error());
    };

    const auto checkDoubleActivation = [&overlay](std::size_t catalogIndex, std::uint64_t nowNanoseconds) noexcept {
        constexpr std::uint64_t doubleClickWindowNanoseconds = 380'000'000U;
        return overlay.lastActivatedArchetypePinCatalogIndex == catalogIndex &&
               overlay.lastActivatedArchetypePinNanoseconds > 0U &&
               nowNanoseconds >= overlay.lastActivatedArchetypePinNanoseconds &&
               (nowNanoseconds - overlay.lastActivatedArchetypePinNanoseconds) <= doubleClickWindowNanoseconds;
    };

    if (const auto visibleIndex = parseUnsignedIndexSuffix(action, "archetypePin_"); visibleIndex) {
        if (*visibleIndex < overlay.visibleArchetypePins.size() && overlay.lastArchetypeCatalog != nullptr) {
            const std::size_t catalogIndex = overlay.visibleArchetypePins[*visibleIndex].catalogIndex;
            if (catalogIndex < overlay.lastArchetypeCatalog->pins.size()) {
                const auto& pin = overlay.lastArchetypeCatalog->pins[catalogIndex];
                const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
                if (checkDoubleActivation(catalogIndex, nowNanoseconds)) {
                    overlay.lastActivatedArchetypePinCatalogIndex.reset();
                    overlay.lastActivatedArchetypePinNanoseconds = 0U;
                    travelToArchetypeCatalogIndex(catalogIndex);
                } else {
                    overlay.lastActivatedArchetypePinCatalogIndex = catalogIndex;
                    overlay.lastActivatedArchetypePinNanoseconds = nowNanoseconds;
                    overlay.openPopoverPointIdentifier.clear();
                    overlay.lastFocusedPopoverCatalogIndex.reset();
                    overlay.bolidePopoverOpen = false;
                    if (overlay.openArchetypePopoverPinIdentifier == pin.stableIdentifier) {
                        overlay.openArchetypePopoverPinIdentifier.clear();
                    } else {
                        overlay.openArchetypePopoverPinIdentifier = pin.stableIdentifier;
                    }
                    refreshMapOverlays();
                }
            }
        }
        return true;
    }

    if (const auto catalogIndex = parseUnsignedIndexSuffix(action, "archetypeListFocus_"); catalogIndex) {
        if (planet_ != nullptr && overlay.lastArchetypeCatalog != nullptr &&
            *catalogIndex < overlay.lastArchetypeCatalog->pins.size()) {
            const auto& pin = overlay.lastArchetypeCatalog->pins[*catalogIndex];
            const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
            if (checkDoubleActivation(*catalogIndex, nowNanoseconds)) {
                overlay.lastActivatedArchetypePinCatalogIndex.reset();
                overlay.lastActivatedArchetypePinNanoseconds = 0U;
                travelToArchetypeCatalogIndex(*catalogIndex);
            } else {
                overlay.lastActivatedArchetypePinCatalogIndex = catalogIndex;
                overlay.lastActivatedArchetypePinNanoseconds = nowNanoseconds;
                overlay.openPopoverPointIdentifier.clear();
                overlay.lastFocusedPopoverCatalogIndex.reset();
                overlay.bolidePopoverOpen = false;
                overlay.archetypePinsMutedInPanel = false;
                overlay.openArchetypePopoverPinIdentifier = pin.stableIdentifier;
                auto outcome = planet_->focusArchetypePin(pin, true);
                setFeedback(outcome ? std::string{} : outcome.error());
                refreshMapOverlays();
            }
        }
        return true;
    }

    if (const auto catalogIndex = parseUnsignedIndexSuffix(action, "archetypeTravel_"); catalogIndex) {
        travelToArchetypeCatalogIndex(*catalogIndex);
        return true;
    }
    if (const auto catalogIndex = parseUnsignedIndexSuffix(action, "archetypeListTravel_"); catalogIndex) {
        travelToArchetypeCatalogIndex(*catalogIndex);
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
