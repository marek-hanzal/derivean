#pragma once

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "checklist/schema/SandboxChecklistSessionState.hpp"
#include "interface/fn/SandboxInterfaceDispatch.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/StringUtilities.h>
#include <cstddef>
#include <format>
#include <limits>
#include <string>

namespace derivean::sandbox::detail {

struct SandboxChecklistUserInterfaceCache {
    std::size_t cachedVariantsItemIndex = std::numeric_limits<std::size_t>::max();
    std::size_t cachedProgressPercentage = std::numeric_limits<std::size_t>::max();
};

// Populates the Checklist item rows once from the single data-driven SandboxChecklistCatalog registry.
inline void populateChecklistItemsContainer(Rml::ElementDocument& document) {
    Rml::Element* container = document.GetElementById("checklistItemsContainer");
    if (container == nullptr) {
        return;
    }
    std::string markup;
    markup.reserve(sandboxChecklistItemCount * 220U);
    for (std::size_t itemIndex = 0U; itemIndex < sandboxChecklistItemCount; ++itemIndex) {
        const auto& item = sandboxChecklistCatalog[itemIndex];
        const std::string encodedIdentifier = Rml::StringUtilities::EncodeRml(std::string(item.identifier));
        const std::string encodedName = Rml::StringUtilities::EncodeRml(std::string(item.displayName));
        markup += std::format("<div class=\"checklistRow\">"
                              "<button id=\"{}{}\" class=\"checklistStatusButton\">[ ]</button>"
                              "<button id=\"{}{}\" class=\"checklistItemButton\">{} · {}</button>"
                              "</div>",
                              checklistStatusButtonPrefix, encodedIdentifier, checklistItemButtonPrefix,
                              encodedIdentifier, itemIndex + 1U, encodedName);
    }
    container->SetInnerRML(markup);
}

inline void synchronizeSandboxChecklistDocument(Rml::ElementDocument& document,
                                                const SandboxChecklistSessionState& checklistState,
                                                SandboxDrawerTab activeDrawerTab,
                                                SandboxChecklistUserInterfaceCache& cacheInOut) {
    const SandboxChecklistProgressSummary progress = checklistState.summarizeProgress();
    const bool checklistTabOpen = activeDrawerTab == SandboxDrawerTab::VisualChecklist;

    assignElementClass(document, "tab_islands", "chosen", !checklistTabOpen);
    assignElementClass(document, "tab_checklist", "chosen", checklistTabOpen);
    assignElementClass(document, "islandsTabContent", "hidden", checklistTabOpen);
    assignElementClass(document, "checklistTabContent", "hidden", !checklistTabOpen);

    assignElementText(document, "tab_checklist",
                      std::format("Checklist ({}/{})", progress.passedCount, progress.totalCount));
    const std::string progressLabel =
        progress.failedCount > 0U
            ? std::format("{} / {} OK · {} BUG", progress.passedCount, progress.totalCount, progress.failedCount)
            : std::format("{} / {} OK", progress.passedCount, progress.totalCount);
    assignElementText(document, "checklistProgressText", progressLabel);

    const std::size_t progressPercentage =
        progress.totalCount > 0U ? ((progress.passedCount * 100U) / progress.totalCount) : 0U;
    if (progressPercentage != cacheInOut.cachedProgressPercentage) {
        if (Rml::Element* fillElement = document.GetElementById("checklistProgressFill"); fillElement != nullptr) {
            fillElement->SetProperty("width", std::format("{}%", progressPercentage));
        }
        cacheInOut.cachedProgressPercentage = progressPercentage;
    }

    const std::size_t activeIndex =
        checklistState.activeItemIndex < sandboxChecklistItemCount ? checklistState.activeItemIndex : 0U;
    const SandboxChecklistItemDescriptor& activeItem = lookupSandboxChecklistItem(activeIndex);
    const SandboxChecklistStatus activeStatus = checklistState.statusAt(activeIndex);

    assignElementText(document, "checklistActiveTitle",
                      std::format("{} / {} · {}", activeIndex + 1U, sandboxChecklistItemCount, activeItem.displayName));
    assignElementText(document, "checklistActiveTags", std::string(activeItem.issueTags));
    assignElementText(document, "checklistActiveWatchHint", std::string(activeItem.watchHint));

    assignElementClass(document, "checklist_markOk", "chosen", activeStatus == SandboxChecklistStatus::Passed);
    assignElementClass(document, "checklist_markBug", "chosen", activeStatus == SandboxChecklistStatus::Failed);
    assignElementClass(document, "checklist_markPending", "chosen", activeStatus == SandboxChecklistStatus::Pending);

    // Rebuild variant chips only when the active checklist item changes.
    if (cacheInOut.cachedVariantsItemIndex != activeIndex) {
        if (Rml::Element* variantsContainer = document.GetElementById("checklistVariantsContainer");
            variantsContainer != nullptr) {
            if (activeItem.variants.empty()) {
                variantsContainer->SetInnerRML("");
                variantsContainer->SetClass("hidden", true);
            } else {
                std::string variantMarkup;
                variantMarkup.reserve(activeItem.variants.size() * 96U);
                for (std::size_t variantIndex = 0U; variantIndex < activeItem.variants.size(); ++variantIndex) {
                    const std::string encodedLabel =
                        Rml::StringUtilities::EncodeRml(std::string(activeItem.variants[variantIndex].label));
                    variantMarkup += std::format("<button id=\"{}{}\" class=\"variantChip\">{}</button>",
                                                 checklistVariantButtonPrefix, variantIndex, encodedLabel);
                }
                variantsContainer->SetInnerRML(variantMarkup);
                variantsContainer->SetClass("hidden", false);
            }
        }
        cacheInOut.cachedVariantsItemIndex = activeIndex;
    }

    for (std::size_t variantIndex = 0U; variantIndex < activeItem.variants.size(); ++variantIndex) {
        assignElementClass(document, std::format("{}{}", checklistVariantButtonPrefix, variantIndex), "chosen",
                           checklistState.checklistSceneActive && variantIndex == checklistState.activeVariantIndex);
    }

    for (std::size_t itemIndex = 0U; itemIndex < sandboxChecklistItemCount; ++itemIndex) {
        const auto& item = sandboxChecklistCatalog[itemIndex];
        const SandboxChecklistStatus itemStatus = checklistState.statusAt(itemIndex);
        const std::string itemButtonIdentifier = std::string(checklistItemButtonPrefix) + std::string(item.identifier);
        const std::string statusButtonIdentifier =
            std::string(checklistStatusButtonPrefix) + std::string(item.identifier);

        assignElementClass(document, itemButtonIdentifier, "chosen",
                           checklistState.checklistSceneActive && itemIndex == activeIndex);
        assignElementClass(document, itemButtonIdentifier, "statusPassed",
                           itemStatus == SandboxChecklistStatus::Passed);
        assignElementClass(document, itemButtonIdentifier, "statusFailed",
                           itemStatus == SandboxChecklistStatus::Failed);

        assignElementText(document, statusButtonIdentifier,
                          std::string(sandboxChecklistStatusCompactBadge(itemStatus)));
        assignElementClass(document, statusButtonIdentifier, "statusPassed",
                           itemStatus == SandboxChecklistStatus::Passed);
        assignElementClass(document, statusButtonIdentifier, "statusFailed",
                           itemStatus == SandboxChecklistStatus::Failed);
    }
}

} // namespace derivean::sandbox::detail
