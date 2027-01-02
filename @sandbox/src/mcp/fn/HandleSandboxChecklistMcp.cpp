#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "checklist/schema/SandboxChecklistStatus.hpp"
#include "mcp/fn/DescribeSandboxMcpState.hpp"
#include "mcp/fn/SandboxMcpArgumentParsing.hpp"

#include <nlohmann/json.hpp>
#include <set>
#include <string>
#include <string_view>

namespace derivean::sandbox::detail {

nlohmann::json handleSandboxSelectChecklistItemMcp(const nlohmann::json& arguments, const SandboxMcpTools& tools) {
    static const std::set<std::string_view> allowedKeys{"item", "variant", "openChecklistTab"};
    std::string errorMessage;
    if (!validateSandboxAllowedKeys(arguments, allowedKeys, errorMessage)) {
        return makeSandboxToolError(errorMessage);
    }
    if (!arguments.contains("item") || !arguments.at("item").is_string()) {
        return makeSandboxToolError("sandbox_select_checklist_item requires a string 'item' identifier.");
    }
    const auto itemIndex =
        findSandboxChecklistItemIndexByIdentifier(arguments.at("item").get_ref<const std::string&>());
    if (!itemIndex) {
        return makeSandboxToolError(
            "Unknown sandbox checklist item identifier. Call sandbox_list_checklist for valid identifiers.");
    }

    std::size_t variantIndex = 0U;
    if (arguments.contains("variant")) {
        if (!arguments.at("variant").is_string()) {
            return makeSandboxToolError("Argument 'variant' must be a string.");
        }
        const auto& item = lookupSandboxChecklistItem(*itemIndex);
        const auto resolvedVariant =
            findSandboxChecklistVariantIndexByIdentifier(item, arguments.at("variant").get_ref<const std::string&>());
        if (!resolvedVariant) {
            return makeSandboxToolError("Unknown variant identifier for checklist item '" +
                                        std::string(item.identifier) + "'.");
        }
        variantIndex = *resolvedVariant;
    }

    const auto openChecklistTab = readSandboxBoolean(arguments, "openChecklistTab", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }

    if (!tools.selectChecklistItem) {
        return makeSandboxToolError("Checklist selection is unavailable.");
    }
    if (auto outcome = tools.selectChecklistItem(*itemIndex, variantIndex, openChecklistTab.value_or(true)); !outcome) {
        return makeSandboxToolError(outcome.error());
    }
    return makeSandboxToolSuccess(describeSandboxState(tools));
}

nlohmann::json handleSandboxSetChecklistStatusMcp(const nlohmann::json& arguments, const SandboxMcpTools& tools) {
    static const std::set<std::string_view> allowedKeys{"item", "status", "captureOnBug"};
    std::string errorMessage;
    if (!validateSandboxAllowedKeys(arguments, allowedKeys, errorMessage)) {
        return makeSandboxToolError(errorMessage);
    }
    if (!arguments.contains("item") || !arguments.at("item").is_string()) {
        return makeSandboxToolError("sandbox_set_checklist_status requires a string 'item' identifier.");
    }
    const auto itemIndex =
        findSandboxChecklistItemIndexByIdentifier(arguments.at("item").get_ref<const std::string&>());
    if (!itemIndex) {
        return makeSandboxToolError(
            "Unknown sandbox checklist item identifier. Call sandbox_list_checklist for valid identifiers.");
    }
    if (!arguments.contains("status") || !arguments.at("status").is_string()) {
        return makeSandboxToolError("sandbox_set_checklist_status requires a string 'status' (pending, ok, or bug).");
    }
    const auto parsedStatus = parseSandboxChecklistStatus(arguments.at("status").get_ref<const std::string&>());
    if (!parsedStatus) {
        return makeSandboxToolError("Unknown checklist status; expected pending, ok, or bug.");
    }
    const auto captureOnBug = readSandboxBoolean(arguments, "captureOnBug", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }

    if (!tools.setChecklistItemStatus) {
        return makeSandboxToolError("Checklist status update is unavailable.");
    }
    if (auto outcome = tools.setChecklistItemStatus(*itemIndex, *parsedStatus,
                                                    (*parsedStatus == SandboxChecklistStatus::Failed) &&
                                                        captureOnBug.value_or(true));
        !outcome) {
        return makeSandboxToolError(outcome.error());
    }
    return makeSandboxToolSuccess(describeSandboxChecklist(tools.world));
}

} // namespace derivean::sandbox::detail
