#include "refinement-budget/fn/SelectRefinements.hpp"
#include "refinement-budget/fn/FreezeRefinements.hpp"
#include "refinement-budget/schema/FrozenRefinement.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include <algorithm>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
std::expected<RefinementCost, std::string> reserveGroup(std::span<const std::size_t> roots,
                                                        std::span<const FrozenRefinement> frozen,
                                                        std::span<const RefinementCandidate> candidates,
                                                        const std::vector<bool>& selected, RefinementCost remaining,
                                                        std::vector<std::size_t>& group, std::vector<bool>& visited) {
    for (const auto root : roots) {
        group.push_back(root);
        visited[root] = true;
    }
    RefinementCost used{};
    for (std::size_t index = 0; index < group.size(); ++index) {
        const auto current = group[index];
        const auto& candidate = candidates[frozen[current].representative];
        if (!candidate.request.evidence.refinementAvailable) {
            return std::unexpected("no physical input for refinement of " + candidate.request.law + " in area " +
                                   std::to_string(candidate.request.area) + " (" + candidate.request.evidence.reason +
                                   ")");
        }
        const auto cost = candidate.cost;
        if (cost.work > remaining.work - used.work || cost.stateBytes > remaining.stateBytes - used.stateBytes) {
            return std::unexpected("refinement group exceeds the remaining work or state budget");
        }
        used.work += cost.work;
        used.stateBytes += cost.stateBytes;
        for (const auto dependency : frozen[current].dependencies) {
            if (!selected[dependency] && !visited[dependency]) {
                visited[dependency] = true;
                group.push_back(dependency);
            }
        }
    }
    return used;
}
} // namespace

std::expected<RefinementSelection, std::string> selectRefinements(std::span<const RefinementCandidate> candidates,
                                                                  RefinementCost limit,
                                                                  const InspectRefinementGroup& inspectGroup) {
    const auto frozen = freezeRefinements(candidates);
    if (!frozen) {
        return std::unexpected(frozen.error());
    }
    std::vector<bool> selected(frozen->size(), false);
    std::vector<bool> visited(frozen->size(), false);
    std::vector<std::size_t> group;
    std::vector<std::size_t> representatives;
    RefinementSelection selection{};
    const auto consider =
        [&](std::span<const std::size_t> roots) -> std::expected<std::optional<std::string>, std::string> {
        const RefinementCost remaining{limit.work - selection.used.work - selection.inspectionWork,
                                       limit.stateBytes - selection.used.stateBytes};
        const auto cost = reserveGroup(roots, *frozen, candidates, selected, remaining, group, visited);
        std::optional<std::string> reason;
        if (!cost) {
            reason = cost.error();
        } else if (inspectGroup) {
            std::ranges::sort(group);
            for (const auto member : group) {
                representatives.push_back((*frozen)[member].representative);
            }
            const auto freeWork = remaining.work - cost->work;
            auto inspection = inspectGroup(representatives, freeWork);
            if (!inspection) {
                return std::unexpected(std::move(inspection.error()));
            }
            if (inspection->work > freeWork) {
                return std::unexpected("refinement group inspection exceeded its work limit");
            }
            if (inspection->deferralReason && inspection->deferralReason->empty()) {
                return std::unexpected("refinement group inspection provided an empty deferral reason");
            }
            selection.inspectionWork += inspection->work;
            reason = std::move(inspection->deferralReason);
            representatives.clear();
        }

        if (!reason) {
            selection.used.work += cost->work;
            selection.used.stateBytes += cost->stateBytes;
        }
        for (const auto member : group) {
            visited[member] = false;
            if (!reason) {
                selected[member] = true;
            }
        }
        group.clear();
        return reason;
    };

    std::vector<std::size_t> mandatory;
    for (std::size_t index = 0; index < frozen->size(); ++index) {
        if (!candidates[(*frozen)[index].representative].request.mandatory) {
            break;
        }
        mandatory.push_back(index);
    }
    if (!mandatory.empty()) {
        auto admission = consider(mandatory);
        if (!admission) {
            return std::unexpected(std::move(admission.error()));
        }
        if (*admission) {
            return std::unexpected("mandatory " + **admission);
        }
    }

    std::vector<std::string> reasons(frozen->size());
    for (std::size_t index = 0; index < frozen->size(); ++index) {
        if (selected[index]) {
            continue;
        }
        auto admission = consider(std::span(&index, 1));
        if (!admission) {
            return std::unexpected(std::move(admission.error()));
        }
        if (*admission) {
            reasons[index] = std::move(**admission);
        }
    }

    for (std::size_t index = 0; index < frozen->size(); ++index) {
        const auto representative = (*frozen)[index].representative;
        if (selected[index]) {
            selection.selected.push_back(representative);
        } else {
            selection.deferred.push_back(representative);
            selection.deferredReasons.push_back(std::move(reasons[index]));
        }
    }
    return selection;
}
} // namespace derivean::simulation::refinement
