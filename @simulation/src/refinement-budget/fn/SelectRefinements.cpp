#include "refinement-budget/fn/SelectRefinements.hpp"
#include "refinement-budget/fn/FreezeRefinements.hpp"
#include "refinement-budget/schema/FrozenRefinement.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
std::expected<RefinementCost, std::string> groupCost(std::size_t root, std::span<const FrozenRefinement> frozen,
                                                     std::span<const RefinementCandidate> candidates,
                                                     const std::vector<bool>& selected, RefinementCost remaining,
                                                     std::vector<std::size_t>& group, std::vector<bool>& visited) {
    group.push_back(root);
    visited[root] = true;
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
                                                                  RefinementCost limit) {
    const auto frozen = freezeRefinements(candidates);
    if (!frozen) {
        return std::unexpected(frozen.error());
    }
    std::vector<bool> selected(frozen->size(), false);
    std::vector<bool> visited(frozen->size(), false);
    std::vector<std::size_t> group;
    RefinementSelection selection{};
    for (std::size_t index = 0; index < frozen->size(); ++index) {
        if (selected[index]) {
            continue;
        }
        const RefinementCost remaining{limit.work - selection.used.work, limit.stateBytes - selection.used.stateBytes};
        const auto cost = groupCost(index, *frozen, candidates, selected, remaining, group, visited);
        if (!cost && candidates[(*frozen)[index].representative].request.mandatory) {
            return std::unexpected("mandatory " + cost.error());
        }
        if (cost) {
            selection.used.work += cost->work;
            selection.used.stateBytes += cost->stateBytes;
        }
        for (const auto member : group) {
            visited[member] = false;
            if (cost) {
                selected[member] = true;
            }
        }
        group.clear();
    }
    for (std::size_t index = 0; index < frozen->size(); ++index) {
        auto& destination = selected[index] ? selection.selected : selection.deferred;
        destination.push_back((*frozen)[index].representative);
    }
    return selection;
}
} // namespace derivean::simulation::refinement
