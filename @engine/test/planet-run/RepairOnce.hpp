#pragma once
#include "motion-accuracy-edge/fn/ContactRefinements.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <algorithm>
#include <array>

namespace derivean::engine::test::planetChecks {
// Prescribe a local resolution demand on a conforming edge for the S09h transaction test.
// S10's separate accuracy fixture exercises the actual velocity criterion.
inline simulation::refinement::RefinementRequestLaw repairOnce(const world::MatterView& source, std::size_t limit) {
    return [source, limit](const world::MatterView& current, const simulation::graph::CalculationContext& context)
               -> std::expected<std::vector<simulation::refinement::RefinementCandidate>, std::string> {
        if (current != source) {
            return {};
        }
        namespace accuracy = simulation::motion::accuracy;
        const auto& extents = source->fields->extents;
        for (std::uint32_t first = 0; first < extents.size(); ++first) {
            for (std::uint32_t second = first + 1; second < extents.size(); ++second) {
                if (std::ranges::count_if(extents[first].cornersMeters, [&](const auto vertex) {
                        return std::ranges::contains(extents[second].cornersMeters, vertex);
                    }) != 3) {
                    continue;
                }
                const std::array demand{accuracy::MixedContact{first, second, 1, 1}};
                if (auto request = accuracy::contactRefinements(source, context, demand, limit, {})) {
                    return request;
                }
            }
        }
        return std::unexpected("no shared edge for the S09h transaction control");
    };
}
} // namespace derivean::engine::test::planetChecks
