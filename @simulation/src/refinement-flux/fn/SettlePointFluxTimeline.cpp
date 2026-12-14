#include "refinement-flux/fn/SettlePointFluxTimeline.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ApplyPointFlux.hpp"
#include "refinement-flux/fn/CombinePointFluxes.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/PointFluxTimeline.hpp"
#include <cstdint>
#include <expected>
#include <optional>
#include <string>
#include <utility>

namespace derivean::simulation::transfer::detail {
std::expected<world::MaterialPointInput, std::string> settlePointFluxTimeline(const world::MaterialFields& fields,
                                                                              std::uint32_t point,
                                                                              const PointFluxTimeline& timeline) {
    const auto components = world::pointComponents(fields, point);
    const auto gradients = world::pointFieldGradients(fields, point);
    world::MaterialPointInput current{fields.extents[point],
                                      {components.begin(), components.end()},
                                      fields.internalEnergyJoules[point],
                                      fields.momentumKilogramMetersPerSecond[point],
                                      {gradients.begin(), gradients.end()}};
    PointFluxChange rates;
    std::optional<FluxEnclosure> previousEnergy;
    if (timeline.rateBoundaries.empty()) {
        return current;
    }
    auto previous = timeline.rateBoundaries.begin()->first;
    for (const auto& [instant, boundary] : timeline.rateBoundaries) {
        // Every contact incident on this point supplies the same start state for this slice.
        // An explicit boundary still needs a balance when the rates are equal: kinetic energy is nonlinear.
        if (instant > previous && rates != PointFluxChange{}) {
            PointFluxChange integrated;
            combinePointFluxes(integrated, rates, world::ExactMaterialFieldNumber{instant - previous});
            auto next = applyPointFlux(current, timeline.basis, integrated, previousEnergy);
            if (!next) {
                return std::unexpected(std::move(next.error()) + " on physical interval [" + previous.str() + ", " +
                                       instant.str() + "] s");
            }
            current = std::move(*next);
        }
        combinePointFluxes(rates, boundary, 1);
        previous = instant;
    }
    return current;
}
} // namespace derivean::simulation::transfer::detail
