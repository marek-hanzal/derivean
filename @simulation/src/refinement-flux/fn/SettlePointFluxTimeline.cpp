#include "refinement-flux/fn/SettlePointFluxTimeline.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ApplyPointFlux.hpp"
#include "refinement-flux/fn/CheckKineticFlux.hpp"
#include "refinement-flux/fn/CombinePointFluxes.hpp"
#include "refinement-flux/fn/MeasurePointFlux.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/PointFluxTimeline.hpp"
#include <algorithm>
#include <cstdint>
#include <expected>
#include <string>
#include <utility>

namespace derivean::simulation::transfer::detail {
namespace {
bool affectsKineticState(const PointFluxChange& change) {
    return !change.components.empty() || std::ranges::any_of(change.momentum, [](const auto& coordinate) {
        return coordinate.absoluteContributions != 0;
    });
}
} // namespace

std::expected<world::MaterialPointInput, std::string> settlePointFluxTimeline(const world::MaterialFields& fields,
                                                                              std::uint32_t point,
                                                                              const PointFluxTimeline& timeline) {
    const auto components = world::pointComponents(fields, point);
    const auto gradients = world::pointFieldGradients(fields, point);
    const world::MaterialPointInput initial{fields.extents[point],
                                            {components.begin(), components.end()},
                                            fields.internalEnergyJoules[point],
                                            fields.momentumKilogramMetersPerSecond[point],
                                            {gradients.begin(), gradients.end()}};
    if (timeline.rateBoundaries.empty()) {
        return initial;
    }

    PointFluxChange rates, integrated;
    auto boundary = measurePointFlux(initial, timeline.basis, integrated);
    if (!boundary) {
        return std::unexpected(std::move(boundary.error()));
    }
    const auto& volume = timeline.basis.geometry.volumeCubicMeters;
    const bool checksKineticEnergy = std::ranges::any_of(timeline.rateBoundaries, [](const auto& entry) {
        return affectsKineticState(entry.second) || entry.second.kineticEnergy.amount != 0;
    });
    const auto initialEnergy = checksKineticEnergy ? encloseKineticFlux(*boundary, volume) : FluxEnclosure{};
    auto previousEnergy = initialEnergy;
    auto previous = timeline.rateBoundaries.begin()->first;
    for (const auto& [instant, boundaryRates] : timeline.rateBoundaries) {
        // Keep explicit boundaries even at equal rates. The original state and the exact prefix
        // supply each boundary; rounding the private slice would feed errors into the next one.
        if (instant > previous && rates != PointFluxChange{}) {
            const world::ExactMaterialFieldNumber duration{instant - previous};
            combinePointFluxes(integrated, rates, duration);
            const auto context = [&](std::string reason) {
                return std::unexpected(std::move(reason) + " on physical interval [" + previous.str() + ", " +
                                       instant.str() + "] s");
            };
            auto nextEnergy = previousEnergy;
            const bool changesKineticState = affectsKineticState(rates);
            if (changesKineticState) {
                boundary = measurePointFlux(initial, timeline.basis, integrated);
                if (!boundary) {
                    return context(std::move(boundary.error()));
                }
                nextEnergy = encloseKineticFlux(*boundary, volume);
            }
            if (auto heat = checkFluxVacuumEnergy(initial, timeline.basis, integrated.internalEnergy, *boundary);
                !heat) {
                return context(std::move(heat.error()));
            }
            if (changesKineticState || rates.kineticEnergy.amount != 0) {
                if (auto balance = checkKineticFlux(previousEnergy, nextEnergy, rates.kineticEnergy.amount * duration,
                                                    rates.kineticEnergy.absoluteContributions * duration);
                    !balance) {
                    return context(std::move(balance.error()));
                }
            }
            previousEnergy = std::move(nextEnergy);
        }
        combinePointFluxes(rates, boundaryRates, 1);
        previous = instant;
    }
    auto result = applyPointFlux(initial, timeline.basis, integrated);
    if (!result || !checksKineticEnergy) {
        return result;
    }
    auto roundedEnergy = previousEnergy;
    if (affectsKineticState(integrated)) {
        const auto rounded = measurePointFlux(*result, timeline.basis, {});
        if (!rounded) {
            return std::unexpected(rounded.error());
        }
        roundedEnergy = encloseKineticFlux(*rounded, volume);
    }
    if (auto balance = checkKineticFlux(initialEnergy, roundedEnergy, integrated.kineticEnergy.amount,
                                        integrated.kineticEnergy.absoluteContributions);
        !balance) {
        return std::unexpected("cumulative rounded state: " + balance.error());
    }
    return result;
}
} // namespace derivean::simulation::transfer::detail
