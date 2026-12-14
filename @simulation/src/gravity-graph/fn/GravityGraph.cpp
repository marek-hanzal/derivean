#include "gravity-graph/fn/GravityGraph.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include <algorithm>
#include <format>

namespace derivean::simulation::gravity::binding {
namespace {
graph::CalculationDecision reject(std::string reason) {
    return {graph::CalculationAction::reject, {}, std::move(reason)};
}

bool sameSources(const Sources& sources, const WorkingField& field) {
    return sources.value && field.value && field.value->fields == sources.value;
}
} // namespace

std::tuple<WorkingField, Decision<"gravitySourceValidity">> assemble(const Sources& sources) {
    auto field = assembleGravityField(sources.value);
    if (!field) {
        return {WorkingField{}, {reject("gravity assembly: " + field.error())}};
    }
    return {WorkingField{std::move(*field)}, {}};
}

std::tuple<Reading, Decision<"gravityReadingValidity">> sample(const Sources& sources, const WorkingField& field,
                                                               const ProbePosition& position) {
    if (!sameSources(sources, field)) {
        return {Reading{}, {reject("gravity probe requires the identical material fields")}};
    }
    auto reading = gravityAt(field.value, position.value);
    if (!reading) {
        const auto& location = position.value;
        return {Reading{},
                {reject(std::format("gravity probe at ({:.17g}, {:.17g}, {:.17g}) m: {}", location.coordinateX,
                                    location.coordinateY, location.coordinateZ, reading.error()))}};
    }
    return {Reading{*reading}, {}};
}

std::tuple<Mechanics, Decision<"gravityMechanicsValidity">> integrate(const Sources& sources,
                                                                      const WorkingField& field) {
    if (!sameSources(sources, field)) {
        return {Mechanics{}, {reject("gravity integration requires the identical material fields")}};
    }
    auto mechanics = gravityMechanics(field.value);
    if (!mechanics) {
        return {Mechanics{}, {reject("gravity integration: " + mechanics.error())}};
    }
    return {Mechanics{std::make_shared<const GravityMechanics>(std::move(*mechanics))}, {}};
}

std::expected<void, std::string> validateProjection(const GravityView& field,
                                                    std::span<const world::MaterialPointInput> candidate) {
    if (!field || !field->fields) {
        return std::unexpected("cannot check a missing gravity field");
    }
    const auto& sources = *field->fields;
    if (world::hasMaterialFieldGradients(sources)) {
        return std::unexpected("planet projection cannot reuse columns from matter with spatial gradients");
    }
    if (candidate.size() != sources.extents.size()) {
        return std::unexpected(
            std::format("gravity has {} sources for {} projected points", sources.extents.size(), candidate.size()));
    }
    for (std::size_t point = 0; point < candidate.size(); ++point) {
        const auto& input = candidate[point];
        if (!input.fieldGradients.empty()) {
            return std::unexpected(std::format("projected point {} contains unsupported spatial gradients", point));
        }
        if (input.extent.cornersMeters != sources.extents[point].cornersMeters ||
            !std::ranges::equal(input.components, world::pointComponents(sources, point)) ||
            input.internalEnergyJoules != sources.internalEnergyJoules.at(point) ||
            input.momentumKilogramMetersPerSecond != sources.momentumKilogramMetersPerSecond.at(point)) {
            return std::unexpected(std::format("projected point {} differs from the gravity source", point));
        }
    }
    return {};
}
} // namespace derivean::simulation::gravity::binding
