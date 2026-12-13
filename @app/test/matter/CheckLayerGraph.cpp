#include "LayerEvidence.hpp"
#include "LayerGraph.hpp"
#include "LayerReadings.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include <cmath>
#include <cstdio>
#include <format>

namespace derivean::application::test {
namespace {
using namespace layers;

void checkValue(std::string_view label, double actual, double expected, double tolerance, std::string_view unit) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} was {} {}, expected {} ± {} {}", label, actual, unit, expected, tolerance, unit));
    }
}

// Use the metre-scale integration budgets from docs/matter.md. Keys, endpoints and untouched fields are exact.
void checkInventory(const auto& inventory, double massA, double massB, double energyJoules, double verticalMomentum) {
    const auto& [first, second, energy, momentum] = inventory;
    if (first.value.component != 0 || second.value.component != 1) {
        throw std::runtime_error("graph changed component keys");
    }
    checkValue("A", first.value.kilograms, massA, 1e-10, "kg");
    checkValue("B", second.value.kilograms, massB, 1e-10, "kg");
    checkValue("internal energy", energy.value, energyJoules, 1e-7, "J");
    checkValue("momentum X", momentum.value.coordinateX, 0, 1e-12, "kg m/s");
    checkValue("momentum Y", momentum.value.coordinateY, 0, 1e-12, "kg m/s");
    checkValue("momentum Z", momentum.value.coordinateZ, verticalMomentum, 1e-12, "kg m/s");
}

std::string inventoryLabel(const auto& inventory) {
    const auto& [first, second, energy, momentum] = inventory;
    return std::format("A {:.0f} kg     B {:.0f} kg     {:.1f} MJ     Hybnost Z {:.0f} kg·m/s", first.value.kilograms,
                       second.value.kilograms, energy.value / 1e6, momentum.value.coordinateZ);
}

std::string requestLabel(const auto& request) {
    return std::format("Zdroj {}    →    příjemce {}      A {:.0f} kg", request.value.source, request.value.recipient,
                       request.value.amount.kilograms);
}

auto describeNode(std::string_view name, std::string values) {
    const auto& plan = Control::plan;
    const auto node = std::ranges::find(plan.nodes, name, &PlannedNode::name);
    if (node == plan.nodes.end()) {
        throw std::runtime_error(std::format("missing node {}", name));
    }
    std::string label = std::format("{}   ←   ", node->name);
    std::string detail = std::format("{}.{} | level {} | {}", node->subgraph, node->name, node->level, values);
    std::vector<std::string_view> producers;
    for (const auto& input : plan.inputs) {
        if (plan.nodes.at(input.node).name != node->name) {
            continue;
        }
        const auto& field = plan.fields.at(input.field);
        if (field.origin == Origin::committed) {
            if (label.size() + field.name.size() + field.unit.size() > 84) {
                label += "\n          ";
            }
            label += std::format("{} [{}]   ", field.name, field.unit);
            detail += std::format("\n  committed {} [{}]", field.name, field.unit);
        } else {
            const auto producer = plan.nodes.at(field.producer).name;
            detail += std::format("\n  {} -> {} [{}]", producer, field.name, field.unit);
            if (!std::ranges::contains(producers, producer)) {
                label += std::format("{}   ", producer);
                producers.push_back(producer);
            }
        }
    }
    std::puts(detail.c_str());
    return std::pair{std::move(label), std::move(values)};
}

auto evaluateLayers(const LayerReadings& readings) {
    const auto& [bottom, top] = readings;
    const auto lower =
        Control::evaluate<"lower">(LowerMixture{bottom.components}, LowerEnergy{bottom.internalEnergyJoules},
                                   LowerMomentum{bottom.momentumKilogramMetersPerSecond});
    const auto upper = Control::evaluate<"upper">(UpperMixture{top.components}, UpperEnergy{top.internalEnergyJoules},
                                                  UpperMomentum{top.momentumKilogramMetersPerSecond});
    const auto total = std::apply(
        [](const auto&... inputs) {
            return Control::evaluate<"total">(inputs...);
        },
        std::tuple_cat(lower, upper));
    return std::tuple{lower, upper, total};
}
} // namespace

LayerEvidence checkLayerGraph(const world::MatterView& current, const world::SectionReading& section) {
    constexpr auto& plan = Control::plan;
    const auto original = *current->fields;
    const auto readings = readLayers(current, section);
    const auto [lower, upper, total] = evaluateLayers(readings);
    const auto& stock = std::get<Stock>(lower);
    const auto first = Control::evaluate<"first">(stock);
    const auto second = Control::evaluate<"second">(stock);
    const auto [available, requested] = Control::evaluate<"collect">(stock, first, second);
    checkValue("first transfer A", first.value.amount.kilograms, 400, 0, "kg");
    checkValue("second transfer A", second.value.amount.kilograms, 300, 0, "kg");
    checkValue("available A", available.value.kilograms, 600, 1e-10, "kg");
    checkValue("requested A", requested.value, 700, 0, "kg");
    checkInventory(lower, 600, 150, 2e6, -1500);
    checkInventory(upper, 600, 150, 3e6, 1500);
    checkInventory(total, 1200, 300, 5e6, 0);

    const auto changed = changeUpperEnergy(current, readings.upper);
    const auto updated = *changed->fields;
    const auto nextSection = readSection(changed, section.plane).value();
    const auto [sameLower, newUpper, newTotal] = evaluateLayers(readLayers(changed, nextSection));
    const auto values = [](const auto&... fields) {
        return std::tie(fields.value...);
    };
    if (updated.revision != original.revision + 1 || nextSection.patches != section.patches ||
        std::apply(values, lower) != std::apply(values, sameLower)) {
        throw std::runtime_error("upper energy change affected the lower branch, geometry or commit sequence");
    }
    checkInventory(newUpper, 600, 150, 4e6, 1500);
    checkInventory(newTotal, 1200, 300, 6e6, 0);
    checkUnchanged(changed, updated, nextSection);
    checkUnchanged(current, original, section);

    LayerEvidence evidence;
    evidence.fields = section.fields;
    evidence.planSize = std::format("{} uzlů     {} vazeb     {} polí     {} B", plan.nodes.size(), plan.inputs.size(),
                                    plan.fields.size(), sizeof(plan));
    std::puts(std::format("Layer graph | revision {} | {} (sizeof plan excludes string literals)", original.revision,
                          evidence.planSize)
                  .c_str());
    evidence.rows = {describeNode("total", inventoryLabel(total)),
                     describeNode("lower", inventoryLabel(lower)),
                     describeNode("upper", inventoryLabel(upper)),
                     describeNode("first", requestLabel(first)),
                     describeNode("second", requestLabel(second)),
                     describeNode("collect", std::format("Požadavky {:.0f} kg A     k dispozici {:.0f} kg A",
                                                         requested.value, available.value.kilograms))};
    evidence.energyChange = std::format(
        "Revize {}    Horní vrstva {:.1f} MJ     Dolní vrstva {:.1f} MJ     Celkem {:.1f} MJ", updated.revision,
        std::get<Energy<"upperEnergy">>(newUpper).value / 1e6, std::get<Energy<"lowerEnergy">>(sameLower).value / 1e6,
        std::get<Energy<"totalEnergy">>(newTotal).value / 1e6);
    std::puts(evidence.energyChange.c_str());
    return evidence;
}
} // namespace derivean::application::test
