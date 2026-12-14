#include "Study.hpp"
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "initial-mixing-regions/fn/Propose.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdio>
#include <ranges>

namespace derivean::engine::test::seededStudy {
namespace {
namespace mixing = simulation::initialMixing;

template <class Value> Value checked(std::expected<Value, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

world::MatterView reindex(const world::MatterView& current) {
    auto layout = current->layout;
    layout.cellWidthMeters /= 2;
    layout.maximumReferences = 64 * current->fields->extents.size();
    auto other = checked(world::rebuildIndex(current, layout));
    require(other->entries != current->entries && other->fields == current->fields, "S08 index control ineffective");
    return other;
}

std::vector<std::uint32_t> traversal(const world::MatterView& view) {
    std::vector<std::uint32_t> order;
    std::vector<bool> visited(view->fields->extents.size());
    for (const auto& entry : std::views::reverse(view->entries)) {
        if (!visited.at(entry.point)) {
            order.push_back(entry.point);
            visited[entry.point] = true;
        }
    }
    require(order.size() == visited.size() && !std::ranges::is_sorted(order), "index did not alter point traversal");
    return order;
}

world::PointReading locate(const world::MatterView& view, std::uint32_t point) {
    const auto center = world::volumeCentroid(view->fields->extents.at(point));
    const auto reading = checked(world::readPosition(view, center));
    require(reading.fields == view->fields && reading.material && reading.material->point == point,
            std::format("index moved S01 point {}", point));
    return reading;
}

struct Transfer {
    boost::multiprecision::cpp_rational outgoingIron;
    boost::multiprecision::cpp_rational outgoingSilicate;
    boost::multiprecision::cpp_rational energyChange;
};

// Default offers fit both stocks. Reconstruct both legs from S07 independently of the integer settlement.
void checkTransfers(const hydrostatic::Initialization& source, std::span<const mixing::Request> requests,
                    const world::MaterialFields& settled) {
    using Exact = boost::multiprecision::cpp_rational;
    const auto& original = *source.sample->matter->fields;
    std::vector<Transfer> transfers(source.material.size());
    for (const auto& [iron, silicate, kilograms] : requests) {
        const auto& metal = source.material.at(iron).components.front();
        const auto& rock = source.material.at(silicate).components.back();
        const Exact outgoing = Exact{kilograms} * metal.specificInternalEnergyJoulesPerKilogram;
        const Exact incoming = Exact{kilograms} * rock.specificInternalEnergyJoulesPerKilogram;
        transfers[iron].outgoingIron += kilograms;
        transfers[silicate].outgoingSilicate += kilograms;
        transfers[iron].energyChange += incoming - outgoing;
        transfers[silicate].energyChange += outgoing - incoming;
    }
    for (std::size_t point = 0; point < transfers.size(); ++point) {
        const auto& transfer = transfers[point];
        const auto before = world::pointComponents(original, point);
        const auto after = world::pointComponents(settled, point);
        const auto location = std::format("S08 point {}", point);
        require(transfer.outgoingIron <= before.front().kilograms &&
                    transfer.outgoingSilicate <= before.back().kilograms,
                location + " requested more than S07 supplied");
        const Exact change = transfer.outgoingSilicate - transfer.outgoingIron;
        const Exact iron = before.front().kilograms + change;
        const Exact silicate = before.back().kilograms - change;
        const Exact joules = original.internalEnergyJoules.at(point) + transfer.energyChange;
        const double tolerance = 4 * epsilon * (before.front().kilograms + before.back().kilograms);
        compare(after.front().kilograms, iron.convert_to<double>(), location + " paired Fe kg", tolerance);
        compare(after.back().kilograms, silicate.convert_to<double>(), location + " paired Mg2SiO4 kg", tolerance);
        compare(settled.internalEnergyJoules.at(point), joules.convert_to<double>(), location + " paired J");
    }
}
} // namespace

void checkReorderedExchange(const initialPlanet::Initialization& original, const Initialization& result) {
    const auto source = reindex(original.planet.sample->matter);
    const auto final = reindex(result.sample->matter);
    const auto order = traversal(source);
    std::vector<world::MaterialPointInput> visited(order.size());
    for (const auto point : order) {
        const auto reading = locate(source, point);
        locate(final, point);
        const auto& matter = *reading.fields;
        const auto identity = reading.material->point;
        const auto components = world::pointComponents(matter, identity);
        visited[identity] = {matter.extents.at(identity),
                             {components.begin(), components.end()},
                             matter.internalEnergyJoules.at(identity),
                             matter.momentumKilogramMetersPerSecond.at(identity)};
    }
    const auto rebuilt = checked(world::assembleMaterialFields(visited, source->fields->revision));
    compareMatter(*rebuilt, *source->fields);
    const auto stock = checked(mixing::inventories(*rebuilt, original.planet.material));
    auto requests = checked(mixing::propose(*rebuilt, stock, result.settings));
    require(requests.size() > 1, "need multiple real exchange requests to reverse their order");
    std::ranges::reverse(requests);
    const auto settlement = checked(mixing::exchange(stock, requests));
    require(settlement.size() == visited.size(), "reordered exchange lost a point");
    for (const auto point : order) {
        const auto& actual = settlement[point];
        const auto components = world::pointComponents(*final->fields, point);
        require(actual.ironKilograms == components.front().kilograms &&
                    actual.silicateKilograms == components.back().kilograms &&
                    actual.internalEnergyJoules == final->fields->internalEnergyJoules.at(point),
                std::format("reordered exchange changed S01 point {}", point));
    }
    checkTransfers(original.planet, requests, *final->fields);
    std::printf("S08 replay | %zu reversed requests, %zu S01 centroids, index references %zu -> %zu\n", requests.size(),
                order.size(), result.sample->matter->entries.size(), final->entries.size());
}
} // namespace derivean::engine::test::seededStudy
