#include "SimulationTestSupport.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "initial-mixing-regions/fn/Philox.hpp"
#include "initial-mixing-regions/fn/Propose.hpp"
#include "initial-mixing-regions/fn/Regions.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
void checkTiedOffers(int& failures);

namespace {
using namespace initialMixing;

void checkDraws(int& failures) {
    // Random123 v1.14.0, tests/kat_vectors, Philox4x32-10. First key word occupies the low 32 bits.
    requireSimulationCondition(failures, philox(0, {}) == Counter{0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8},
                               "Philox zero key and counter");
    constexpr auto word = std::numeric_limits<std::uint32_t>::max();
    requireSimulationCondition(failures,
                               philox(std::numeric_limits<std::uint64_t>::max(), {word, word, word, word}) ==
                                   Counter{0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd},
                               "Philox all bits set in key and counter");
    requireSimulationCondition(failures,
                               philox(0x299f31d0a4093822ULL, {0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344}) ==
                                   Counter{0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1},
                               "Philox digits of pi, both key words and all four lanes");

    // R = 4 * 2^32 m makes the accepted coordinates exact integers, including a rejected first draw.
    const auto centers = chooseCenters(42, 0x1p34).value();
    requireSimulationCondition(failures,
                               algorithmVersion == 1 &&
                                   centers[0] == world::Vector3Double{-9637092837., 2419015887., -4418970243.} &&
                                   centers[1] == world::Vector3Double{-5872279887., -5769425949., 3432866355.} &&
                                   centers[2] == world::Vector3Double{-6035266677., -10409164341., 1342687857.},
                               "v1 seed 42, iron and silicate of pair zero, then iron of pair one on attempt one");
    requireSimulationCondition(failures, centers != chooseCenters(42 + (1ULL << 32U), 0x1p34).value(),
                               "high seed bits affect interior centers");
}

void checkWeights(int& failures) {
    // At every interior sample the squared distance from the origin is 3/5 m^2.
    const world::MaterialVolume extent{{{{1, 1, 1}, {-1, -1, 1}, {1, -1, -1}, {-1, 1, -1}}}};
    Centers centers;
    centers.fill({10, 0, 0});
    centers.front() = {};
    requireSimulationNear(failures, "one iron center, squared radius 1.2 m^2", regionWeight(centers, 1.2, extent), 0.2,
                          1.e-15, "fraction");
    requireSimulationCondition(failures, regionWeight(centers, 0.5, extent) == 0,
                               "a large tetrahedron cannot claim a compact region from its centroid alone");
    centers[1] = {};
    requireSimulationCondition(failures, regionWeight(centers, 1.2, extent) == 0,
                               "opposite overlapping centers cancel before making any claim");
    centers[2] = {};
    requireSimulationNear(failures, "two iron centers and one silicate center", regionWeight(centers, 1.2, extent),
                          1. / 7, 1.e-15, "fraction");

    auto rotated = extent;
    centers = chooseCenters(43, 2).value();
    const double original = regionWeight(centers, 1.5, extent);
    const auto rotate = [](world::Vector3Double position) {
        return world::Vector3Double{position.coordinateY, -position.coordinateX, position.coordinateZ};
    };
    for (auto& center : centers) {
        center = rotate(center);
    }
    for (auto& corner : rotated.cornersMeters) {
        corner = rotate(corner);
    }
    requireSimulationNear(failures, "rotated centers and tetrahedron", regionWeight(centers, 1.5, rotated), original,
                          1.e-14, "fraction");
}

hydrostatic::HydrostaticGeometry fixture(unsigned refinement) {
    const std::array components{world::ComponentMass{thermodynamics::ironComponent, 3.e22},
                                world::ComponentMass{thermodynamics::forsteriteComponent, 5.e22}};
    // Uniform volume density with boundaries at consecutive multiples of the first radius.
    std::array<std::array<world::ComponentMass, 2>, 4> stocks;
    std::vector<hydrostatic::GeometryLayer> layers;
    double inner = 0;
    for (auto& stock : stocks) {
        const double outer = inner + 1;
        const double scale = outer * outer * outer - inner * inner * inner;
        stock = components;
        for (auto& component : stock) {
            component.kilograms *= scale;
        }
        layers.emplace_back(stock, 1.5e19 * scale, 0.);
        inner = outer;
    }
    return hydrostatic::buildHydrostaticGeometry(layers, refinement, 0).value();
}

std::vector<Inventory> stocks(const world::MaterialFields& fields) {
    std::vector<Inventory> result;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        result.emplace_back(components[0].kilograms, components[1].kilograms, 0., 0., 0.);
    }
    return result;
}

bool sameRequests(std::span<const Request> first, std::span<const Request> second, std::size_t reversedCount = 0) {
    const auto original = [&](std::size_t index) {
        return reversedCount ? reversedCount - 1 - index : index;
    };
    return std::ranges::equal(first, second, [&](Request left, Request right) {
        return left.ironSource == original(right.ironSource) && left.silicateSource == original(right.silicateSource) &&
               left.kilograms == right.kilograms;
    });
}

void checkRejections(int& failures, const world::MaterialFields& fields, std::vector<Inventory> inventory) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
    for (double invalid : {-1., 1.01, infinity, undefined}) {
        requireSimulationCondition(failures, !propose(fields, inventory, {42, invalid}), "invalid relative amplitude");
    }
    for (double invalid : {-1., 0., 1.e-200, 1.e200, infinity, undefined}) {
        requireSimulationCondition(failures, !propose(fields, inventory, {42, 0.01, invalid}),
                                   "invalid support radius");
        requireSimulationCondition(failures, !chooseCenters(42, invalid), "invalid squared body radius");
    }
    requireSimulationCondition(failures, !propose(fields, inventory, {42, 0.01, 1.}),
                               "a one-metre radius unresolved on this grid cannot silently return a uniform planet");
    requireSimulationCondition(failures, !propose({}, {}, {42}), "no occupied geometry");
    auto invalidFields = fields;
    invalidFields.extents.front() = {};
    requireSimulationCondition(failures, !propose(invalidFields, inventory, {42}), "zero volume tetrahedron");
    inventory.front().ironKilograms = undefined;
    requireSimulationCondition(failures, !propose(fields, inventory, {42}), "non-finite iron stock");
    for (auto& point : inventory) {
        point.ironKilograms = 0;
    }
    requireSimulationCondition(failures, !propose(fields, inventory, {42}), "no iron to exchange");
    inventory.pop_back();
    requireSimulationCondition(failures, !propose(fields, inventory, {42, 0.}),
                               "missing inventory even at zero amplitude");
}

void checkRegions(int& failures, unsigned refinement) {
    auto geometry = fixture(refinement);
    const auto fields = world::assembleMaterialFields(geometry.points, 1).value();
    const auto inventory = stocks(*fields);
    const Settings settings{42};
    const auto centers = chooseCenters(settings.seed, geometry.maximumSurfaceRadiusMeters).value();
    requireSimulationCondition(failures,
                               std::ranges::all_of(centers,
                                                   [&](auto center) {
                                                       return std::ranges::any_of(
                                                           fields->extents, [&](const auto& extent) {
                                                               return containsPosition(extent, center);
                                                           });
                                                   }),
                               "all 64 draws lie inside actual occupied material");
    const auto requests = propose(*fields, inventory, settings).value();
    requireSimulationCondition(failures, !requests.empty() && requests.size() < inventory.size(),
                               "nonempty request count bounded by point count minus one");
    if (requests.empty()) {
        return;
    }
    const auto source = requests.front().ironSource;
    auto depleted = inventory;
    for (auto& point : depleted) {
        point.silicateKilograms += point.ironKilograms;
        point.ironKilograms = 0;
    }
    depleted[source] = inventory[source];
    const auto limited = propose(*fields, depleted, settings).value();
    requireSimulationCondition(failures,
                               !limited.empty() && std::ranges::all_of(limited,
                                                                       [&](const Request& request) {
                                                                           return request.ironSource == source;
                                                                       }),
                               "only the remaining iron stock can participate as an iron source");
    std::ranges::reverse(geometry.points);
    const auto reversed = world::assembleMaterialFields(geometry.points, 2).value();
    requireSimulationCondition(
        failures, sameRequests(requests, propose(*reversed, stocks(*reversed), settings).value(), inventory.size()),
        "reversed physical storage and new revision preserve remapped pairs and exact kg");
    requireSimulationCondition(failures, sameRequests(requests, propose(*fields, inventory, settings).value()),
                               "identical replay without advancing a generator");
    requireSimulationCondition(failures, propose(*fields, inventory, {42, 0}).value().empty(), "S07 control");
    requireSimulationCondition(failures, !sameRequests(requests, propose(*fields, inventory, {43}).value()),
                               "changing the seed changes real proposals");
    requireSimulationCondition(
        failures,
        !sameRequests(requests,
                      propose(*fields, inventory, {42, settings.amplitude, settings.lengthMeters / 2}).value()),
        "changing the support radius in metres changes proposals");
    auto reduced = propose(*fields, inventory, {42, settings.amplitude / 2}).value();
    for (auto& request : reduced) {
        request.kilograms *= 2;
    }
    requireSimulationCondition(failures, sameRequests(requests, reduced), "half amplitude gives exactly half the kg");
    auto expanded = *fields;
    for (auto& extent : expanded.extents) {
        for (auto& corner : extent.cornersMeters) {
            corner = scaleVector(corner, 2.);
        }
    }
    requireSimulationCondition(
        failures,
        sameRequests(requests,
                     propose(expanded, inventory, {42, settings.amplitude, 2 * settings.lengthMeters}).value()),
        "doubling positions and radius together preserves the exchange");
    const auto maximal = propose(*fields, inventory, {42, 1.}).value();
    std::vector<double> iron(inventory.size()), silicate(inventory.size());
    for (const auto& request : maximal) {
        if (!(request.kilograms > 0) || request.ironSource == request.silicateSource) {
            throw std::runtime_error("expected a positive exchange between distinct sources");
        }
        iron.at(request.ironSource) += request.kilograms;
        silicate.at(request.silicateSource) += request.kilograms;
    }
    std::array<bool, 4> changes{};
    bool bounded = true;
    for (std::size_t point = 0; point < inventory.size(); ++point) {
        changes.at(geometry.layerByPoint[point]) |= iron[point] != 0 || silicate[point] != 0;
        bounded &= iron[point] <= inventory[point].ironKilograms &&
                   silicate[point] <= inventory[point].silicateKilograms && (iron[point] == 0 || silicate[point] == 0);
    }
    requireSimulationCondition(failures, bounded,
                               "all requests jointly fit the original donor stock at unit amplitude");
    requireSimulationCondition(failures,
                               std::ranges::all_of(changes,
                                                   [](bool changed) {
                                                       return changed;
                                                   }),
                               "all radial bands participate, including the outermost layer");
    if (refinement == 0) {
        checkRejections(failures, *fields, inventory);
    }
}
} // namespace

int runMixingRegionsTests() {
    int failures = 0;
    checkTiedOffers(failures);
    checkDraws(failures);
    checkWeights(failures);
    checkRegions(failures, 0);
    checkRegions(failures, 1);
    return failures;
}
} // namespace derivean::simulation::test
