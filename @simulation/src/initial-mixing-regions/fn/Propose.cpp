#include "initial-mixing-regions/fn/Propose.hpp"
#include "initial-mixing-regions/fn/Regions.hpp"
#include "initial-mixing-regions/schema/Offer.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <new>
#include <stdexcept>
#include <tuple>

namespace derivean::simulation::initialMixing {
namespace {
std::expected<double, std::string> measureBody(const world::MaterialFields& fields,
                                               std::span<const Inventory> inventories) {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("S08 mixing regions require homogeneous matter at rest within every tetrahedron");
    }
    if (fields.extents.empty() || inventories.size() != fields.extents.size()) {
        return std::unexpected("mixing requires a nonempty volume and inventory for every S01 point");
    }
    double outerSquaredRadius = 0;
    for (std::size_t point = 0; point < inventories.size(); ++point) {
        const auto& inventory = inventories[point];
        const double total = inventory.ironKilograms + inventory.silicateKilograms;
        if (inventory.ironKilograms < 0 || inventory.silicateKilograms < 0 || !(total > 0) || !std::isfinite(total)) {
            return std::unexpected(std::format("mixing point {} invalid iron {} kg, silicate {} kg", point,
                                               inventory.ironKilograms, inventory.silicateKilograms));
        }
        const auto& extent = fields.extents[point];
        const double volume = materialVolumeCubicMeters(extent);
        if (!(volume > 0) || !std::isfinite(volume)) {
            return std::unexpected(std::format("mixing point {} invalid volume {} m^3", point, volume));
        }
        for (const auto& corner : extent.cornersMeters) {
            outerSquaredRadius = std::max(outerSquaredRadius, computeVectorLengthSquared(corner));
        }
    }
    if (!std::isnormal(outerSquaredRadius)) {
        return std::unexpected(std::format("mixing invalid squared body radius {} m^2", outerSquaredRadius));
    }
    return outerSquaredRadius;
}

auto orderedCorners(const world::MaterialVolume& extent) {
    std::array<std::array<double, 3>, 4> corners;
    std::ranges::transform(extent.cornersMeters, corners.begin(), [](const auto& corner) {
        return std::array{corner.coordinateX, corner.coordinateY, corner.coordinateZ};
    });
    std::ranges::sort(corners);
    return corners;
}

double orderOffers(std::vector<Offer>& offers, std::span<const world::MaterialVolume> extents) {
    std::ranges::sort(offers, [&](const Offer& first, const Offer& second) {
        const auto firstKey = std::tie(first.meanSquaredRadius, first.kilograms);
        const auto secondKey = std::tie(second.meanSquaredRadius, second.kilograms);
        if (firstKey != secondKey) {
            return firstKey < secondKey;
        }
        // Equal offers can carry different energies. Distinct S01 interiors cannot share all four corners.
        return orderedCorners(extents[first.point]) < orderedCorners(extents[second.point]);
    });
    world::CompensatedSum total;
    for (const auto& offer : offers) {
        accumulate(total, offer.kilograms);
    }
    return combined(total);
}

std::expected<std::vector<Request>, std::string> match(std::vector<Offer>& iron, std::vector<Offer>& silicate,
                                                       std::span<const world::MaterialVolume> extents,
                                                       Settings settings) {
    const double ironKilograms = orderOffers(iron, extents);
    const double silicateKilograms = orderOffers(silicate, extents);
    const double exchanged = std::min(ironKilograms, silicateKilograms);
    if (!std::isnormal(exchanged) || !std::isfinite(ironKilograms) || !std::isfinite(silicateKilograms)) {
        return std::unexpected(std::format("mixing seed {}, amplitude {}, radius {} m has no representable pair "
                                           "(iron {} kg, silicate {} kg)",
                                           settings.seed, settings.amplitude, settings.lengthMeters, ironKilograms,
                                           silicateKilograms));
    }
    auto& larger = ironKilograms > silicateKilograms ? iron : silicate;
    const double proportion = exchanged / std::max(ironKilograms, silicateKilograms);
    for (auto& offer : larger) {
        offer.kilograms *= proportion;
    }

    // Merge the two cumulative mass partitions. Every step retires at least one source.
    std::vector<Request> requests;
    requests.reserve(iron.size() + silicate.size() - 1);
    auto first = iron.begin();
    auto second = silicate.begin();
    while (first != iron.end() && second != silicate.end()) {
        const double kilograms = std::min(first->kilograms, second->kilograms);
        if (!(kilograms > 0)) {
            return std::unexpected(std::format("unrepresentable mixing request between points {} and {} ({} kg)",
                                               first->point, second->point, kilograms));
        }
        requests.emplace_back(first->point, second->point, kilograms);
        first->kilograms -= kilograms;
        second->kilograms -= kilograms;
        if (first->kilograms == 0) {
            ++first;
        }
        if (second->kilograms == 0) {
            ++second;
        }
    }
    return requests;
}
} // namespace

std::expected<std::vector<Request>, std::string> propose(const world::MaterialFields& fields,
                                                         std::span<const Inventory> inventories,
                                                         Settings settings) try {
    const double squaredLength = settings.lengthMeters * settings.lengthMeters;
    if (!(settings.lengthMeters > 0 && std::isnormal(squaredLength) && settings.amplitude >= 0 &&
          settings.amplitude <= 1)) {
        return std::unexpected(std::format("mixing requires amplitude in [0,1] and positive representable radius "
                                           "(got {}, {} m)",
                                           settings.amplitude, settings.lengthMeters));
    }
    const auto outerSquaredRadius = measureBody(fields, inventories);
    if (!outerSquaredRadius) {
        return std::unexpected(outerSquaredRadius.error());
    }
    if (settings.amplitude == 0) {
        return std::vector<Request>{};
    }
    const auto centers = chooseCenters(settings.seed, std::sqrt(*outerSquaredRadius));
    if (!centers) {
        return std::unexpected(centers.error());
    }
    std::vector<Offer> iron;
    std::vector<Offer> silicate;
    for (std::size_t point = 0; point < inventories.size(); ++point) {
        const auto& extent = fields.extents[point];
        const double weight = regionWeight(*centers, squaredLength, extent);
        // Corner radii retain the thin outer shell even on a coarse angular mesh.
        double meanSquaredRadius = 0;
        for (const auto& corner : extent.cornersMeters) {
            meanSquaredRadius += 0.25 * computeVectorLengthSquared(corner);
        }
        const double depthFactor = 1 - meanSquaredRadius / *outerSquaredRadius;
        const double available = weight > 0 ? inventories[point].ironKilograms : inventories[point].silicateKilograms;
        const double kilograms = available * settings.amplitude * depthFactor * std::abs(weight);
        if (kilograms > 0) {
            auto& offers = weight > 0 ? iron : silicate;
            offers.emplace_back(point, meanSquaredRadius, kilograms);
        }
    }
    return match(iron, silicate, fields.extents, settings);
} catch (const std::bad_alloc&) {
    return std::unexpected("mixing region allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("mixing region storage capacity exceeded");
}
} // namespace derivean::simulation::initialMixing
