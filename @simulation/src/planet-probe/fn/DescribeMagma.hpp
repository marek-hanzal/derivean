#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline world::MaterialBalance magmaProbeBalance(const world::MagmaAmount& amount) {
    return {.mass = amount.mass, .internalEnergy = amount.internalEnergy};
}

[[nodiscard]] inline nlohmann::json describeMagmaAmount(const world::MaterialBalance& amount) {
    return {{"massCounts", world::encodeCount(amount.mass)},
            {"massKilograms", world::massKilograms(amount)},
            {"energyCounts", world::encodeCount(amount.internalEnergy)},
            {"energyJoules", world::internalEnergyJoules(amount)}};
}

[[nodiscard]] inline nlohmann::json describeMagmaBudget(const world::MaterialBalance& extracted,
                                                        const world::MaterialBalance& delivered) {
    // At equal masses the host can still have received heat along the path.
    auto emplaced = extracted;
    if (delivered.mass < 0 || !world::postChange(emplaced, delivered, true) || emplaced.mass < 0) {
        return nullptr;
    }
    return {{"extracted", describeMagmaAmount(extracted)},
            {"delivered", describeMagmaAmount(delivered)},
            {"emplaced", describeMagmaAmount(emplaced)}};
}

[[nodiscard]] inline nlohmann::json describeSurfaceLocation(std::uint32_t cellIndex, world::Vector3Double direction) {
    if (!(std::abs(world::computeVectorLengthSquared(direction) - 1.) <= world::projectionRoundoff)) {
        return nullptr;
    }
    const auto coordinates = sphere::computeGeographicCoordinatesDegrees(direction);
    return {{"cellIndex", cellIndex},
            {"directionUnit", describeCoordinates(direction)},
            {"latitudeDegrees", coordinates.latitudeDegrees},
            {"longitudeDegrees", coordinates.longitudeDegrees}};
}

[[nodiscard]] inline nlohmann::json describeMagmaLocation(std::uint32_t cellIndex, std::uint32_t markerIndex,
                                                          world::Vector3Double direction) {
    auto entry = describeSurfaceLocation(cellIndex, direction);
    if (!entry.is_null()) {
        entry["markerIndex"] = markerIndex;
    }
    return entry;
}

[[nodiscard]] inline nlohmann::json describeMagmaPath(const MagmaPath& path) {
    auto entry = describeMagmaLocation(path.cellIndex, path.markerIndex, path.direction);
    const auto& transfer = path.transfer;
    auto budget = describeMagmaBudget(magmaProbeBalance(transfer.extracted), magmaProbeBalance(transfer.delivered));
    const double endHeightMeters = path.sourceHeightMeters + path.riseMeters;
    if (entry.is_null() || budget.is_null() || !std::isfinite(endHeightMeters) ||
        !std::isfinite(path.outletHeightMeters) || !std::isfinite(path.sourceTemperatureKelvin) ||
        !std::isfinite(path.hostTemperatureKelvin) || !std::isfinite(path.mouthWidthMeters) ||
        !std::isfinite(path.feederWidthMeters) || !std::isfinite(path.pressureHeadPascals) ||
        !std::isfinite(path.velocityMetersPerSecond) || !std::isfinite(path.travelSeconds) ||
        !std::isfinite(path.upwellingKilograms) || !std::isfinite(path.availableMeltKilograms)) {
        return nullptr;
    }
    // Report the accepted transport only. A surface opening cannot establish a route from depth.
    const auto extracted = transfer.extracted.mass;
    const auto delivered = transfer.delivered.mass;
    entry["state"] = extracted == 0           ? "noTransfer"
                     : delivered == 0         ? "emplaced"
                     : delivered == extracted ? "delivered"
                                              : "partiallyDelivered";
    entry["sourceHeightMeters"] = path.sourceHeightMeters;
    entry["sourceDepthMeters"] = -path.sourceHeightMeters;
    entry["outletHeightMeters"] = path.outletHeightMeters;
    entry["outletDepthMeters"] = -path.outletHeightMeters;
    entry["endHeightMeters"] = endHeightMeters;
    entry["endDepthMeters"] = -endHeightMeters;
    entry["sourceTemperatureKelvin"] = path.sourceTemperatureKelvin;
    entry["hostTemperatureKelvin"] = path.hostTemperatureKelvin;
    entry["mouthWidthMeters"] = path.mouthWidthMeters;
    entry["feederWidthMeters"] = path.feederWidthMeters;
    entry["pressureHeadPascals"] = path.pressureHeadPascals;
    entry["velocityMetersPerSecond"] = path.velocityMetersPerSecond;
    entry["riseMeters"] = path.riseMeters;
    entry["travelSeconds"] = path.travelSeconds;
    entry["upwellingKilograms"] = path.upwellingKilograms;
    entry["availableMeltKilograms"] = path.availableMeltKilograms;
    entry["transfer"] = std::move(budget);
    return entry;
}

[[nodiscard]] inline bool appendTransportInterval(nlohmann::json& reading, const MantleFlow& flow) {
    if (!time::isFiniteSimulationClock(flow.start) || !(flow.durationSeconds > 0.) ||
        !std::isfinite(flow.durationSeconds)) {
        return false;
    }
    reading["start"] = {{"epochSeconds", flow.start.epochSeconds}, {"localSeconds", flow.start.localSeconds}};
    reading["durationSeconds"] = flow.durationSeconds;
    // Only closed intervals retain their inputs on the flow. A partial interval replays from openingMagma.
    reading["intervalClosed"] = !flow.closedIntervalInputCounts.empty();
    return true;
}

[[nodiscard]] inline bool appendMagmaInterval(nlohmann::json& reading, const MantleFlow& flow, std::uint32_t count,
                                              std::uint32_t column) {
    if (!appendTransportInterval(reading, flow)) {
        return false;
    }
    auto paths = nlohmann::json::array();
    std::optional<std::uint32_t> previousMarker;
    for (const auto& path : flow.magmaPaths) {
        if (path.cellIndex >= count || path.markerIndex >= count ||
            (previousMarker && path.markerIndex <= *previousMarker)) {
            return false;
        }
        previousMarker = path.markerIndex;
        if (path.cellIndex == column) {
            auto entry = describeMagmaPath(path);
            if (entry.is_null()) {
                return false;
            }
            paths.push_back(std::move(entry));
        }
    }
    reading["paths"] = std::move(paths);
    return true;
}

[[nodiscard]] inline bool appendMagmaAccounts(nlohmann::json& reading, const world::MagmaInventory& magma,
                                              std::uint32_t count, std::uint32_t column,
                                              nlohmann::json* outlets = nullptr) {
    if (column >= count || (!magma.byCell.empty() && magma.byCell.size() != count) ||
        (magma.byCell.empty() && !magma.outlets.empty())) {
        return false;
    }

    world::MaterialBalance extracted{};
    world::MaterialBalance delivered{};
    for (const auto& budget : magma.byCell) {
        if (budget.delivered.mass < 0 || budget.delivered.mass > budget.extracted.mass ||
            !world::postChange(extracted, magmaProbeBalance(budget.extracted)) ||
            !world::postChange(delivered, magmaProbeBalance(budget.delivered))) {
            return false;
        }
    }
    const auto local = magma.byCell.empty() ? world::MagmaBudget{} : magma.byCell[column];
    auto byCell = describeMagmaBudget(magmaProbeBalance(local.extracted), magmaProbeBalance(local.delivered));
    auto planet = describeMagmaBudget(extracted, delivered);
    if (byCell.is_null() || planet.is_null()) {
        return false;
    }

    world::MaterialBalance held{};
    world::MaterialBalance localHeld{};
    for (const auto& outlet : magma.outlets) {
        const auto liquid = magmaProbeBalance(outlet.liquid);
        if (outlet.cellIndex >= count || outlet.markerIndex >= count || liquid.mass <= 0 ||
            !world::postChange(held, liquid)) {
            return false;
        }
        if (outlet.cellIndex != column) {
            continue;
        }
        if (!world::postChange(localHeld, liquid)) {
            return false;
        }
        if (!outlets) {
            continue;
        }
        auto entry = describeMagmaLocation(column, outlet.markerIndex, outlet.direction);
        if (entry.is_null() || !std::isfinite(outlet.heightMeters) || !std::isfinite(outlet.widthMeters)) {
            return false;
        }
        entry["heightMeters"] = outlet.heightMeters;
        entry["depthMeters"] = -outlet.heightMeters;
        entry["widthMeters"] = outlet.widthMeters;
        entry["liquid"] = describeMagmaAmount(liquid);
        outlets->push_back(std::move(entry));
    }
    // Held is the current subset of the upper stock. Cooled arrivals stay in gross delivery.
    byCell["held"] = describeMagmaAmount(localHeld);
    planet["held"] = describeMagmaAmount(held);
    reading["byCell"] = std::move(byCell);
    reading["planet"] = std::move(planet);
    return true;
}

[[nodiscard]] inline bool appendMagma(nlohmann::json& volume, const PlanetMaterials& materials, std::uint32_t column) {
    if (!materials.inventory || !materials.inventory->grid) {
        return false;
    }
    const auto count = materials.inventory->grid->totalCellCount;
    const auto& magma = materials.inventory->magma;
    const auto& flow = materials.mantleFlow;
    if (!flow && magma.byCell.empty()) {
        return column < count && magma.outlets.empty();
    }
    nlohmann::json reading{{"cellIndex", column},
                           {"massFractionBits", world::massFractionBits},
                           {"energyFractionBits", world::internalEnergyFractionBits},
                           {"sourceSilicateLayer", 2},
                           {"hostSilicateLayer", 3},
                           {"extractionIncludedInRadialTransfer", true},
                           {"heldIncludedInHostStock", true}};
    auto outlets = nlohmann::json::array();
    if (!appendMagmaAccounts(reading, magma, count, column, &outlets)) {
        return false;
    }
    reading["outlets"] = std::move(outlets);
    if (flow && (!appendMagmaInterval(reading, *flow, count, column) ||
                 !appendMagmaAccounts(reading["opening"], flow->openingMagma, count, column))) {
        return false;
    }
    volume["magma"] = std::move(reading);
    return true;
}

} // namespace derivean::simulation::planet
