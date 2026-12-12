#include "query/fn/ReadPlanetQuery.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-probe/fn/ReadMaterialTransfer.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

namespace derivean::simulation::query {
namespace {

template <typename Number> Number readNumber(std::string_view text, std::string_view option) {
    Number value{};
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        throw std::invalid_argument("Invalid number for " + std::string(option));
    }
    if constexpr (std::is_floating_point_v<Number>) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Expected a finite value for " + std::string(option));
        }
    }
    return value;
}

time::SimulationClock readTarget(std::string_view text) {
    if (!text.ends_with('s')) {
        throw std::invalid_argument("Use absolute seconds with --at, for example --at 4.125s");
    }
    text.remove_suffix(1);
    const auto point = text.find('.');
    const auto whole = readNumber<std::uint64_t>(text.substr(0, point), "--at");
    // Split integer seconds before conversion. Near the generation boundary
    // rounding the complete decimal to binary64 would skip entire seconds.
    const auto lowBits = static_cast<unsigned>(
        std::max(0, static_cast<int>(std::bit_width(whole)) - std::numeric_limits<double>::digits));
    const auto upper = (whole >> lowBits) << lowBits;
    auto clock = time::advanceSimulationClock({}, static_cast<double>(upper));
    clock = time::advanceSimulationClock(clock, static_cast<double>(whole - upper));
    if (point != std::string_view::npos) {
        if (text.find_first_not_of("0123456789", point + 1) != std::string_view::npos) {
            throw std::invalid_argument("Expected decimal seconds for --at");
        }
        const double fraction = readNumber<double>(text.substr(point), "--at");
        clock = time::advanceSimulationClock(clock, fraction);
    }
    return clock;
}

void appendTarget(PlanetQuery& query, std::string_view text) {
    const auto target = readTarget(text);
    const auto previous = query.targets.empty() ? time::SimulationClock{} : query.targets.back();
    if (!query.targets.empty() && time::compareSimulationClocks(target, previous) <= 0) {
        throw std::invalid_argument("Provide --at targets in strictly increasing order");
    }
    query.targets.push_back(target);
}

} // namespace

PlanetQuery readPlanetQuery(std::span<char* const> arguments) {
    PlanetQuery query{};
    std::optional<double> latitude;
    std::optional<double> longitude;
    std::optional<std::string_view> action;
    bool coarsen = false;
    std::set<std::string_view> supplied;
    while (!arguments.empty()) {
        const std::string_view option = arguments.front();
        if (arguments.size() < 2 || std::string_view(arguments[1]).starts_with("--")) {
            throw std::invalid_argument("Missing value for " + std::string(option));
        }
        if (option != "--at" && !supplied.insert(option).second) {
            throw std::invalid_argument("Duplicate option " + std::string(option));
        }
        const std::string_view value = arguments[1];
        arguments = arguments.subspan(2);
        if (option == "--load-checkpoint" || option == "--save-checkpoint") {
            if (value.empty()) {
                throw std::invalid_argument("Missing checkpoint path");
            }
            (option == "--load-checkpoint" ? query.checkpoint.load : query.checkpoint.save) =
                std::filesystem::path(value);
        } else if (option == "--resident-blocks") {
            query.checkpoint.residentBlocks = readNumber<std::size_t>(value, option);
            if (!query.checkpoint.residentBlocks) {
                throw std::invalid_argument("Specify a positive cache size");
            }
        } else if (option == "--seed") {
            query.configuration.seed = readNumber<std::uint64_t>(value, option);
        } else if (option == "--cells") {
            const auto width = world::panelWidthForCellCount(readNumber<std::uint64_t>(value, option));
            if (!width) {
                throw std::invalid_argument("Use --cells 2646 or --cells 10584");
            }
            query.configuration.panelWidth = *width;
        } else if (option == "--history-portion") {
            query.historyPortionIdentifier = readNumber<std::uint64_t>(value, option);
            if (!*query.historyPortionIdentifier) {
                throw std::invalid_argument("Expected a positive portion identifier");
            }
        } else if (option == "--transfer" || option == "--coarsen") {
            if (action) {
                throw std::invalid_argument("Supply one --transfer or --coarsen per request");
            }
            coarsen = option == "--coarsen";
            action = value;
        } else if (option == "--at") {
            appendTarget(query, value);
        } else if (option == "--cell") {
            query.surfaceCellIndex = readNumber<std::uint32_t>(value, option);
        } else if (option == "--latitude") {
            latitude = readNumber<double>(value, option);
        } else if (option == "--longitude") {
            longitude = readNumber<double>(value, option);
        } else if (option == "--depth") {
            query.depthMeters = readNumber<double>(value, option);
        } else if (option == "--voxel-edge") {
            query.voxel.edgeMeters = readNumber<double>(value, option);
        } else if (option == "--voxel-yaw") {
            query.voxel.yawDegrees = readNumber<double>(value, option);
        } else if (option == "--voxel-pitch") {
            query.voxel.pitchDegrees = readNumber<double>(value, option);
        } else if (option == "--voxel-roll") {
            query.voxel.rollDegrees = readNumber<double>(value, option);
        } else if (option == "--horizontal-refinements") {
            query.horizontalRefinements = readNumber<unsigned>(value, option);
        } else if (option == "--depth-refinements") {
            query.depthRefinements = readNumber<unsigned>(value, option);
        } else if (option == "--format") {
            if (value != "jsonl") {
                throw std::invalid_argument("Use --format jsonl");
            }
        } else {
            throw std::invalid_argument("Unknown option " + std::string(option));
        }
    }
    if (!query.checkpoint.load.empty() && (supplied.contains("--seed") || supplied.contains("--cells"))) {
        throw std::invalid_argument("A checkpoint supplies both seed and resolution");
    }
    if (query.checkpoint.load.empty() && supplied.contains("--resident-blocks")) {
        throw std::invalid_argument("--resident-blocks requires --load-checkpoint");
    }
    if (latitude || longitude) {
        if (!latitude || !longitude || supplied.contains("--cell")) {
            throw std::invalid_argument("Specify either --cell or both --latitude and --longitude");
        }
        if (std::abs(*latitude) > 90.0 || std::abs(*longitude) > 180.0) {
            throw std::invalid_argument("Use latitude in [-90,90] and longitude in [-180,180] degrees");
        }
        query.direction = sphere::computeDirectionFromGeographicDegrees(*latitude, *longitude);
    }
    if (query.surfaceCellIndex >= world::surfaceCellCount(query.configuration.panelWidth)) {
        throw std::invalid_argument("Cell index exceeds the active grid");
    }
    if (std::max(query.horizontalRefinements, query.depthRefinements) > world::maximumRefinements) {
        throw std::invalid_argument("Refinement limit is " + std::to_string(world::maximumRefinements));
    }
    if (query.targets.empty() && query.checkpoint.load.empty()) {
        query.targets.emplace_back();
    }
    if (action) {
        const auto payload = nlohmann::json::parse(*action, nullptr, false);
        const auto count = world::surfaceCellCount(query.configuration.panelWidth);
        if (coarsen) {
            query.action = planet::readVolumeCoarsening(payload, count);
        } else {
            query.action = planet::readMaterialTransfer(payload, count);
        }
        if (!query.action) {
            throw std::invalid_argument(
                coarsen ? "Use --coarsen with cellIndex and depthMeters"
                        : "Use --transfer with first and second sites including cellIndex and depthMeters");
        }
        const auto firstStep = std::ranges::find_if(query.targets, [](const auto& target) {
            return time::compareSimulationClocks(target, {}) > 0;
        });
        if (firstStep == query.targets.end() ||
            time::compareSimulationClocks(*firstStep, chronology::planetGenerationEnd) > 0) {
            throw std::invalid_argument("Action requires a positive --at target within generation");
        }
    }
    return query;
}

} // namespace derivean::simulation::query
