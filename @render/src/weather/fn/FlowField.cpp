// 259 lines. One flow projection owns neighbour continuity, surface selection and atlas support for both draws.
#include "weather/fn/FlowField.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace derivean::render {
namespace {

constexpr uint32_t MaxSide = 160;
constexpr float MinMeltDepth = 0.001f;
constexpr float MinCurrentTau = 0.002f;

bool valid(const VolcanicFlowCell& c) {
    return c.radiusM > 0.0f && c.depthM > 0.0f && std::isfinite(c.radiusM) && std::isfinite(c.depthM)
        && std::isfinite(c.temperatureK) && std::isfinite(c.velocityX) && std::isfinite(c.velocityZ)
        && std::all_of(c.floor.begin(), c.floor.end(), [](double x) { return std::isfinite(x); });
}

glm::ivec2 gridPoint(const Position& p, const Position& reference, double spacing) {
    return {int(std::floor((p[0] - reference[0]) / spacing)), int(std::floor((p[2] - reference[2]) / spacing))};
}

uint64_t gridKey(glm::ivec2 at) {
    return (uint64_t(uint32_t(at.x)) << 32) | uint32_t(at.y);
}

double surfaceY(const VolcanicFlowCell& cell) { return cell.floor[1] + cell.depthM; }

bool sharesGeometry(const VolcanicFlowCell& cell, const VolcanicFlowCell& other, glm::ivec2 offset) {
    const double spacing = double(cell.radiusM) * 2.0;
    return std::abs(cell.radiusM - other.radiusM) <= 0.02 * cell.radiusM
        && std::abs(other.floor[0] - cell.floor[0] - offset.x * spacing) <= 0.12 * spacing
        && std::abs(other.floor[2] - cell.floor[2] - offset.y * spacing) <= 0.12 * spacing;
}

std::vector<const VolcanicFlowCell*> visibleLava(std::span<const VolcanicFlowCell* const> sources) {
    if (sources.empty()) return {};
    const double spacing = 2.0 * sources.front()->radiusM;
    const Position reference = sources.front()->floor;
    std::vector<const VolcanicFlowCell*> tiles;
    std::unordered_multimap<uint64_t, size_t> buckets;
    tiles.reserve(sources.size());
    buckets.reserve(sources.size());
    for (const auto* cell : sources) {
        const glm::ivec2 at = gridPoint(cell->floor, reference, spacing);
        size_t existing = tiles.size();
        for (int z = -1; z <= 1 && existing == tiles.size(); ++z) {
            for (int x = -1; x <= 1 && existing == tiles.size(); ++x) {
                const auto [first, last] = buckets.equal_range(gridKey(at + glm::ivec2(x, z)));
                for (auto it = first; it != last; ++it) {
                    if (sharesGeometry(*cell, *tiles[it->second], glm::ivec2(0))) {
                        existing = it->second;
                        break;
                    }
                }
            }
        }
        if (existing == tiles.size()) {
            buckets.emplace(gridKey(at), existing);
            tiles.push_back(cell);
        } else if (surfaceY(*cell) > surfaceY(*tiles[existing])) {
            tiles[existing] = cell;
        }
    }
    return tiles;
}

void makeLava(SurfaceFlows& out, std::span<const VolcanicFlowCell* const> tiles) {
    if (tiles.empty()) return;
    out.lavaOrigin = tiles.front()->floor;
    const double spacing = 2.0 * tiles.front()->radiusM;
    Position reference = out.lavaOrigin;
    reference[0] -= 0.5 * spacing;
    reference[2] -= 0.5 * spacing;
    std::unordered_multimap<uint64_t, const VolcanicFlowCell*> neighbors;
    neighbors.reserve(tiles.size());
    for (const auto* c : tiles) neighbors.emplace(gridKey(gridPoint(c->floor, reference, spacing)), c);

    out.lava.reserve(tiles.size());
    out.lavaLights.reserve(tiles.size());
    for (const auto* c : tiles) {
        glm::vec4 corners{};
        glm::vec4 warmth{};
        const glm::ivec2 at = gridPoint(c->floor, reference, spacing);
        const auto near = [&](glm::ivec2 direction) -> const VolcanicFlowCell* {
            const auto [first, last] = neighbors.equal_range(gridKey(at + direction));
            const VolcanicFlowCell* best = nullptr;
            for (auto it = first; it != last; ++it) {
                const auto* n = it->second;
                if (sharesGeometry(*c, *n, direction) && (!best || surfaceY(*n) > surfaceY(*best))) best = n;
            }
            return best;
        };
        const std::array<const VolcanicFlowCell*, 4> sides{
            near({-1, 0}), near({1, 0}), near({0, -1}), near({0, 1})};
        uint32_t exposedSides = 0;
        uint32_t bankCorners = 0;
        for (size_t side = 0; side < sides.size(); ++side) {
            if (!sides[side]) exposedSides |= 1u << side;
        }
        for (int i = 0; i < 4; ++i) {
            const int sx = (i & 1) ? 1 : -1;
            const int sz = (i & 2) ? 1 : -1;
            const auto* acrossX = sides[i & 1];
            const auto* acrossZ = sides[2 + ((i >> 1) & 1)];
            const auto* diagonal = near({sx, sz});
            if (!acrossX && !acrossZ && !diagonal) bankCorners |= 1u << i;
            double sum = surfaceY(*c);
            float kelvin = c->temperatureK;
            int count = 1;
            for (const auto* n : {acrossX, acrossZ, diagonal}) {
                if (!n) continue;
                sum += surfaceY(*n);
                kelvin += n->temperatureK;
                ++count;
            }
            corners[i] = float(sum / count - out.lavaOrigin[1]);
            warmth[i] = kelvin / float(count);
        }
        const auto temperature = [&](float kelvin) {
            return std::isfinite(kelvin) && kelvin > 0.0f ? kelvin : c->temperatureK;
        };
        out.lava.push_back({{float(c->floor[0] - out.lavaOrigin[0]), 0.0f,
                             float(c->floor[2] - out.lavaOrigin[2]), c->radiusM},
                            {c->depthM, c->velocityX, c->velocityZ, 0.0f}, corners, warmth,
                            {temperature(c->coreTemperatureK), temperature(c->baseTemperatureK), float(exposedSides), float(bankCorners)}});
        const double topY = out.lavaOrigin[1] + glm::dot(corners, glm::vec4(0.25f));
        const float skin = glm::dot(warmth, glm::vec4(0.25f));
        if (skin > 800.0f) out.lavaLights.push_back({{c->floor[0], topY + 0.10, c->floor[2]}, c->radiusM, skin});
        const float core = temperature(c->coreTemperatureK);
        if (exposedSides != 0 && core > std::max(950.0f, skin + 50.0f)) {
            constexpr std::array<std::array<int, 2>, 4> directions{{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}};
            const float sideRadius = 0.5f * std::sqrt(2.0f * c->radiusM * c->depthM);
            for (size_t side = 0; side < sides.size(); ++side) {
                if ((exposedSides & (1u << side)) == 0) continue;
                const auto [dx, dz] = directions[side];
                out.lavaLights.push_back({{c->floor[0] + dx * c->radiusM, topY - 0.5 * c->depthM,
                                           c->floor[2] + dz * c->radiusM}, sideRadius, core});
            }
        }
    }
}

void extendCurrentBounds(SurfaceGrid& out, std::span<const size_t> active) {
    constexpr size_t Channels = 4;
    for (size_t tile : active) {
        const int width = int(out.width);
        const glm::ivec2 at{int(tile % out.width), int(tile / out.width)};
        const float* const sample = out.pixels.data() + tile * Channels;
        const auto neighbor = [&](glm::ivec2 offset) -> const float* {
            const auto p = at + offset;
            if (p.x < 0 || p.x >= width || p.y < 0 || p.y >= int(out.height)) return nullptr;
            const auto* item = out.pixels.data() + size_t(p.y * width + p.x) * Channels;
            return item[2] > 0.001f ? item : nullptr;
        };
        const auto rise = [&](glm::ivec2 axis) {
            const auto* behind = neighbor(-axis);
            const auto* ahead = neighbor(axis);
            const float change = (ahead ? ahead[0] - sample[0] : 0.0f) + (behind ? sample[0] - behind[0] : 0.0f);
            return std::abs(change) * (behind && ahead ? 0.25f : 0.50f);
        };
        // Same one-/two-sided slopes as the sampled ray slab, at its four corners.
        const float margin = rise({1, 0}) + rise({0, 1});
        out.low = std::min(out.low, sample[0] - margin);
        out.depth = std::max(out.depth, sample[0] + margin + sample[1] * 1.35f);
    }
}

void makeGrid(SurfaceGrid& out, std::span<const VolcanicFlowCell* const> tiles, bool liftedAsh,
              std::span<const LavaTile> lava = {}) {
    if (tiles.empty()) return;
    double cell = std::numeric_limits<double>::infinity();
    Position origin{cell, cell, cell};
    Position end{-cell, -cell, -cell};
    glm::dvec2 momentum{};
    double weight = 0.0;
    for (const auto* c : tiles) {
        const double radius = c->radiusM;
        const double speed = std::hypot(c->velocityX, c->velocityZ);
        // The rolling dilute ash above the dense basal layer occupies the same
        // planform. Spread its measured optical column through this lift.
        const double lifted = c->depthM + (liftedAsh ? std::min(radius * 1.05, speed * 0.66) : 0.0);
        origin[0] = std::min(origin[0], c->floor[0] - radius);
        origin[1] = std::min(origin[1], c->floor[1]);
        origin[2] = std::min(origin[2], c->floor[2] - radius);
        end[0] = std::max(end[0], c->floor[0] + radius);
        end[1] = std::max(end[1], c->floor[1] + lifted * 1.35);
        end[2] = std::max(end[2], c->floor[2] + radius);
        cell = std::min(cell, 2.0 * radius);
        const double amount = double(liftedAsh ? c->opticalDepth : c->depthM) * radius * radius;
        momentum += glm::dvec2(c->velocityX, c->velocityZ) * amount;
        weight += amount;
    }
    const double width = end[0] - origin[0];
    const double height = end[2] - origin[2];
    cell = std::max({cell, width / MaxSide, height / MaxSide, 1.0});
    out.width = std::clamp(uint32_t(std::ceil(width / cell)), 1u, MaxSide);
    out.height = std::clamp(uint32_t(std::ceil(height / cell)), 1u, MaxSide);
    out.origin = origin;
    out.cell = float(cell);
    out.depth = float(end[1] - origin[1]);
    out.velocity = glm::vec2(momentum / std::max(weight, 1.0));
    const size_t layer = size_t(out.width) * out.height * 4;
    out.pixels.assign(layer * 2, 0.0f);
    std::vector<size_t> active;
    if (liftedAsh) active.reserve(tiles.size());
    for (size_t tile = 0; tile < tiles.size(); ++tile) {
        const auto* c = tiles[tile];
        const glm::ivec2 at = gridPoint(c->floor, origin, cell);
        const uint32_t x = uint32_t(std::clamp(at.x, 0, int(out.width) - 1));
        const uint32_t z = uint32_t(std::clamp(at.y, 0, int(out.height) - 1));
        const size_t index = size_t(z) * out.width + x;
        float* pixel = out.pixels.data() + 4 * index;
        const float speed = std::hypot(c->velocityX, c->velocityZ);
        const float amount = liftedAsh ? c->opticalDepth : c->temperatureK;
        if (pixel[1] > 0.0f) {
            if (liftedAsh && amount <= pixel[2]) continue;
            if (!liftedAsh && surfaceY(*c) <= origin[1] + pixel[0] + pixel[1]) continue;
        } else if (liftedAsh) active.push_back(index);
        pixel[0] = float(c->floor[1] - origin[1]);
        pixel[1] = c->depthM + (liftedAsh ? std::min(c->radiusM * 1.05f, speed * 0.66f) : 0.0f);
        pixel[2] = amount;
        pixel[3] = liftedAsh ? c->temperatureK : speed;
        const bool clip = cell > 2.02 * c->radiusM;
        float* footprint = pixel + layer;
        footprint[0] = float(c->floor[0] - (origin[0] + (x + 0.5) * cell));
        footprint[1] = float(c->floor[2] - (origin[2] + (z + 0.5) * cell));
        footprint[2] = clip ? c->radiusM : 0.0f;
        if (!lava.empty()) footprint[3] = lava[tile].interior.w;
        out.clipsFootprints |= clip;
    }
    if (liftedAsh) extendCurrentBounds(out, active);
}

} // namespace

SurfaceFlows surfaceFlows(std::span<const VolcanicFlowCell> flow) {
    SurfaceFlows out;
    std::vector<const VolcanicFlowCell*> lava;
    std::vector<const VolcanicFlowCell*> current;
    for (const auto& c : flow) {
        if (!valid(c)) continue;
        if (c.kind == VolcanicFlowKind::Lava && c.depthM >= MinMeltDepth) lava.push_back(&c);
        if (c.kind == VolcanicFlowKind::Pyroclastic && c.opticalDepth >= MinCurrentTau && std::isfinite(c.opticalDepth)) {
            current.push_back(&c);
        }
    }
    const auto visible = visibleLava(lava);
    makeLava(out, visible);
    makeGrid(out.melt, visible, false, out.lava);
    makeGrid(out.current, current, true);
    return out;
}

} // namespace derivean::render
