#include "geomorphology/fn/LandformInternal.hpp"

#include "channels/fn/ChannelEvolution.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "landform/fn/LandformCoastline.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::geomorphology::detail {

void limitAndReconcileChannels(const AdvanceLandformContext& ctx,
                               const channels::ChannelEvolutionContext& chCtx,
                               const grid::DetailGrid& detail,
                               std::span<const landform::LandformColumn> columns,
                               std::span<const int32_t> ownersToCheck,
                               landform::Landform& target,
                               channels::Channels& channels,
                               std::vector<std::array<double, 4>>& cutBulk) {
    for (int pass = 0; pass < 2; ++pass) {
        channels::limitChannels(chCtx, target, channels);
        auto afterCutBulk = channels::channelCutBulkByOwner(*ctx.grid, channels);
        bool changed = false;
        const auto checkOwner = [&](int owner) {
            const auto before = cutBulk.empty() ? std::array<double, 4>{} : cutBulk[size_t(owner)];
            if (afterCutBulk[size_t(owner)] != before) {
                placeRegionalExchange(detail, columns, {}, {}, target, owner, ctx.ocean.seaLevel,
                                      afterCutBulk[size_t(owner)], ctx.ocean.oceanWet);
                changed = true;
            }
        };
        if (ownersToCheck.empty()) {
            for (int i = 0; i < ctx.grid->cells; ++i) checkOwner(i);
        } else {
            for (int owner : ownersToCheck) checkOwner(owner);
        }
        cutBulk = std::move(afterCutBulk);
        if (!changed) break;
    }
}

void reconcileLandform(AdvanceLandformContext& ctx, core::Workers* workers) {
    const auto& previous = ctx.landform;
    if (!previous) return;
    const landform::LandformColumnContext colCtx{
        *ctx.grid, ctx.crust, ctx.topography, ctx.ocean, ctx.hydrology,
        ctx.temperature, ctx.precipitation, ctx.landform.get(),
    };
    const auto& detail = *previous->grid;
    const int owners = ctx.grid->cells;
    auto& ws = landform::landformWorkspace();
    landform::buildRegionalColumns(colCtx, detail, false, workers, ws.regional);
    const auto& regional = ws.regional;
    const auto cutBulk = previous->channels
        ? channels::channelCutBulkByOwner(*ctx.grid, *previous->channels)
        : std::vector<std::array<double, 4>>{};
    ws.dirtyOwner.assign(size_t(owners), 0);
    auto& dirtyOwner = ws.dirtyOwner;
    const double guard = detail.layerGuard * landform::LayerFloatGuard;
    const double volTol = 32.0 * std::numeric_limits<float>::epsilon();

    const auto checkLimits = [&](int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            const auto targetCut = cutBulk.empty() ? std::array<double, 4>{} : cutBulk[size_t(owner)];
            if (!previous->active[size_t(owner)] && targetCut == std::array<double, 4>{}) continue;
            std::array<double, 4> net{}, moved{};
            for (int k = detail.ownerOffsets[size_t(owner)]; k < detail.ownerOffsets[size_t(owner) + 1]; ++k) {
                const int vertex = detail.ownedVertices[size_t(k)];
                const auto& h = previous->relief[size_t(vertex)];
                const double a = detail.area[size_t(vertex)];
                for (size_t l = 0; l < 4; ++l) {
                    const double v = double(h[l]) * a;
                    net[l] += v;
                    moved[l] += std::abs(v);
                }
                if (h == landform::LandformLayers{}) continue;
                const auto column = landform::readColumn(colCtx, detail, regional, vertex, grid::detailAnchorAt(detail, vertex));
                if (!column.solid || (!column.stableBasin && !column.coastalMarine)) {
                    dirtyOwner[size_t(owner)] = 1;
                    break;
                }
                if (column.coastalMarine) {
                    for (size_t l = 0; l < 4; ++l)
                        if (double(h[l]) < -double(column.base[l]) * guard) { dirtyOwner[size_t(owner)] = 1; break; }
                    if (dirtyOwner[size_t(owner)]) break;
                    continue;
                }
                std::array<double, 4> clamped{h[0], h[1], h[2], h[3]};
                landform::limitVertexRelief(detail, column, clamped);
                bool changed = false;
                for (size_t l = 0; l < 4; ++l) changed |= float(clamped[l]) != h[l];
                if (changed) { dirtyOwner[size_t(owner)] = 1; break; }
            }
            if (!dirtyOwner[size_t(owner)]) {
                for (size_t l = 0; l < 4; ++l)
                    if (std::abs(net[l] - targetCut[l]) > volTol * (moved[l] + targetCut[l]))
                        dirtyOwner[size_t(owner)] = 1;
            }
        }
    };
    if (workers && owners >= 1024) workers->parallelFor(owners, checkLimits, 256);
    else checkLimits(0, owners);
    if (std::all_of(dirtyOwner.begin(), dirtyOwner.end(), [](uint8_t d) { return d == 0; })) return;

    const auto applyReconcile = [&](landform::Landform& target, int begin, int end) {
        std::vector<landform::LandformColumn> localCols;
        localCols.reserve(24);
        for (int owner = begin; owner < end; ++owner) {
            if (!dirtyOwner[size_t(owner)]) continue;
            const auto vertices = landform::ownedVertices(detail, owner);
            localCols.clear();
            bool hasCoastal = false;
            for (int v : vertices) {
                localCols.push_back(landform::readColumn(colCtx, detail, regional, v, grid::detailAnchorAt(detail, v)));
                hasCoastal |= localCols.back().coastalMarine;
            }
            const auto targetCut = cutBulk.empty() ? std::array<double, 4>{} : cutBulk[size_t(owner)];
            std::array<bool, 4> layerChanged{};
            for (size_t i = 0; i < vertices.size(); ++i) {
                auto& h = target.relief[size_t(vertices[i])];
                const auto& col = localCols[i];
                if (!col.solid || (!col.stableBasin && !(hasCoastal && col.coastalMarine))) {
                    for (size_t l = 0; l < 4; ++l) { layerChanged[l] |= h[l] != 0.0f; h[l] = 0.0f; }
                    continue;
                }
                std::array<double, 4> clamped{h[0], h[1], h[2], h[3]};
                if (hasCoastal) {
                    for (size_t l = 0; l < 4; ++l) clamped[l] = std::max(clamped[l], -double(col.base[l]) * guard);
                } else {
                    landform::limitVertexRelief(detail, col, clamped);
                }
                for (size_t l = 0; l < 4; ++l) {
                    const float nv = float(clamped[l]);
                    layerChanged[l] |= nv != h[l];
                    h[l] = nv;
                }
            }
            for (size_t l = 0; l < 4; ++l) {
                double net = 0.0, moved = 0.0;
                for (int v : vertices) {
                    const double vol = double(target.relief[size_t(v)][l]) * detail.area[size_t(v)];
                    net += vol;
                    moved += std::abs(vol);
                }
                if (std::abs(net - targetCut[l]) > volTol * (moved + targetCut[l]))
                    layerChanged[l] = true;
            }
            if (hasCoastal && ctx.ocean.seaLevel != ocean::DryWaterLevel) {
                landform::projectCoastalVolumetricEquilibrium(detail, owner, ctx.ocean.seaLevel, localCols, target.relief,
                                                              targetCut, ctx.ocean.oceanWet);
                bool nonzero = false;
                for (int v : vertices) for (float val : target.relief[size_t(v)]) nonzero |= val != 0.0f;
                target.active[size_t(owner)] = nonzero;
            } else {
                projectInteriorTarget(detail, vertices, localCols, false, targetCut, target, owner, layerChanged);
            }
        }
    };
    auto next = std::make_shared<landform::Landform>(*previous);
    if (workers && owners >= 1024) workers->parallelFor(owners, [&](int b, int e) { applyReconcile(*next, b, e); }, 256);
    else applyReconcile(*next, 0, owners);
    ctx.landform = std::move(next);
}

} // namespace derivean::geomorphology::detail
