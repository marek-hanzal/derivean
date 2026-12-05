#include "geomorphology/fn/LandformInternal.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "channels/type/Channels.hpp"
#include "landform/fn/LandformSample.hpp"
#include "profile/fn/StageTrace.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace derivean::geomorphology {
namespace {

geometry::Vec3 interpolateVector(std::span<const geometry::Vec3> field, const grid::TriangleSample& point) {
    return field[point.v[0]] * point.w[0] + field[point.v[1]] * point.w[1] + field[point.v[2]] * point.w[2];
}

geometry::Vec3 upstreamPosition(const AdvanceLandformContext& ctx, int cell, double yearsPerRadius) {
    const auto& grid = *ctx.grid;
    const geometry::Vec3 u = grid.centre[cell];
    const geometry::Vec3 first = ctx.lid.velocity[cell];
    const geometry::Vec3 midpoint = normalized(u - (first - u * dot(u, first)) * (0.5 * yearsPerRadius));
    const geometry::Vec3 midVelocity = interpolateVector(ctx.lid.velocity, grid::locateTriangleUnit(grid, midpoint, cell));
    const geometry::Vec3 tangent = midVelocity - midpoint * dot(midpoint, midVelocity);
    const geometry::Vec3 transported = tangent - (midpoint + u) * (dot(tangent, u) / (1.0 + dot(midpoint, u)));
    return normalized(u - transported * yearsPerRadius);
}

} // namespace

void advanceLandform(AdvanceLandformContext& ctx, core::Workers* workers, double stepYears, bool runoffAvailable) {
    const landform::LandformColumnContext colCtx{
        *ctx.grid, ctx.crust, ctx.topography, ctx.ocean, ctx.hydrology,
        ctx.temperature, ctx.precipitation, ctx.landform.get(),
    };
    const channels::ChannelEvolutionContext chCtx{
        *ctx.grid, ctx.crust, ctx.lid, ctx.topography, ctx.ocean, ctx.hydrology,
    };
    const auto& previous = ctx.landform;
    // Align L7 drainage & relief updates directly with geological steps whenever
    // authoritative fluvial, coastal, or aeolian exchange is present (no multi-Myr lag).
    const bool routing = runoffAvailable &&
        std::any_of(ctx.hydrology.landformExchange.begin(), ctx.hydrology.landformExchange.end(),
            [](const tectonics::SurfaceExchange& cell) {
                return cell.removedM3 != std::array<double, 4>{} || cell.depositedM3 != std::array<double, 2>{};
            });
    const bool moving = previous && stepYears > 0.0
        && std::any_of(previous->active.begin(), previous->active.end(), [](uint8_t active) { return active != 0; })
        && std::any_of(ctx.lid.velocity.begin(), ctx.lid.velocity.end(), [](geometry::Vec3 v) { return dot(v, v) > 0.0; });
    if (!routing && !moving) {
        { profile::ScopedStageTrace st("landform.reconcile", "landform.advance"); detail::reconcileLandform(ctx, workers); }
        if (ctx.landform && ctx.landform->channels) {
            const auto& prevCuts = ctx.landform->channels->cuts;
            std::shared_ptr<channels::Channels> channels;
            bool changed = false;
            auto commitChannels = [&](std::shared_ptr<channels::Channels> ch) {
                auto nextLf = std::make_shared<landform::Landform>(*ctx.landform);
                nextLf->channels = ch && !ch->cuts.empty() ? std::move(ch) : nullptr;
                ctx.landform = std::move(nextLf);
            };
            if (stepYears > 0.0) {
                profile::ScopedStageTrace st("landform.evolveChannels", "landform.advance");
                channels = channels::evolveChannels(chCtx, *ctx.landform, ctx.landform->channels.get(), {}, nullptr, stepYears, workers);
                changed = !channels || channels->cuts != prevCuts;
                if (changed && channels && !channels->cuts.empty()) channels::indexChannels(*ctx.grid, *channels);
                if (changed) commitChannels(std::move(channels));
            } else {
                channels = std::make_shared<channels::Channels>(*ctx.landform->channels);
                channels::limitChannels(chCtx, *ctx.landform, *channels);
                changed = channels->cuts != prevCuts;
                if (changed) commitChannels(std::move(channels));
            }
            if (changed) { profile::ScopedStageTrace st("landform.reconcile", "landform.advance"); detail::reconcileLandform(ctx, workers); }
        }
        return;
    }

    auto next = std::make_shared<landform::Landform>();
    next->grid = previous ? previous->grid : (ctx.catchmentDetail ? ctx.catchmentDetail : grid::makeDetailGrid(ctx.grid));
    const auto& detail = *next->grid;
    const int n = int(detail.centre.size()), coarseCount = ctx.grid->cells;
    next->years = routing ? ctx.time : previous->years;
    next->active.resize(coarseCount);
    next->relief.resize(n);
    auto& ws = landform::landformWorkspace();
    landform::buildRegionalColumns(colCtx, detail, routing, workers, ws.regional);
    const auto& regional = ws.regional;
    const auto parallel = [&](int count, int grain, const auto& work) {
        if (workers && count >= grain * 2) workers->parallelFor(count, work, grain);
        else work(0, count);
    };
    profile::StepProfile* prof = profile::activeProfile();
    // Coarse backtrace rejects untouched regions; fine departures sample only reachable anomalies.
    auto& departure = ws.departure; auto& sourceHint = ws.sourceHint; auto& trace = ws.trace; auto& affected = ws.affected;
    if (moving) {
        departure.resize(size_t(coarseCount)); sourceHint.resize(size_t(coarseCount));
        trace.resize(size_t(coarseCount)); affected.resize(size_t(coarseCount));
    } else affected.assign(size_t(coarseCount), 0);
    if (moving) parallel(coarseCount, 256, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto p = upstreamPosition(ctx, i, stepYears / geometry::PlanetRadius);
            departure[size_t(i)] = p - ctx.grid->centre[size_t(i)];
            const int source = grid::locateCellUnit(*ctx.grid, p, i);
            sourceHint[size_t(i)] = source;
            uint8_t hit = previous->active[size_t(source)];
            if (!hit) for (int nb : ctx.grid->neighbors[size_t(source)])
                if (nb >= 0 && previous->active[size_t(nb)]) { hit = 1; break; }
            trace[size_t(i)] = hit;
        }
    });
    if (moving) parallel(coarseCount, 512, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            uint8_t hit = trace[size_t(i)];
            if (!hit) for (int nb : ctx.grid->neighbors[size_t(i)])
                if (nb >= 0 && trace[size_t(nb)]) { hit = 1; break; }
            affected[size_t(i)] = hit;
        }
    });

    const auto prepareVertex = [&](int i, int32_t& hint, int32_t& lastCoarseFace) {
        const int owner = detail.anchors[size_t(i)].owner;
        const auto anchor = grid::detailAnchorAt(detail, i);
        const auto column = landform::readColumn(colCtx, detail, regional, i, anchor);
        if (!previous || !column.solid || (!column.stableBasin && !column.coastalMarine)) return column;
        if (moving && affected[size_t(owner)]) {
            const geometry::Vec3 depart = normalized(detail.centre[size_t(i)] + interpolateVector(departure, anchor));
            int32_t coarseFace = -1;
            const grid::TriangleSample sample = grid::locateTriangleUnit(*ctx.grid, depart, hint, &coarseFace, lastCoarseFace);
            hint = sample.v[0];
            lastCoarseFace = coarseFace;
            next->relief[size_t(i)] = landform::sampleLandformLayers(*previous, sample, coarseFace);
        } else if (!moving) {
            next->relief[size_t(i)] = previous->relief[size_t(i)];
        }
        auto& h = next->relief[size_t(i)];
        std::array<double, 4> limited{h[0], h[1], h[2], h[3]};
        if (column.coastalMarine) {
            const double guard = detail.layerGuard * landform::LayerFloatGuard;
            for (size_t layer = 0; layer < 4; ++layer)
                limited[layer] = std::max(limited[layer], -double(column.base[layer]) * guard);
        } else {
            landform::limitVertexRelief(detail, column, limited);
        }
        for (size_t layer = 0; layer < h.size(); ++layer) h[layer] = float(limited[layer]);
        return column;
    };
    std::shared_ptr<channels::Channels> channels;
    const auto previousCuts = previous ? previous->channels.get() : nullptr;
    if (previous && previous->channels) next->channels = previous->channels;
    if (routing) {
        ws.columns.resize(size_t(n));
        ws.pureOceanSkipped.assign(size_t(coarseCount), 0);
        auto& columns = ws.columns;
        const landform::LandformColumn deepOceanCol{
            {}, float(ctx.ocean.seaLevel) - 1.0f, 0.0f, float(ctx.ocean.seaLevel), -1.0f, true, false, true, true};
        {
            profile::ScopedTimer t(prof ? &prof->landformAdvectUs : nullptr);
            profile::ScopedStageTrace st("landform.advect", "landform.advance", -1, profile::StagePayloadKind::Landform, previous.get(), next.get());
            parallel(coarseCount, 128, [&](int begin, int end) {
                for (int owner = begin; owner < end; ++owner) {
                    const auto& ex = ctx.hydrology.landformExchange[size_t(owner)];
                    const bool noEx = ex.removedM3 == std::array<double, 4>{} && ex.depositedM3 == std::array<double, 2>{};
                    const bool noPrev = !previous || (moving ? !affected[size_t(owner)] : !previous->active[size_t(owner)]);
                    if (regional[size_t(owner)].deepOceanOwner && noEx && noPrev) {
                        ws.pureOceanSkipped[size_t(owner)] = 1;
                        for (int vertex : landform::ownedVertices(detail, owner)) columns[size_t(vertex)] = deepOceanCol;
                        continue;
                    }
                    int32_t hint = moving ? sourceHint[size_t(owner)] : owner, lastCoarseFace = -1;
                    for (int vertex : landform::ownedVertices(detail, owner))
                        columns[size_t(vertex)] = prepareVertex(vertex, hint, lastCoarseFace);
                }
            });
        }
        landform::LandformDrainage drainage;
        std::vector<landform::LandformFlow> flow;
        {
            profile::ScopedTimer t(prof ? &prof->landformRouteUs : nullptr);
            profile::ScopedStageTrace st("landform.routeRunoff", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get());
            flow = landform::routeLandformRunoff(detail, columns, next->relief, workers, &drainage);
        }
        { profile::ScopedStageTrace st("landform.evolveChannels", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get()); channels = channels::evolveChannels(chCtx, *next, previousCuts, ctx.hydrology.landformExchange, &drainage, stepYears, workers); next->channels = (channels && !channels->cuts.empty()) ? channels : nullptr; }
        auto cutBulk = channels ? channels::channelCutBulkByOwner(*ctx.grid, *channels) : std::vector<std::array<double, 4>>{};
        {
            profile::ScopedStageTrace st("landform.placeExchange", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get());
            parallel(coarseCount, 128, [&](int begin, int end) {
                for (int i = begin; i < end; ++i) {
                    const auto targetCut = cutBulk.empty() ? std::array<double, 4>{} : cutBulk[size_t(i)];
                    if (ws.pureOceanSkipped[size_t(i)]) {
                        if (targetCut == std::array<double, 4>{}) continue;
                        for (int v : landform::ownedVertices(detail, i))
                            columns[size_t(v)] = landform::readColumn(colCtx, detail, regional, v, grid::detailAnchorAt(detail, v));
                    }
                    detail::placeRegionalExchange(detail, columns, flow, ctx.hydrology.landformExchange[size_t(i)], *next, i, ctx.ocean.seaLevel, targetCut, ctx.ocean.oceanWet);
                }
            });
        }
        std::fill(ctx.hydrology.landformExchange.begin(), ctx.hydrology.landformExchange.end(), tectonics::SurfaceExchange{});
        if (channels) { profile::ScopedStageTrace st("landform.reconcile", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get()); detail::limitAndReconcileChannels(ctx, chCtx, detail, columns, {}, *next, *channels, cutBulk); }
    } else {
        profile::ScopedTimer t(prof ? &prof->landformAdvectUs : nullptr);
        ws.columns.resize(size_t(n));
        auto& columns = ws.columns;
        auto& affectedOwners = ws.affectedOwners;
        affectedOwners.clear();
        for (int i = 0; i < coarseCount; ++i) if (affected[size_t(i)]) affectedOwners.push_back(i);
        {
            profile::ScopedStageTrace st("landform.advect", "landform.advance", -1, profile::StagePayloadKind::Landform, previous.get(), next.get());
            parallel(int(affectedOwners.size()), 32, [&](int begin, int end) {
                for (int idx = begin; idx < end; ++idx) {
                    const int owner = affectedOwners[size_t(idx)];
                    int32_t hint = sourceHint[size_t(owner)], lastCoarseFace = -1;
                    for (int v : landform::ownedVertices(detail, owner)) columns[size_t(v)] = prepareVertex(v, hint, lastCoarseFace);
                }
            });
        }
        { profile::ScopedStageTrace st("landform.evolveChannels", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get()); channels = channels::evolveChannels(chCtx, *next, previousCuts, {}, nullptr, stepYears, workers); next->channels = (channels && !channels->cuts.empty()) ? channels : nullptr; }
        auto cutBulk = channels ? channels::channelCutBulkByOwner(*ctx.grid, *channels) : std::vector<std::array<double, 4>>{};
        {
            profile::ScopedStageTrace st("landform.placeExchange", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get());
            for (int i = 0; i < coarseCount; ++i) {
                if (!affected[size_t(i)] && !cutBulk.empty() && cutBulk[size_t(i)] != std::array<double, 4>{}) {
                    affectedOwners.push_back(i);
                    int32_t hint = sourceHint[size_t(i)], lastCoarseFace = -1;
                    for (int v : landform::ownedVertices(detail, i)) columns[size_t(v)] = prepareVertex(v, hint, lastCoarseFace);
                }
            }
            parallel(int(affectedOwners.size()), 32, [&](int begin, int end) {
                for (int idx = begin; idx < end; ++idx) {
                    const int owner = affectedOwners[size_t(idx)];
                    const auto targetCut = cutBulk.empty() ? std::array<double, 4>{} : cutBulk[size_t(owner)];
                    detail::placeRegionalExchange(detail, columns, {}, {}, *next, owner, ctx.ocean.seaLevel, targetCut, ctx.ocean.oceanWet);
                }
            });
        }
        if (channels) { profile::ScopedStageTrace st("landform.reconcile", "landform.advance", -1, profile::StagePayloadKind::Landform, next.get()); detail::limitAndReconcileChannels(ctx, chCtx, detail, columns, affectedOwners, *next, *channels, cutBulk); }
    }
    if (channels && !channels->cuts.empty()) next->channels = std::move(channels);
    else next->channels.reset();
    ctx.landform = std::move(next);
}

} // namespace derivean::geomorphology
