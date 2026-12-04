#include "geomorphology/fn/LandformInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/fn/DetailGrid.hpp"

#include <algorithm>
#include <array>

namespace derivean::geomorphology::detail {
namespace {

double withdrawWeight(const landform::LandformColumn& column, const landform::LandformFlow& flow, size_t layer) {
    if (column.base[layer] <= 0.0f) return 0.0;
    return layer < 2 ? flow.rockCut : flow.coverCut;
}

} // namespace

void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const landform::LandformColumn> columns,
                           std::span<const landform::LandformFlow> flow, const tectonics::SurfaceExchange& exchange,
                           landform::Landform& output, int owner) {
    const auto vertices = landform::ownedVertices(detail, owner);
    const auto columnAt = [&](size_t i) -> const landform::LandformColumn& {
        return columns[flow.empty() ? i : size_t(vertices[i])];
    };
    std::array<double, 4> withdrawal{};
    double area = 0.0;
    double depositArea = 0.0;
    for (size_t i = 0; i < vertices.size(); ++i) {
        const auto& column = columnAt(i);
        if (!column.stableBasin || !column.solid) continue;
        const int vertex = vertices[i];
        const double a = detail.area[vertex];
        area += a;
        if (flow.empty()) continue;
        for (size_t layer = 0; layer < withdrawal.size(); ++layer)
            withdrawal[layer] += a * withdrawWeight(column, flow[vertex], layer);
        depositArea += a * flow[vertex].deposit;
    }
    if (area <= 0.0) return;

    std::array<double, 4> surplus{}, deficit{};
    for (size_t i = 0; i < vertices.size(); ++i) {
        const int vertex = vertices[i];
        const auto& column = columnAt(i);
        if (!column.stableBasin || !column.solid) continue;
        auto& h = output.relief[vertex];
        const auto flux = flow.empty() ? landform::LandformFlow{} : flow[vertex];
        std::array<double, 4> change{h[0], h[1], h[2], h[3]};
        for (size_t layer = 0; layer < change.size(); ++layer) {
            // The regional bed already includes the full exchange. Subtract
            // its uniform share and apply its spatial allocation in the reach.
            if (withdrawal[layer] > 0.0)
                change[layer] += exchange.removedM3[layer] * landform::BulkScale[layer]
                    * (1.0 / area - withdrawWeight(column, flux, layer) / withdrawal[layer]);
            if (layer >= 2 && depositArea > 0.0)
                change[layer] += exchange.depositedM3[layer - 2] * landform::BulkScale[layer]
                    * (flux.deposit / depositArea - 1.0 / area);
        }
        // Keep the existing basin partition. For a common head, a
        // zero-mean correction conserves its volume without a second lake solve.
        landform::limitVertexRelief(detail, column, change);
        for (size_t layer = 0; layer < h.size(); ++layer) {
            h[layer] = float(change[layer]);
            const double volume = double(h[layer]) * detail.area[vertex];
            surplus[layer] += std::max(0.0, volume);
            deficit[layer] += std::max(0.0, -volume);
        }
    }

    // Limiting a local cut can leave a net surplus. Project its excess out
    // of the same layer and owner. The new state only redistributes rock
    // that the coarse ledger has already accounted for.
    std::array<double, 4> shrinkPositive{}, shrinkNegative{};
    for (size_t layer = 0; layer < surplus.size(); ++layer) {
        shrinkPositive[layer] = surplus[layer] > 0.0 ? std::min(1.0, deficit[layer] / surplus[layer]) : 0.0;
        shrinkNegative[layer] = deficit[layer] > 0.0 ? std::min(1.0, surplus[layer] / deficit[layer]) : 0.0;
    }
    bool nonzero = false;
    for (int vertex : vertices) {
        auto& h = output.relief[vertex];
        for (size_t layer = 0; layer < h.size(); ++layer) {
            h[layer] *= float(h[layer] > 0.0f ? shrinkPositive[layer] : shrinkNegative[layer]);
            nonzero |= h[layer] != 0.0f;
        }
    }
    output.active[owner] = nonzero;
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
    ws.dirtyOwner.assign(size_t(owners), 0);
    auto& dirtyOwner = ws.dirtyOwner;
    const auto checkLimits = [&](int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            if (!previous->active[size_t(owner)]) continue;
            for (int k = detail.ownerOffsets[size_t(owner)]; k < detail.ownerOffsets[size_t(owner) + 1]; ++k) {
                const int vertex = detail.ownedVertices[size_t(k)];
                const auto& h = previous->relief[size_t(vertex)];
                if (h == landform::LandformLayers{}) continue;
                const auto anchor = grid::detailAnchorAt(detail, vertex);
                const auto column = landform::readColumn(colCtx, detail, regional, vertex, anchor);
                if (!column.solid || !column.stableBasin) {
                    dirtyOwner[size_t(owner)] = 1;
                    break;
                }
                std::array<double, 4> clamped{h[0], h[1], h[2], h[3]};
                landform::limitVertexRelief(detail, column, clamped);
                bool changed = false;
                for (size_t layer = 0; layer < h.size(); ++layer)
                    changed |= float(clamped[layer]) != h[layer];
                if (changed) {
                    dirtyOwner[size_t(owner)] = 1;
                    break;
                }
            }
        }
    };
    if (workers && owners >= 1024) workers->parallelFor(owners, checkLimits, 256);
    else checkLimits(0, owners);
    if (std::all_of(dirtyOwner.begin(), dirtyOwner.end(), [](uint8_t d) { return d == 0; })) return;

    // Clamp only offending vertices locally, then project any residual layer excess
    // onto the opposite sign within the same owner to preserve per-L5-cell conservation
    // without uniformly flattening adjacent interfluves.
    const auto applyReconcile = [&](landform::Landform& target, int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            if (!dirtyOwner[size_t(owner)]) continue;
            const auto vertices = landform::ownedVertices(detail, owner);
            std::array<bool, 4> layerChanged{};
            for (int vertex : vertices) {
                auto& h = target.relief[size_t(vertex)];
                if (h == landform::LandformLayers{}) continue;
                const auto anchor = grid::detailAnchorAt(detail, vertex);
                const auto column = landform::readColumn(colCtx, detail, regional, vertex, anchor);
                if (!column.solid || !column.stableBasin) {
                    for (size_t layer = 0; layer < h.size(); ++layer) {
                        if (h[layer] != 0.0f) {
                            h[layer] = 0.0f;
                            layerChanged[layer] = true;
                        }
                    }
                    continue;
                }
                std::array<double, 4> clamped{h[0], h[1], h[2], h[3]};
                landform::limitVertexRelief(detail, column, clamped);
                for (size_t layer = 0; layer < h.size(); ++layer) {
                    const float nextVal = float(clamped[layer]);
                    if (nextVal != h[layer]) {
                        h[layer] = nextVal;
                        layerChanged[layer] = true;
                    }
                }
            }
            std::array<double, 4> surplus{}, deficit{};
            for (int vertex : vertices) {
                const auto& h = target.relief[size_t(vertex)];
                const double a = detail.area[size_t(vertex)];
                for (size_t layer = 0; layer < h.size(); ++layer) {
                    if (!layerChanged[layer]) continue;
                    const double volume = double(h[layer]) * a;
                    surplus[layer] += std::max(0.0, volume);
                    deficit[layer] += std::max(0.0, -volume);
                }
            }
            std::array<double, 4> shrinkPositive{1.0, 1.0, 1.0, 1.0};
            std::array<double, 4> shrinkNegative{1.0, 1.0, 1.0, 1.0};
            for (size_t layer = 0; layer < surplus.size(); ++layer) {
                if (!layerChanged[layer]) continue;
                shrinkPositive[layer] = surplus[layer] > 0.0 ? std::min(1.0, deficit[layer] / surplus[layer]) : 0.0;
                shrinkNegative[layer] = deficit[layer] > 0.0 ? std::min(1.0, surplus[layer] / deficit[layer]) : 0.0;
            }
            bool nonzero = false;
            for (int vertex : vertices) {
                auto& h = target.relief[size_t(vertex)];
                for (size_t layer = 0; layer < h.size(); ++layer) {
                    if (layerChanged[layer])
                        h[layer] *= float(h[layer] > 0.0f ? shrinkPositive[layer] : shrinkNegative[layer]);
                    nonzero |= h[layer] != 0.0f;
                }
            }
            target.active[size_t(owner)] = nonzero;
        }
    };
    // Retain copy-on-write snapshot semantics (never mutate shared_ptr<const Landform>
    // via relaxed use_count()) while parallelizing the per-owner reconciliation sweep.
    auto next = std::make_shared<landform::Landform>(*previous);
    if (workers && owners >= 1024) workers->parallelFor(owners, [&](int b, int e) { applyReconcile(*next, b, e); }, 256);
    else applyReconcile(*next, 0, owners);
    ctx.landform = std::move(next);
}

} // namespace derivean::geomorphology::detail
