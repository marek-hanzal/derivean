#include "geomorphology/fn/LandformInternal.hpp"

#include "grid/fn/DetailGrid.hpp"
#include "landform/fn/LandformCoastline.hpp"

#include <algorithm>
#include <array>

namespace derivean::geomorphology::detail {
namespace {

double withdrawWeight(const landform::LandformColumn& column, const landform::LandformFlow& flow, size_t layer) {
    if (column.base[layer] <= 0.0f) return 0.0;
    return layer < 2 ? flow.rockCut : flow.coverCut;
}

} // namespace

void projectInteriorTarget(const grid::DetailGrid& detail, std::span<const int32_t> vertices,
                           std::span<const landform::LandformColumn> columns, bool globalCols,
                           const std::array<double, 4>& targetCutBulk, landform::Landform& output, int owner,
                           std::array<bool, 4> activeLayers) {
    std::array<double, 4> surplus{}, deficit{}, dryLayerArea{};
    for (size_t i = 0; i < vertices.size(); ++i) {
        const int v = vertices[i];
        const auto& col = columns[globalCols ? size_t(v) : i];
        if (!col.stableBasin || !col.solid) continue;
        const double a = detail.area[size_t(v)];
        const auto& h = output.relief[size_t(v)];
        for (size_t l = 0; l < 4; ++l) {
            if (!activeLayers[l]) continue;
            if (!col.submerged && col.base[l] > 0.0f) dryLayerArea[l] += a;
            const double vol = double(h[l]) * a;
            surplus[l] += std::max(0.0, vol);
            deficit[l] += std::max(0.0, -vol);
        }
    }
    std::array<double, 4> shrinkPos{1.0, 1.0, 1.0, 1.0}, shrinkNeg{1.0, 1.0, 1.0, 1.0}, extraDryShift{};
    for (size_t l = 0; l < 4; ++l) {
        if (!activeLayers[l]) continue;
        const double t = std::max(0.0, targetCutBulk[l]);
        const double net = surplus[l] - deficit[l];
        if (net > t) {
            shrinkPos[l] = surplus[l] > 0.0 ? std::clamp((t + deficit[l]) / surplus[l], 0.0, 1.0) : 0.0;
        } else if (net < t) {
            if (surplus[l] >= t) {
                shrinkNeg[l] = deficit[l] > 0.0 ? std::clamp((surplus[l] - t) / deficit[l], 0.0, 1.0) : 0.0;
            } else {
                shrinkNeg[l] = 0.0;
                if (dryLayerArea[l] > 0.0) extraDryShift[l] = (t - surplus[l]) / dryLayerArea[l];
            }
        }
    }
    bool nonzero = false;
    for (size_t i = 0; i < vertices.size(); ++i) {
        const int v = vertices[i];
        const auto& col = columns[globalCols ? size_t(v) : i];
        auto& h = output.relief[size_t(v)];
        for (size_t l = 0; l < 4; ++l) {
            if (activeLayers[l]) {
                double val = double(h[l]) * (h[l] > 0.0f ? shrinkPos[l] : shrinkNeg[l]);
                if (col.stableBasin && col.solid && !col.submerged && col.base[l] > 0.0f) val += extraDryShift[l];
                h[l] = float(val);
            }
            nonzero |= h[l] != 0.0f;
        }
    }
    output.active[size_t(owner)] = nonzero;
}

void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const landform::LandformColumn> columns,
                           std::span<const landform::LandformFlow> flow, const tectonics::SurfaceExchange& exchange,
                           landform::Landform& output, int owner,
                           double seaLevel, const std::array<double, 4>& targetCutBulk,
                           std::span<const uint8_t> coarseOceanWet) {
    const auto vertices = landform::ownedVertices(detail, owner);
    const bool globalCols = columns.size() == detail.centre.size();
    const auto columnAt = [&](size_t i) -> const landform::LandformColumn& {
        return columns[globalCols ? size_t(vertices[i]) : i];
    };
    bool hasCoastal = false;
    for (size_t i = 0; i < vertices.size(); ++i)
        hasCoastal |= columnAt(i).coastalMarine;
    const auto eligible = [&](const landform::LandformColumn& col) {
        return col.solid && (col.stableBasin || (hasCoastal && col.coastalMarine));
    };

    std::array<double, 4> withdrawal{}, prevNet{};
    double area = 0.0, depositArea = 0.0;
    for (size_t i = 0; i < vertices.size(); ++i) {
        const auto& column = columnAt(i);
        if (!eligible(column)) continue;
        const int vertex = vertices[i];
        const double a = detail.area[size_t(vertex)];
        area += a;
        for (size_t l = 0; l < 4; ++l) prevNet[l] += double(output.relief[size_t(vertex)][l]) * a;
        if (flow.empty()) continue;
        for (size_t layer = 0; layer < 4; ++layer)
            withdrawal[layer] += a * withdrawWeight(column, flow[size_t(vertex)], layer);
        depositArea += a * flow[size_t(vertex)].deposit;
    }
    if (area <= 0.0) return;

    const double guard = detail.layerGuard * landform::LayerFloatGuard;
    for (size_t i = 0; i < vertices.size(); ++i) {
        const int vertex = vertices[i];
        const auto& column = columnAt(i);
        if (!eligible(column)) continue;
        auto& h = output.relief[size_t(vertex)];
        const auto flux = flow.empty() ? landform::LandformFlow{} : flow[size_t(vertex)];
        std::array<double, 4> change{h[0], h[1], h[2], h[3]};
        for (size_t layer = 0; layer < 4; ++layer) {
            if (withdrawal[layer] > 0.0)
                change[layer] += exchange.removedM3[layer] * landform::BulkScale[layer]
                    * (1.0 / area - withdrawWeight(column, flux, layer) / withdrawal[layer]);
            if (layer >= 2 && depositArea > 0.0)
                change[layer] += exchange.depositedM3[layer - 2] * landform::BulkScale[layer]
                    * (flux.deposit / depositArea - 1.0 / area);
            // Offset interfluve relief by active analytical channel cuts so coarse + relief + channelCut
            // conserves exact regional rock mass (zero double-counting).
            if (targetCutBulk[layer] > 0.0 || prevNet[layer] != 0.0)
                change[layer] += (targetCutBulk[layer] - prevNet[layer]) / area;
        }
        if (hasCoastal) {
            for (size_t l = 0; l < 4; ++l) change[l] = std::max(change[l], -double(column.base[l]) * guard);
        } else {
            landform::limitVertexRelief(detail, column, change);
        }
        for (size_t layer = 0; layer < 4; ++layer) h[layer] = float(change[layer]);
    }

    if (hasCoastal && seaLevel != ocean::DryWaterLevel) {
        landform::projectCoastalVolumetricEquilibrium(detail, owner, seaLevel, columns, output.relief, targetCutBulk, coarseOceanWet);
        bool nonzero = false;
        for (int v : vertices)
            for (float val : output.relief[size_t(v)]) nonzero |= val != 0.0f;
        output.active[size_t(owner)] = nonzero;
        return;
    }
    projectInteriorTarget(detail, vertices, columns, globalCols, targetCutBulk, output, owner);
}

} // namespace derivean::geomorphology::detail
