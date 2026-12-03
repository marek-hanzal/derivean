// Landform evolution shares one layer balance and capacity constraint across
// advection, fluvial redistribution and changes in the regional bed (568 lines).
#include "sphere/fn/SphereLandform.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereChannelEvolution.hpp"
#include "sphere/fn/SphereChannelMesh.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "sphere/fn/SphereLandformFlow.hpp"
#include "ocean/fn/Marine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "sphere/type/SphereChannels.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::sim {
namespace {

constexpr std::array<double, 4> BulkScale{1.0, 1.0, petrology::FelsicDensity / petrology::SedimentDensity, petrology::BasaltDensity / petrology::SedimentDensity};
// Float storage guard matching LayerSampleGuard in SphereChannelEvolution.cpp so
// summing four rounded float layers stays strictly within grid.layerGuard * margin.
constexpr double LayerFloatGuard = 1.0 - 8.0 * std::numeric_limits<float>::epsilon();

struct RegionalColumn {
    LandformLayers base{};
    double head{ocean::DryWaterLevel};
    double runoff{};
    float solid{};
    bool stable{};
};

struct LandformWorkspace {
    std::vector<RegionalColumn> regional;
    std::vector<geometry::Vec3> departure;
    std::vector<int32_t> sourceHint;
    std::vector<uint8_t> trace;
    std::vector<uint8_t> affected;
    std::vector<int32_t> affectedOwners;
    std::vector<LandformColumn> columns;
    std::vector<uint8_t> dirtyOwner;
};

LandformWorkspace& landformWorkspace() {
    static thread_local LandformWorkspace ws;
    return ws;
}

void buildRegionalColumns(const planet::Planet& planet, const grid::DetailGrid& detail,
                          bool routing, core::Workers* workers, std::vector<RegionalColumn>& columns) {
    const auto& grid = *planet.grid;
    columns.resize(size_t(grid.cells));
    const auto build = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double inverseArea = 1.0 / grid.area[i];
            auto& column = columns[i];
            column.base = {
                float(planet.crust.felsic[i] * inverseArea), float(planet.crust.basalt[i] * inverseArea),
                float(planet.crust.sediment[i] * inverseArea * BulkScale[2]),
                float(planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[i] * inverseArea * BulkScale[3]),
            };
            const double fresh = planet.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : planet.hydrology.freshwaterLevel[i];
            column.head = std::max(ocean::marineLevelAt(planet, i), fresh > planet.topography.elevation[i] ? fresh : ocean::DryWaterLevel);
            column.solid = planet.crust.magmaShare[i] < 0.35f ? 1.0f : 0.0f;
            column.stable = column.solid > 0.0f && (column.head != ocean::DryWaterLevel
                || planet.ocean.seaLevel == ocean::DryWaterLevel || planet.topography.elevation[i] > planet.ocean.seaLevel);
            column.runoff = 0.0;
            if (!routing) continue;
            const float kelvin = planet.climate.temperature[i];
            if (column.head > planet.topography.elevation[i] || kelvin <= 273.15f || planet.ocean.surfaceWater <= 0.0) continue;
            column.runoff = hydrology::runoffOf(planet.climate.precipitation[i], kelvin - 273.15f) * detail.runoffAreaScale[i];
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, build, 256);
    else build(0, grid.cells);
}

LandformColumn readColumn(const planet::Planet& planet, const grid::DetailGrid& detail,
                          std::span<const RegionalColumn> regional, int vertex, const grid::TriangleSample& anchor) {
    const auto& owner = regional[detail.anchors[vertex].owner];
    LandformColumn column;
    column.ground = float(grid::sampleField(planet.topography.elevation, anchor));
    column.stableBasin = true;
    const auto checkSupport = [&](int index) {
        const auto& source = regional[index];
        column.stableBasin &= source.stable && owner.head == source.head;
    };
    const size_t dominant = size_t(std::max_element(anchor.w.begin(), anchor.w.end()) - anchor.w.begin());
    double head = regional[anchor.v[dominant]].head;
    double solid = 0.0;
    double wetWeight = 0.0;
    for (size_t k = 0; k < anchor.v.size(); ++k) {
        const auto& source = regional[anchor.v[k]];
        checkSupport(anchor.v[k]);
        const double weight = anchor.w[k];
        if (weight <= 0.0) continue;
        if (head != ocean::DryWaterLevel && source.head == head) wetWeight += weight;
        solid += weight * source.solid;
        for (size_t layer = 0; layer < column.base.size(); ++layer)
            column.base[layer] += float(weight * source.base[layer]);
    }
    // Every triangle that samples an offset stays in the same basin.
    // An edge vertex contributes on both sides of its coarse triangle.
    if (vertex < detail.coarse->cells) {
        for (int neighbor : detail.coarse->neighbors[vertex])
            if (neighbor >= 0) checkSupport(neighbor);
    } else if (detail.acrossSeam[vertex] >= 0) {
        checkSupport(detail.acrossSeam[vertex]);
    }
    if (wetWeight <= 0.5) {
        head = ocean::DryWaterLevel;
        if (!planet.ocean.oceanMask.empty() && grid::sampleField(planet.ocean.oceanMask, anchor) > ocean::OceanMaskCutoff)
            head = planet.ocean.seaLevel;
    }
    column.solid = solid >= 0.99;
    column.head = head == ocean::DryWaterLevel ? -std::numeric_limits<float>::infinity() : float(head);
    column.dryOrWetMargin = head == ocean::DryWaterLevel
        ? std::numeric_limits<float>::infinity() : column.ground - float(head);
    column.submerged = column.dryOrWetMargin < 0.0f;
    if (!column.submerged && column.solid)
        column.runoff = float(owner.runoff * detail.area[vertex]);
    if (column.submerged != (owner.head != ocean::DryWaterLevel)) column.stableBasin = false;
    return column;
}

void limitVertexRelief(const grid::DetailGrid& grid, const LandformColumn& column, std::array<double, 4>& h) {
    // The normalized chord weights used by the coarse and fine triangles
    // have slightly different denominators. Reserve grid.layerGuard on each
    // layer thickness and on the total standing-water head margin so positivity
    // and basin membership extend from fine vertices to every interior sample,
    // without an artificial 0.24 per-layer cap blocking deep gorge incision.
    const double guard = grid.layerGuard * LayerFloatGuard;
    for (size_t layer = 0; layer < h.size(); ++layer) {
        const double minOffset = -double(column.base[layer]) * guard;
        if (h[layer] < minOffset) h[layer] = minOffset;
    }
    if (!std::isfinite(column.dryOrWetMargin)) return;
    const double margin = guard * std::abs(double(column.dryOrWetMargin));
    // Bound the signed side alone (downward cuts on dry land, upward deposition
    // underwater) so any subsequent conservative shrink factor in [0, 1] keeps
    // the total elevation strictly inside the basin partition.
    if (!column.submerged) {
        double negSum = 0.0;
        for (double v : h)
            if (v < 0.0) negSum -= v;
        if (negSum > margin) {
            const double scale = negSum > 0.0 ? margin / negSum : 0.0;
            for (double& v : h)
                if (v < 0.0) v *= scale;
        }
    } else {
        double posSum = 0.0;
        for (double v : h)
            if (v > 0.0) posSum += v;
        if (posSum > margin) {
            const double scale = posSum > 0.0 ? margin / posSum : 0.0;
            for (double& v : h)
                if (v > 0.0) v *= scale;
        }
    }
}

geometry::Vec3 interpolateVector(std::span<const geometry::Vec3> field, const grid::TriangleSample& point) {
    return field[point.v[0]] * point.w[0] + field[point.v[1]] * point.w[1] + field[point.v[2]] * point.w[2];
}

geometry::Vec3 upstreamPosition(const planet::Planet& planet, int cell, double yearsPerRadius) {
    const auto& grid = *planet.grid;
    const geometry::Vec3 u = grid.centre[cell];
    const geometry::Vec3 first = planet.lid.velocity[cell];
    const geometry::Vec3 midpoint = normalized(u - (first - u * dot(u, first)) * (0.5 * yearsPerRadius));
    const geometry::Vec3 midVelocity = interpolateVector(planet.lid.velocity, grid::locateTriangleUnit(grid, midpoint, cell));
    const geometry::Vec3 tangent = midVelocity - midpoint * dot(midpoint, midVelocity);
    const geometry::Vec3 transported = tangent - (midpoint + u) * (dot(tangent, u) / (1.0 + dot(midpoint, u)));
    return normalized(u - transported * yearsPerRadius);
}

double withdrawWeight(const LandformColumn& column, const LandformFlow& flow, size_t layer) {
    if (column.base[layer] <= 0.0f) return 0.0;
    return layer < 2 ? flow.rockCut : flow.coverCut;
}

std::span<const int32_t> ownedVertices(const grid::DetailGrid& detail, int owner) {
    return std::span(detail.ownedVertices).subspan(
        size_t(detail.ownerOffsets[owner]), size_t(detail.ownerOffsets[owner + 1] - detail.ownerOffsets[owner]));
}

void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const LandformColumn> columns,
                           std::span<const LandformFlow> flow, const hydrology::RiverExchange& exchange,
                           SphereLandform& output, int owner) {
    const auto vertices = ownedVertices(detail, owner);
    const auto columnAt = [&](size_t i) -> const LandformColumn& {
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
        const auto flux = flow.empty() ? LandformFlow{} : flow[vertex];
        std::array<double, 4> change{h[0], h[1], h[2], h[3]};
        for (size_t layer = 0; layer < change.size(); ++layer) {
            // The regional bed already includes the full exchange. Subtract
            // its uniform share and apply its spatial allocation in the reach.
            if (withdrawal[layer] > 0.0)
                change[layer] += exchange.removedM3[layer] * BulkScale[layer]
                    * (1.0 / area - withdrawWeight(column, flux, layer) / withdrawal[layer]);
            if (layer >= 2 && depositArea > 0.0)
                change[layer] += exchange.depositedM3[layer - 2] * BulkScale[layer]
                    * (flux.deposit / depositArea - 1.0 / area);
        }
        // Keep the existing basin partition. For a common head, a
        // zero-mean correction conserves its volume without a second lake solve.
        limitVertexRelief(detail, column, change);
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

void reconcileLandform(planet::Planet& planet, core::Workers* workers) {
    const auto& previous = planet.landform;
    if (!previous) return;
    const auto& detail = *previous->grid;
    const int owners = planet.grid->cells;
    auto& ws = landformWorkspace();
    buildRegionalColumns(planet, detail, false, workers, ws.regional);
    const auto& regional = ws.regional;
    ws.dirtyOwner.assign(size_t(owners), 0);
    auto& dirtyOwner = ws.dirtyOwner;
    const auto checkLimits = [&](int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            if (!previous->active[size_t(owner)]) continue;
            for (int k = detail.ownerOffsets[size_t(owner)]; k < detail.ownerOffsets[size_t(owner) + 1]; ++k) {
                const int vertex = detail.ownedVertices[size_t(k)];
                const auto& h = previous->relief[size_t(vertex)];
                if (h == LandformLayers{}) continue;
                const auto anchor = grid::detailAnchorAt(detail, vertex);
                const auto column = readColumn(planet, detail, regional, vertex, anchor);
                if (!column.solid || !column.stableBasin) {
                    dirtyOwner[size_t(owner)] = 1;
                    break;
                }
                std::array<double, 4> clamped{h[0], h[1], h[2], h[3]};
                limitVertexRelief(detail, column, clamped);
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
    const auto applyReconcile = [&](SphereLandform& target, int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            if (!dirtyOwner[size_t(owner)]) continue;
            const auto vertices = ownedVertices(detail, owner);
            std::array<bool, 4> layerChanged{};
            for (int vertex : vertices) {
                auto& h = target.relief[size_t(vertex)];
                if (h == LandformLayers{}) continue;
                const auto anchor = grid::detailAnchorAt(detail, vertex);
                const auto column = readColumn(planet, detail, regional, vertex, anchor);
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
                limitVertexRelief(detail, column, clamped);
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
    // Retain copy-on-write snapshot semantics (never mutate shared_ptr<const SphereLandform>
    // via relaxed use_count()) while parallelizing the per-owner reconciliation sweep.
    auto next = std::make_shared<SphereLandform>(*previous);
    if (workers && owners >= 1024) workers->parallelFor(owners, [&](int b, int e) { applyReconcile(*next, b, e); }, 256);
    else applyReconcile(*next, 0, owners);
    planet.landform = std::move(next);
}

} // namespace

std::vector<LandformColumn> readSphereRiverTerrain(const planet::Planet& planet, core::Workers* workers) {
    const auto& detail = *planet.landform->grid;
    auto& ws = landformWorkspace();
    buildRegionalColumns(planet, detail, true, workers, ws.regional);
    const auto& regional = ws.regional;
    std::vector<LandformColumn> columns(detail.centre.size());
    const auto read = [&](int begin, int end) {
        for (int i = begin; i < end; ++i)
            columns[size_t(i)] = readColumn(planet, detail, regional, i, grid::detailAnchorAt(detail, i));
    };
    const int count = int(columns.size());
    if (workers && count >= 4096) workers->parallelFor(count, read, 1024);
    else read(0, count);
    return columns;
}

void advanceSphereLandform(planet::Planet& planet, core::Workers* workers, double stepYears, bool runoffAvailable) {
    const auto& previous = planet.landform;
    // Align L7 drainage & relief updates directly with geological steps whenever
    // authoritative fluvial, coastal, or aeolian exchange is present (no multi-Myr lag).
    const bool routing = runoffAvailable &&
        std::any_of(planet.hydrology.landformExchange.begin(), planet.hydrology.landformExchange.end(),
            [](const hydrology::RiverExchange& cell) {
                return cell.removedM3 != std::array<double, 4>{} || cell.depositedM3 != std::array<double, 2>{};
            });
    const bool moving = previous && stepYears > 0.0
        && std::any_of(previous->active.begin(), previous->active.end(), [](uint8_t active) { return active != 0; })
        && std::any_of(planet.lid.velocity.begin(), planet.lid.velocity.end(), [](geometry::Vec3 v) { return dot(v, v) > 0.0; });
    if (!routing && !moving) {
        reconcileLandform(planet, workers);
        if (planet.landform && planet.landform->channels) {
            const auto& prevCuts = planet.landform->channels->cuts;
            std::shared_ptr<SphereChannels> channels;
            if (stepYears > 0.0) {
                channels = evolveSphereChannels(planet, *planet.landform, planet.landform->channels.get(), {}, nullptr, stepYears);
                const bool changed = !channels || channels->cuts != prevCuts;
                if (!changed) return;
                if (channels && !channels->cuts.empty()) indexSphereChannels(*planet.grid, *channels);
            } else {
                channels = std::make_shared<SphereChannels>(*planet.landform->channels);
                limitSphereChannels(planet, *planet.landform, *channels);
                if (channels->cuts == prevCuts) return;
            }
            auto next = std::make_shared<SphereLandform>(*planet.landform);
            next->channels = channels && !channels->cuts.empty() ? std::move(channels) : nullptr;
            planet.landform = std::move(next);
        }
        return;
    }

    auto next = std::make_shared<SphereLandform>();
    next->grid = previous ? previous->grid : grid::makeDetailGrid(planet.grid);
    const auto& detail = *next->grid;
    const int n = int(detail.centre.size());
    const int coarseCount = planet.grid->cells;
    next->years = routing ? planet.time : previous->years;
    next->active.resize(coarseCount);
    next->relief.resize(n);
    auto& ws = landformWorkspace();
    buildRegionalColumns(planet, detail, routing, workers, ws.regional);
    const auto& regional = ws.regional;
    const auto parallel = [&](int count, int grain, const auto& work) {
        if (workers && count >= grain * 2) workers->parallelFor(count, work, grain);
        else work(0, count);
    };
    profile::StepProfile* prof = profile::activeProfile();
    // The coarse backtrace rejects untouched regions. Fine departures are
    // sampled only where a transported anomaly could reach the parent.
    auto& departure = ws.departure;
    auto& sourceHint = ws.sourceHint;
    auto& trace = ws.trace;
    auto& affected = ws.affected;
    if (moving) {
        departure.resize(size_t(coarseCount));
        sourceHint.resize(size_t(coarseCount));
        trace.resize(size_t(coarseCount));
        affected.resize(size_t(coarseCount));
    } else {
        affected.assign(size_t(coarseCount), 0);
    }
    if (moving) parallel(coarseCount, 256, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto p = upstreamPosition(planet, i, stepYears / geometry::PlanetRadius);
            departure[size_t(i)] = p - planet.grid->centre[size_t(i)];
            const int source = grid::locateCellUnit(*planet.grid, p, i);
            sourceHint[size_t(i)] = source;
            uint8_t hit = previous->active[size_t(source)];
            if (!hit) {
                for (int neighbor : planet.grid->neighbors[size_t(source)]) {
                    if (neighbor >= 0 && previous->active[size_t(neighbor)]) {
                        hit = 1;
                        break;
                    }
                }
            }
            trace[size_t(i)] = hit;
        }
    });
    if (moving) parallel(coarseCount, 512, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            uint8_t hit = trace[size_t(i)];
            if (!hit) {
                for (int neighbor : planet.grid->neighbors[size_t(i)]) {
                    if (neighbor >= 0 && trace[size_t(neighbor)]) {
                        hit = 1;
                        break;
                    }
                }
            }
            affected[size_t(i)] = hit;
        }
    });

    const auto prepareVertex = [&](int i, int32_t& hint, int32_t& lastCoarseFace) {
        const int owner = detail.anchors[size_t(i)].owner;
        const auto anchor = grid::detailAnchorAt(detail, i);
        const auto column = readColumn(planet, detail, regional, i, anchor);
        if (!previous || !column.solid || !column.stableBasin) return column;
        if (moving && affected[size_t(owner)]) {
            const geometry::Vec3 depart = normalized(detail.centre[size_t(i)] + interpolateVector(departure, anchor));
            int32_t coarseFace = -1;
            const grid::TriangleSample sample = grid::locateTriangleUnit(*planet.grid, depart, hint, &coarseFace, lastCoarseFace);
            hint = sample.v[0];
            lastCoarseFace = coarseFace;
            next->relief[size_t(i)] = sampleSphereLandformLayers(*previous, sample, coarseFace);
        } else if (!moving) {
            next->relief[size_t(i)] = previous->relief[size_t(i)];
        }
        auto& h = next->relief[size_t(i)];
        std::array<double, 4> limited{h[0], h[1], h[2], h[3]};
        limitVertexRelief(detail, column, limited);
        for (size_t layer = 0; layer < h.size(); ++layer) h[layer] = float(limited[layer]);
        return column;
    };
    std::shared_ptr<SphereChannels> channels;
    const auto previousCuts = previous ? previous->channels.get() : nullptr;
    if (routing) {
        ws.columns.resize(size_t(n));
        auto& columns = ws.columns;
        {
            profile::ScopedTimer t(prof ? &prof->landformAdvectUs : nullptr);
            parallel(coarseCount, 128, [&](int begin, int end) {
                for (int owner = begin; owner < end; ++owner) {
                    int32_t hint = moving ? sourceHint[size_t(owner)] : owner;
                    int32_t lastCoarseFace = -1;
                    for (int vertex : ownedVertices(detail, owner))
                        columns[size_t(vertex)] = prepareVertex(vertex, hint, lastCoarseFace);
                }
            });
        }
        LandformDrainage drainage;
        std::vector<LandformFlow> flow;
        {
            profile::ScopedTimer t(prof ? &prof->landformRouteUs : nullptr);
            flow = routeLandformRunoff(detail, columns, next->relief, workers, &drainage);
        }
        channels = evolveSphereChannels(planet, *next, previousCuts, planet.hydrology.landformExchange, &drainage, stepYears);
        parallel(coarseCount, 128, [&](int begin, int end) {
            for (int i = begin; i < end; ++i)
                placeRegionalExchange(detail, columns, flow, planet.hydrology.landformExchange[size_t(i)], *next, i);
        });
        std::fill(planet.hydrology.landformExchange.begin(), planet.hydrology.landformExchange.end(), hydrology::RiverExchange{});
    } else {
        profile::ScopedTimer t(prof ? &prof->landformAdvectUs : nullptr);
        auto& affectedOwners = ws.affectedOwners;
        affectedOwners.clear();
        for (int i = 0; i < coarseCount; ++i)
            if (affected[size_t(i)]) affectedOwners.push_back(i);
        const int activeCount = int(affectedOwners.size());
        parallel(activeCount, 32, [&](int begin, int end) {
            std::vector<LandformColumn> columns;
            columns.reserve(24);
            for (int idx = begin; idx < end; ++idx) {
                const int owner = affectedOwners[size_t(idx)];
                columns.clear();
                int32_t hint = sourceHint[size_t(owner)];
                int32_t lastCoarseFace = -1;
                for (int vertex : ownedVertices(detail, owner))
                    columns.push_back(prepareVertex(vertex, hint, lastCoarseFace));
                placeRegionalExchange(detail, columns, {}, {}, *next, owner);
            }
        });
        channels = evolveSphereChannels(planet, *next, previousCuts, {}, nullptr, stepYears);
    }
    if (channels) {
        if (routing) limitSphereChannels(planet, *next, *channels);
        else indexSphereChannels(*planet.grid, *channels);
    }
    if (channels && !channels->cuts.empty()) next->channels = std::move(channels);
    planet.landform = std::move(next);
}

} // namespace derivean::sim
