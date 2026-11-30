// Landform evolution shares one layer balance and capacity constraint across
// advection, fluvial/tectonic redistribution and changes in the regional bed (417 lines).
#include "sphere/fn/SphereLandform.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "landscape/fn/Forcing.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereDetailGrid.hpp"
#include "sphere/fn/SphereLandformFlow.hpp"
#include "sphere/fn/SphereMarine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double IntegrationYears = 16.0 * Myr;
constexpr std::array<double, 4> BulkScale{1.0, 1.0, FelsicDensity / SedimentDensity, BasaltDensity / SedimentDensity};

struct RegionalColumn {
    LandformLayers base{};
    double head{DryWaterLevel};
    double runoff{};
    float solid{};
    bool stable{};
};

std::vector<RegionalColumn> readRegionalColumns(const SpherePlanet& planet, const SphereDetailGrid& detail,
                                               bool routing, Workers* workers) {
    const auto& grid = *planet.grid;
    std::vector<RegionalColumn> columns(size_t(grid.cells));
    const auto build = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double inverseArea = 1.0 / grid.area[i];
            auto& column = columns[i];
            column.base = {
                float(planet.felsic[i] * inverseArea), float(planet.basalt[i] * inverseArea),
                float(planet.sediment[i] * inverseArea * BulkScale[2]),
                float(planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[i] * inverseArea * BulkScale[3]),
            };
            const double fresh = planet.freshwaterLevel.empty() ? DryWaterLevel : planet.freshwaterLevel[i];
            column.head = std::max(marineLevelAt(planet, i), fresh > planet.elevation[i] ? fresh : DryWaterLevel);
            column.solid = planet.magmaShare[i] < 0.35f ? 1.0f : 0.0f;
            column.stable = column.solid > 0.0f && (column.head != DryWaterLevel
                || planet.seaLevel == DryWaterLevel || planet.elevation[i] > planet.seaLevel);
            if (!routing) continue;
            const float kelvin = planet.temperature[i];
            if (column.head > planet.elevation[i] || kelvin <= 273.15f || planet.surfaceWater <= 0.0) continue;
            column.runoff = runoffOf(planet.precipitation[i], kelvin - 273.15f) * detail.runoffAreaScale[i];
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, build, 2048);
    else build(0, grid.cells);
    return columns;
}

LandformColumn readColumn(const SpherePlanet& planet, const SphereDetailGrid& detail,
                          std::span<const RegionalColumn> regional, int vertex, const TriangleSample& anchor) {
    const auto& owner = regional[detail.anchors[vertex].owner];
    LandformColumn column;
    column.ground = float(sampleField(planet.elevation, anchor));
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
        if (head != DryWaterLevel && source.head == head) wetWeight += weight;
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
        head = DryWaterLevel;
        if (!planet.oceanMask.empty() && sampleField(planet.oceanMask, anchor) > 0.30)
            head = planet.seaLevel;
    }
    column.solid = solid >= 0.99;
    column.head = head == DryWaterLevel ? -std::numeric_limits<float>::infinity() : float(head);
    column.dryOrWetMargin = head == DryWaterLevel
        ? std::numeric_limits<float>::infinity() : column.ground - float(head);
    column.submerged = column.dryOrWetMargin < 0.0f;
    if (!column.submerged && column.solid)
        column.runoff = float(owner.runoff * detail.area[vertex]);
    if (column.submerged != (owner.head != DryWaterLevel)) column.stableBasin = false;
    return column;
}

double limitedOffset(const SphereDetailGrid& grid, const LandformColumn& column, size_t layer, double offset) {
    // The normalized chord weights used by the coarse and fine triangles
    // have slightly different denominators. Reserve this bound on the
    // layer thickness so positivity extends from vertices to every sample.
    const double thickness = column.base[layer] * grid.layerGuard;
    const double margin = 0.24 * grid.layerGuard * column.dryOrWetMargin;
    const double minimum = column.submerged ? -thickness : -std::min(thickness, margin);
    const double maximum = column.submerged ? -margin : std::numeric_limits<double>::infinity();
    return std::clamp(offset, minimum, maximum);
}

Vec3 interpolateVector(std::span<const Vec3> field, const TriangleSample& point) {
    return field[point.v[0]] * point.w[0] + field[point.v[1]] * point.w[1] + field[point.v[2]] * point.w[2];
}

Vec3 upstreamPosition(const SpherePlanet& planet, int cell, double yearsPerRadius) {
    const auto& grid = *planet.grid;
    const Vec3 u = grid.centre[cell];
    const Vec3 first = planet.velocity[cell];
    const Vec3 midpoint = normalized(u - (first - u * dot(u, first)) * (0.5 * yearsPerRadius));
    const Vec3 midVelocity = interpolateVector(planet.velocity, locateTriangle(grid, midpoint, cell));
    const Vec3 tangent = midVelocity - midpoint * dot(midpoint, midVelocity);
    const Vec3 transported = tangent - (midpoint + u) * (dot(tangent, u) / (1.0 + dot(midpoint, u)));
    return normalized(u - transported * yearsPerRadius);
}

double withdrawWeight(const LandformColumn& column, const LandformFlow& flow, size_t layer) {
    if (column.base[layer] <= 0.0f) return 0.0;
    return layer < 2 ? flow.rockCut : flow.coverCut;
}

std::span<const int32_t> ownedVertices(const SphereDetailGrid& detail, int owner) {
    return std::span(detail.ownedVertices).subspan(
        size_t(detail.ownerOffsets[owner]), size_t(detail.ownerOffsets[owner + 1] - detail.ownerOffsets[owner]));
}

void placeRegionalExchange(const SpherePlanet& planet, const SphereDetailGrid& detail,
                           std::span<const LandformColumn> columns,
                           std::span<const LandformFlow> flow, const SphereRiverExchange& exchange,
                           SphereLandform& output, int owner, double tectonicYears) {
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

    // Conservative sub-cell tectonic ridge, rift graben, and strike-slip fault redistribution
    // aligned to the owner cell's physical strain tensor and gradient/velocity axes.
    const double div = (!planet.divergence.empty() && tectonicYears > 0.0) ? double(planet.divergence[size_t(owner)]) : 0.0;
    const double shear = (!planet.shearRate.empty() && tectonicYears > 0.0) ? double(planet.shearRate[size_t(owner)]) : 0.0;
    const double absDiv = std::abs(div);
    const bool hasCompress = div < -1.0e-9;
    const bool hasExtend = div > 1.0e-9;
    const bool hasStrikeSlip = shear > 1.5 * absDiv && shear > 2.0e-9;
    const bool hasTectonic = hasCompress || hasExtend || hasStrikeSlip;
    const Vec3 ownerUp = detail.coarse->centre[size_t(owner)];
    Vec3 crossAxis{};
    double tectonicAmpM = 0.0;
    int tectonicMode = 0; // +1 ridge, -1 rift/trench, 2 strike-slip valley
    if (hasTectonic) {
        Vec3 dir = !planet.macroGrad.empty() ? planet.macroGrad[size_t(owner)] : Vec3{};
        dir = dir - ownerUp * dot(dir, ownerUp);
        if (length(dir) < 1.0e-8 && !planet.velocity.empty()) {
            dir = planet.velocity[size_t(owner)];
            dir = dir - ownerUp * dot(dir, ownerUp);
        }
        if (length(dir) > 1.0e-12) {
            dir = normalized(dir);
            crossAxis = hasStrikeSlip ? normalized(cross(ownerUp, dir)) : dir;
            const double crustM = std::min(40'000.0, (planet.felsic[size_t(owner)] + planet.basalt[size_t(owner)]) / detail.coarse->area[size_t(owner)]);
            const double crustScale = std::clamp(crustM / 25'000.0, 0.25, 1.6);
            const bool ownerSubmerged = marineLevelAt(planet, size_t(owner)) > planet.elevation[size_t(owner)];
            if (hasStrikeSlip) {
                tectonicMode = 2;
                tectonicAmpM = std::min(700.0, (shear * 1.0e8) * 240.0 * crustScale);
            } else if (hasCompress) {
                tectonicMode = ownerSubmerged ? -1 : 1;
                tectonicAmpM = std::min(1200.0, (absDiv * 1.0e8) * 350.0 * crustScale);
            } else {
                tectonicMode = -1;
                tectonicAmpM = std::min(950.0, (absDiv * 1.0e8) * 300.0 * crustScale);
            }
        }
    }
    const double invSpan = PlanetRadius / std::max(1.0, 0.65 * detail.coarse->meanSpacing);

    std::array<double, 4> surplus{}, deficit{};
    for (size_t i = 0; i < vertices.size(); ++i) {
        const int vertex = vertices[i];
        const auto& column = columnAt(i);
        if (!column.stableBasin || !column.solid) continue;
        auto& h = output.relief[vertex];
        const auto flux = flow.empty() ? LandformFlow{} : flow[vertex];
        const size_t rockLayer = column.base[0] > 0.0f ? 0u : 1u;
        double tectonicTarget = 0.0;
        if (tectonicAmpM > 0.0) {
            const Vec3 rel = detail.centre[size_t(vertex)] - ownerUp;
            const double s = std::clamp(dot(rel, crossAxis) * invSpan, -1.0, 1.0);
            if (tectonicMode == 2) tectonicTarget = -tectonicAmpM * (exact::exp(-4.0 * s * s) - 0.35);
            else tectonicTarget = double(tectonicMode) * tectonicAmpM * exact::cos(std::numbers::pi * s);
        }
        for (size_t layer = 0; layer < h.size(); ++layer) {
            double change = h[layer];
            if (tectonicAmpM > 0.0 && layer == rockLayer) {
                // Bounded relaxation toward tectonic equilibrium keeps sub-cell relief physical over Gyr.
                const double blend = -exact::expm1(-tectonicYears / (35.0 * Myr));
                change = std::lerp(change, tectonicTarget, blend);
            }
            // The regional bed already includes the full exchange. Subtract
            // its uniform share and apply its spatial allocation in the reach.
            if (withdrawal[layer] > 0.0)
                change += exchange.removedM3[layer] * BulkScale[layer]
                    * (1.0 / area - withdrawWeight(column, flux, layer) / withdrawal[layer]);
            if (layer >= 2 && depositArea > 0.0)
                change += exchange.depositedM3[layer - 2] * BulkScale[layer]
                    * (flux.deposit / depositArea - 1.0 / area);

            // Keep the existing basin partition. For a common head, a
            // zero-mean correction conserves its volume without a second lake solve.
            h[layer] = float(limitedOffset(detail, column, layer, change));
            const double volume = h[layer] * detail.area[vertex];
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

void reconcileLandform(SpherePlanet& planet, Workers* workers) {
    const auto& previous = planet.landform;
    if (!previous) return;
    const auto& detail = *previous->grid;
    const int owners = planet.grid->cells;
    const auto regional = readRegionalColumns(planet, detail, false, workers);
    constexpr LandformLayers Full{1, 1, 1, 1};
    std::vector<LandformLayers> scale(owners, Full);
    const auto limits = [&](int begin, int end) {
        for (int owner = begin; owner < end; ++owner) {
            if (!previous->active[owner]) continue;
            auto& s = scale[owner];
            for (int k = detail.ownerOffsets[owner]; k < detail.ownerOffsets[owner + 1]; ++k) {
                const int vertex = detail.ownedVertices[k];
                const auto& h = previous->relief[vertex];
                if (h == LandformLayers{}) continue;
                const auto anchor = sphereDetailAnchorAt(detail, vertex);
                const auto column = readColumn(planet, detail, regional, vertex, anchor);
                if (!column.solid || !column.stableBasin) {
                    s.fill(0.0f);
                    break;
                }
                for (size_t layer = 0; layer < h.size(); ++layer) {
                    if (h[layer] == 0.0f) continue;
                    const double bound = limitedOffset(detail, column, layer, h[layer]);
                    s[layer] = std::min(s[layer], float(bound / h[layer]));
                }
            }
        }
    };
    if (workers && owners >= 8192) workers->parallelFor(owners, limits, 4096);
    else limits(0, owners);
    if (std::all_of(scale.begin(), scale.end(), [&](const auto& s) { return s == Full; })) return;

    // The same factor applies to the surplus and deficit of a material.
    // Trimming a single side would create an unpaid layer.
    auto next = std::make_shared<SphereLandform>(*previous);
    for (int owner = 0; owner < owners; ++owner) {
        if (scale[owner] == Full) continue;
        bool nonzero = false;
        for (int k = detail.ownerOffsets[owner]; k < detail.ownerOffsets[owner + 1]; ++k) {
            auto& h = next->relief[detail.ownedVertices[k]];
            for (size_t layer = 0; layer < h.size(); ++layer) {
                h[layer] *= scale[owner][layer];
                nonzero |= h[layer] != 0.0f;
            }
        }
        next->active[owner] = nonzero;
    }
    planet.landform = std::move(next);
}

} // namespace

void advanceSphereLandform(SpherePlanet& planet, Workers* workers, double stepYears, bool runoffAvailable) {
    const auto& previous = planet.landform;
    const double elapsed = planet.time - (previous ? previous->years : 0.0);
    const bool routing = runoffAvailable && elapsed >= IntegrationYears &&
        std::any_of(planet.landformExchange.begin(), planet.landformExchange.end(),
            [](const SphereRiverExchange& cell) {
                return cell.removedM3 != std::array<double, 4>{} || cell.depositedM3 != std::array<double, 2>{};
            });
    const bool moving = previous && stepYears > 0.0
        && std::any_of(previous->active.begin(), previous->active.end(), [](uint8_t active) { return active != 0; })
        && std::any_of(planet.velocity.begin(), planet.velocity.end(), [](Vec3 v) { return dot(v, v) > 0.0; });
    if (!routing && !moving) {
        reconcileLandform(planet, workers);
        return;
    }

    auto next = std::make_shared<SphereLandform>();
    next->grid = previous ? previous->grid : makeSphereDetailGrid(planet.grid);
    const auto& detail = *next->grid;
    const int n = int(detail.centre.size());
    const int coarseCount = planet.grid->cells;
    next->years = routing ? planet.time : previous->years;
    next->active.resize(coarseCount);
    next->relief.resize(n);
    const auto regional = readRegionalColumns(planet, detail, routing, workers);
    const auto parallel = [&](int count, const auto& work) {
        if (workers && count >= 8192) workers->parallelFor(count, work, 4096);
        else work(0, count);
    };
    // The coarse backtrace rejects untouched regions. Fine departures are
    // sampled only where a transported anomaly could reach the parent.
    std::vector<Vec3> departure(moving ? coarseCount : 0);
    std::vector<uint8_t> trace(coarseCount), affected(coarseCount);
    if (moving) parallel(coarseCount, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto p = upstreamPosition(planet, i, stepYears / PlanetRadius);
            departure[i] = p - planet.grid->centre[i];
            const int source = locateCell(*planet.grid, p, i);
            trace[i] = previous->active[source];
            for (int neighbor : planet.grid->neighbors[source])
                if (neighbor >= 0 && previous->active[neighbor]) trace[i] = 1;
        }
    });
    if (moving) parallel(coarseCount, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            affected[i] = trace[i];
            for (int neighbor : planet.grid->neighbors[i])
                if (neighbor >= 0 && trace[neighbor]) affected[i] = 1;
        }
    });

    const auto prepareVertex = [&](int i) {
        const int owner = detail.anchors[i].owner;
        const auto anchor = sphereDetailAnchorAt(detail, i);
        const auto column = readColumn(planet, detail, regional, i, anchor);
        if (!previous || !column.solid || !column.stableBasin) return column;
        if (moving && affected[owner]) {
            const Vec3 depart = normalized(detail.centre[i] + interpolateVector(departure, anchor));
            next->relief[i] = sampleSphereLandformLayers(*previous, locateTriangle(*planet.grid, depart, owner));
        } else if (!moving) {
            next->relief[i] = previous->relief[i];
        }
        auto& h = next->relief[i];
        for (size_t layer = 0; layer < h.size(); ++layer)
            h[layer] = float(limitedOffset(detail, column, layer, h[layer]));
        return column;
    };
    if (routing) {
        std::vector<LandformColumn> columns(n);
        parallel(n, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) columns[i] = prepareVertex(i);
        });
        const auto flow = routeLandformRunoff(detail, columns, next->relief, workers);
        parallel(coarseCount, [&](int begin, int end) {
            for (int i = begin; i < end; ++i)
                placeRegionalExchange(planet, detail, columns, flow, planet.landformExchange[i], *next, i, elapsed);
        });
        std::fill(planet.landformExchange.begin(), planet.landformExchange.end(), SphereRiverExchange{});
    } else {
        parallel(coarseCount, [&](int begin, int end) {
            std::vector<LandformColumn> columns;
            for (int i = begin; i < end; ++i) {
                if (!affected[i]) continue;
                columns.clear();
                for (int vertex : ownedVertices(detail, i)) columns.push_back(prepareVertex(vertex));
                placeRegionalExchange(planet, detail, columns, {}, {}, *next, i, 0.0);
            }
        });
    }
    planet.landform = std::move(next);
}

} // namespace derivean::sim
