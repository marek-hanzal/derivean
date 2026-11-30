// Finite-volume reconstruction, face transfer and host inventories share one
// owner (390 lines) so every tracer follows its accepted material parcel.
#include "sphere/fn/SphereCrust.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/type/SpherePlanet.hpp"
#include "sphere/type/SphereRiverExchange.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::sim {

struct CrustTransportGeometry {
    struct Tangent {
        double x{}, y{};
    };
    struct Face {
        Tangent weight;
        Tangent centre;
        Tangent outwardPerM;
    };

    std::shared_ptr<const IcoGrid> grid;
    std::vector<std::array<Face, 6>> cells;
};

namespace {

enum Host : size_t { Felsic, Basalt, FelsicSediment, BasaltSediment, Residue, Lid, Intrusion, Lava, FelsicMelt, HostCount };
using Stocks = std::array<double, HostCount>;

struct MeltContents {
    double enthalpy{}, water{};
};

struct Column {
    Stocks stock{};
    double ageMoment{}, damageMoment{}, shallowWater{}, buriedWater{};
    std::array<MeltContents, 3> melt{};
};

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

template<class Work>
void forCells(const IcoGrid& grid, Workers* workers, const Work& work) {
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, work, 1024);
    else work(0, grid.cells);
}

std::shared_ptr<const CrustTransportGeometry> makeGeometry(std::shared_ptr<const IcoGrid> grid, Workers* workers) {
    auto geometry = std::make_shared<CrustTransportGeometry>();
    geometry->grid = std::move(grid);
    const auto& mesh = *geometry->grid;
    geometry->cells.resize(size_t(mesh.cells));
    const double inverseSpacing = 1.0 / mesh.meanSpacing;
    const double project = PlanetRadius * inverseSpacing;
    std::vector<Vec3> centroids(size_t(mesh.cells));
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            // On the unit sphere Δr = -2r. The boundary integral of its
            // normal derivative gives the area mean of r, without projection.
            Vec3 boundary{};
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const auto& edge = mesh.edges[mesh.cellEdges[i][k]];
                boundary = boundary + edge.normal * (edge.left == i ? edge.length : -edge.length);
            }
            centroids[i] = boundary * (-PlanetRadius / (2.0 * mesh.area[i]));
        }
    });
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const Vec3 radial = mesh.centre[i];
            const Vec3 axis = std::abs(radial.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
            const Vec3 x = normalized(cross(axis, radial));
            const Vec3 y = cross(radial, x);
            const auto tangent = [&](Vec3 v, double scale) -> CrustTransportGeometry::Tangent {
                return {dot(v, x) * scale, dot(v, y) * scale};
            };
            std::array<CrustTransportGeometry::Tangent, 6> neighbor{};
            double xx = 0.0, yy = 0.0, xy = 0.0;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const auto d = tangent(centroids[mesh.neighbors[i][k]] - centroids[i], project);
                neighbor[k] = d;
                xx += d.x * d.x;
                xy += d.x * d.y;
                yy += d.y * d.y;
            }
            const double determinant = xx * yy - xy * xy;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const IcoEdge& edge = mesh.edges[mesh.cellEdges[i][k]];
                const Vec3 mid = normalized(mesh.triangles[edge.triA].circumcentre + mesh.triangles[edge.triB].circumcentre);
                const auto d = neighbor[k];
                auto& face = geometry->cells[i][k];
                face.weight = {(yy * d.x - xy * d.y) / determinant, (xx * d.y - xy * d.x) / determinant};
                face.centre = tangent(mid - centroids[i], project);
                face.outwardPerM = tangent(edge.normal, edge.left == i ? inverseSpacing : -inverseSpacing);
            }
        }
    });
    return geometry;
}

// Weak-zone memory travels with the mechanically active lid (Bercovici &
// Ricard 2014, credits/planet.md). With no explicit lid, solid rock carries it.
double damageSupportVolume(const Stocks& stock, bool hasLid) {
    return hasLid ? stock[Lid] : stock[Felsic] + stock[Basalt];
}

void collect(Column& into, const Column& from, const Stocks& part, bool hasLid) {
    for (size_t host = 0; host < HostCount; ++host) into.stock[host] += part[host];
    if (part[Basalt] > 0.0) {
        const double fraction = part[Basalt] / from.stock[Basalt];
        into.ageMoment += from.ageMoment * fraction;
        into.shallowWater += from.shallowWater * fraction;
        into.buriedWater += from.buriedWater * fraction;
    }
    const double support = damageSupportVolume(part, hasLid);
    if (support > 0.0)
        into.damageMoment += from.damageMoment * (support / damageSupportVolume(from.stock, hasLid));
    for (size_t melt = 0; melt < from.melt.size(); ++melt) {
        const size_t host = Intrusion + melt;
        if (part[host] <= 0.0) continue;
        const double fraction = part[host] / from.stock[host];
        into.melt[melt].enthalpy += from.melt[melt].enthalpy * fraction;
        into.melt[melt].water += from.melt[melt].water * fraction;
    }
}

// Pending erosion and deposition localize accepted transfers. Carry them
// with the relevant host inventory without adding them to that inventory.
void collectLandformExchange(SphereRiverExchange& into, const SphereRiverExchange& from,
                             const Stocks& stock, const Stocks& part) {
    constexpr std::array hosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
    for (size_t layer = 0; layer < hosts.size(); ++layer) {
        const auto host = hosts[layer];
        if (part[host] <= 0.0) continue;
        const double fraction = part[host] / stock[host];
        into.removedM3[layer] += from.removedM3[layer] * fraction;
        if (layer >= 2) into.depositedM3[layer - 2] += from.depositedM3[layer - 2] * fraction;
    }
}

// A limited linear upstream profile supplies one swept strip per face. The
// same accepted parcel is read by the receiving cell and its source.
// See Barth & Jespersen (1989) and Lin & Rood (1996), credits/planet.md.
void shipColumn(const IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                const std::vector<Sweep>& sweeps, const std::vector<Stocks>& density, const Stocks& stock,
                double sweptFraction, Stocks& remaining, std::vector<Stocks>& shipped) {
    remaining = stock;
    if (sweptFraction == 0.0) return;
    const auto& faces = geometry.cells[cell];
    const auto& mean = density[cell];
    Stocks lo = mean, hi = mean, slopeX{}, slopeY{};
    for (int k = 0; k < mesh.degree[cell]; ++k) {
        const auto& adjacent = density[mesh.neighbors[cell][k]];
        const auto weight = faces[k].weight;
        for (size_t host = 0; host < HostCount; ++host) {
            const double difference = adjacent[host] - mean[host];
            slopeX[host] += difference * weight.x;
            slopeY[host] += difference * weight.y;
            lo[host] = std::min(lo[host], adjacent[host]);
            hi[host] = std::max(hi[host], adjacent[host]);
        }
    }
    Stocks limiter;
    limiter.fill(1.0);
    for (int k = 0; k < mesh.degree[cell]; ++k) {
        const auto centre = faces[k].centre;
        for (size_t host = 0; host < HostCount; ++host) {
            const double delta = slopeX[host] * centre.x + slopeY[host] * centre.y;
            if (delta > 0.0) limiter[host] = std::min(limiter[host], (hi[host] - mean[host]) / delta);
            if (delta < 0.0) limiter[host] = std::min(limiter[host], (lo[host] - mean[host]) / delta);
        }
    }
    // The conductive lid also decides where solid motion is allowed. Carry
    // its mean through each swept strip so overlap cannot drain a rigid cell.
    limiter[Lid] = 0.0;
    // Compressive interface capturing (CICSAM; Ubbink & Issa 1999, credits/planet.md)
    // activates only across sharp continent-ocean boundaries (lo < 0.25 hi),
    // preserving exact 2nd-order linear reconstruction inside smooth continental interiors.
    const double gradFelsicSq = slopeX[Felsic] * slopeX[Felsic] + slopeY[Felsic] * slopeY[Felsic];
    const bool sharpFelsicMargin = gradFelsicSq > 0.0 && hi[Felsic] > 0.0 && lo[Felsic] < 0.25 * hi[Felsic];
    std::array<Stocks, 6> proposed{};
    Stocks total{};
    for (int k = 0; k < mesh.degree[cell]; ++k) {
        const Sweep& sweep = sweeps[mesh.cellEdges[cell][k]];
        if (sweep.donor != cell || sweep.area <= 0.0) continue;
        const auto& face = faces[k];
        const double x = face.centre.x - face.outwardPerM.x * sweep.halfWidth;
        const double y = face.centre.y - face.outwardPerM.y * sweep.halfWidth;
        for (size_t host = 0; host < HostCount; ++host) {
            if (stock[host] <= 0.0) continue;
            if (host == Felsic && sharpFelsicMargin) {
                const double fD = mean[Felsic];
                const double fA = density[mesh.neighbors[cell][k]][Felsic];
                const double gradDotD = 2.0 * (slopeX[Felsic] * face.centre.x + slopeY[Felsic] * face.centre.y);
                const double fU = std::clamp(fA - 2.0 * gradDotD, 0.0, hi[Felsic]);
                const double span = fA - fU;
                double fFace = fD;
                if (std::abs(span) > 1.0e-12) {
                    const double tildeD = (fD - fU) / span;
                    if (tildeD > 0.0 && tildeD < 1.0) {
                        const double c = std::clamp(sweptFraction, 1.0e-6, 1.0);
                        const double tildeCbc = std::min(1.0, tildeD / c);
                        const double tildeUq = std::clamp((8.0 * c * tildeD + (1.0 - c) * (6.0 * tildeD + 3.0)) / 8.0,
                                                          tildeD, tildeCbc);
                        const double nSq = face.outwardPerM.x * face.outwardPerM.x + face.outwardPerM.y * face.outwardPerM.y;
                        const double gDotN = slopeX[Felsic] * face.outwardPerM.x + slopeY[Felsic] * face.outwardPerM.y;
                        const double cosSq = nSq > 0.0 ? std::clamp((gDotN * gDotN) / (gradFelsicSq * nSq), 0.0, 1.0) : 0.0;
                        const double tildeF = std::lerp(tildeUq, tildeCbc, cosSq);
                        fFace = fU + span * tildeF;
                    }
                }
                proposed[k][Felsic] = std::max(0.0, fFace * sweep.area);
                total[Felsic] += proposed[k][Felsic];
                continue;
            }
            const double change = limiter[host] * (slopeX[host] * x + slopeY[host] * y);
            const double bounded = std::clamp(change, lo[host] - mean[host], hi[host] - mean[host]);
            proposed[k][host] = std::max(0.0, stock[host] * sweep.fraction + bounded * sweep.area);
            total[host] += proposed[k][host];
        }
    }
    // Several swept strips may overlap. Their total debit must leave at
    // least the minimum reconstructed thickness over the unswept area.
    Stocks correction;
    correction.fill(1.0);
    for (size_t host = 0; host < HostCount; ++host) {
        const double uniform = stock[host] * sweptFraction;
        const double unsweptStock = lo[host] * mesh.area[cell] * (1.0 - sweptFraction);
        const double limit = std::max(uniform, stock[host] - unsweptStock);
        if (total[host] > limit) correction[host] = (limit - uniform) / (total[host] - uniform);
    }
    for (int k = 0; k < mesh.degree[cell]; ++k) {
        const int index = mesh.cellEdges[cell][k];
        const Sweep& sweep = sweeps[index];
        if (sweep.donor != cell || sweep.area <= 0.0) continue;
        for (size_t host = 0; host < HostCount; ++host) {
            const double uniform = stock[host] * sweep.fraction;
            const double amount = std::lerp(uniform, proposed[k][host], correction[host]);
            const double paid = std::min(amount, remaining[host]);
            shipped[index][host] = paid;
            remaining[host] -= paid;
        }
    }
}

} // namespace

void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, Workers* workers) {
    const IcoGrid& mesh = *planet.grid;
    const size_t count = size_t(mesh.cells);
    const bool hasLid = !planet.solidLid.empty();
    const bool hasExchange = std::ranges::any_of(planet.landformExchange, [](const SphereRiverExchange& exchange) {
        return exchange.removedM3 != std::array<double, 4>{} || exchange.depositedM3 != std::array<double, 2>{};
    });
    std::vector<double> outflow(count);
    double fastest = 0.0;
    for (int i = 0; i < mesh.cells; ++i) {
        double net = 0.0;
        for (int k = 0; k < mesh.degree[i]; ++k) {
            const int edge = mesh.cellEdges[i][k];
            const double outward = mesh.edges[edge].left == i ? flux[edge] : -flux[edge];
            net += outward;
            outflow[i] += std::max(0.0, outward);
        }
        outflow[i] /= mesh.area[i];
        planet.divergence[i] = float(net / mesh.area[i]);
        fastest = std::max(fastest, outflow[i]);
    }
    if (fastest == 0.0 || dtYears == 0.0) {
        for (size_t i = 0; i < count; ++i) {
            planet.crustAge[i] = planet.basalt[i] > 0.0 ? float(planet.crustAge[i] + dtYears) : 0.0f;
            const bool hasSupport = hasLid ? planet.solidLid[i] > 0.0f : planet.felsic[i] + planet.basalt[i] > 0.0;
            if (!hasSupport) planet.tectonics.damage[i] = 0.0f;
        }
        if (hasExchange) forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const Stocks local{planet.felsic[i], planet.basalt[i],
                                   planet.sediment.empty() ? 0.0 : planet.sediment[i],
                                   planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[i]};
                SphereRiverExchange attached;
                collectLandformExchange(attached, planet.landformExchange[i], local, local);
                planet.landformExchange[i] = attached;
            }
        });
        return;
    }
    if (!planet.crustTransport || planet.crustTransport->grid != planet.grid)
        planet.crustTransport = makeGeometry(planet.grid, workers);
    const auto& geometry = *planet.crustTransport;
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasMelt = !planet.magmaticCrust.empty();
    std::vector<Column> state(count), next(count);
    for (size_t i = 0; i < count; ++i) {
        auto& column = state[i];
        const auto altered = hasAltered ? planet.alteredCrust[i] : CrustAlteration{};
        column.stock = {planet.felsic[i], planet.basalt[i], planet.sediment[i], planet.basaltSediment[i],
                        altered.residue, hasLid ? mesh.area[i] * planet.solidLid[i] : 0.0};
        column.ageMoment = planet.basalt[i] * (planet.crustAge[i] + dtYears);
        column.damageMoment = damageSupportVolume(column.stock, hasLid) * planet.tectonics.damage[i];
        column.shallowWater = altered.shallowWater;
        column.buriedWater = altered.buriedWater;
        if (!hasMelt) continue;
        const auto& magma = planet.magmaticCrust[i];
        const std::array melts{&magma.intrusion, &magma.lava, &magma.felsic};
        for (size_t m = 0; m < melts.size(); ++m) {
            column.stock[Intrusion + m] = melts[m]->volume;
            column.melt[m] = {melts[m]->enthalpy, melts[m]->water};
        }
    }
    constexpr double MaxOutflow = 0.7;
    const int steps = std::max(1, int(std::ceil(dtYears * fastest / MaxOutflow)));
    const double step = dtYears / steps;
    std::vector<Sweep> sweeps(flux.size());
    for (size_t e = 0; e < flux.size(); ++e) {
        const auto& edge = mesh.edges[e];
        const int32_t donor = flux[e] >= 0.0 ? edge.left : edge.right;
        const double area = std::abs(flux[e]) * step;
        sweeps[e] = {donor, area, area / mesh.area[donor], area / (2.0 * edge.length)};
    }
    for (double& fraction : outflow) fraction *= step;
    std::vector<Stocks> density(count), remaining(count), shipped(flux.size());
    std::vector<SphereRiverExchange> nextExchange(hasExchange ? count : 0);
    const auto gather = [&]<bool WithExchange>(std::bool_constant<WithExchange>) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                Column column{};
                if constexpr (WithExchange) nextExchange[i] = {};
                const auto collectPart = [&](int donor, const Stocks& part) {
                    collect(column, state[donor], part, hasLid);
                    if constexpr (WithExchange)
                        collectLandformExchange(nextExchange[i], planet.landformExchange[donor], state[donor].stock, part);
                };
                collectPart(i, remaining[i]);
                for (int k = 0; k < mesh.degree[i]; ++k) {
                    const int edge = mesh.cellEdges[i][k];
                    const auto& sweep = sweeps[edge];
                    if (sweep.area > 0.0 && sweep.donor != i) collectPart(sweep.donor, shipped[edge]);
                }
                next[i] = column;
            }
        });
        if constexpr (WithExchange) planet.landformExchange.swap(nextExchange);
    };
    for (int s = 0; s < steps; ++s) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double inverseArea = 1.0 / mesh.area[i];
                for (size_t h = 0; h < HostCount; ++h) density[i][h] = state[i].stock[h] * inverseArea;
            }
        });
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i)
                shipColumn(mesh, geometry, i, sweeps, density, state[i].stock, outflow[i], remaining[i], shipped);
        });
        if (hasExchange) gather(std::true_type{});
        else gather(std::false_type{});
        state.swap(next);
    }
    for (size_t i = 0; i < count; ++i) {
        const auto& column = state[i];
        const auto& stock = column.stock;
        planet.felsic[i] = stock[Felsic];
        planet.basalt[i] = stock[Basalt];
        planet.sediment[i] = stock[FelsicSediment];
        planet.basaltSediment[i] = stock[BasaltSediment];
        if (hasLid) planet.solidLid[i] = float(stock[Lid] / mesh.area[i]);
        if (hasAltered) planet.alteredCrust[i] = {column.shallowWater, column.buriedWater, stock[Residue]};
        planet.crustAge[i] = stock[Basalt] > 0.0 ? float(column.ageMoment / stock[Basalt]) : 0.0f;
        const double support = damageSupportVolume(stock, hasLid);
        planet.tectonics.damage[i] = support > 0.0 ? float(column.damageMoment / support) : 0.0f;
        if (!hasMelt) continue;
        auto& magma = planet.magmaticCrust[i];
        const std::array melts{&magma.intrusion, &magma.lava, &magma.felsic};
        for (size_t m = 0; m < melts.size(); ++m)
            *melts[m] = {stock[Intrusion + m], column.melt[m].enthalpy, column.melt[m].water};
    }
}

} // namespace derivean::sim
