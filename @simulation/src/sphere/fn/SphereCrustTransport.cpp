// Finite-volume reconstruction, face transfer and host inventories share one
// owner (566 lines) so every tracer follows its accepted material parcel.
// Uses compact AoS storage for 1-cache-line neighbor locality, thread_local
// scratch, empty-host and Lid slope skipping, and density fused into gather.
#include "sphere/fn/SphereCrust.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/type/SpherePlanet.hpp"
#include "sphere/type/SphereRiverExchange.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
    std::vector<double> invArea;
};

namespace {

enum Host : size_t { Felsic, Basalt, FelsicSediment, BasaltSediment, Residue, Lid, Intrusion, Lava, FelsicMelt, HostCount };
using Stocks = std::array<double, HostCount>;

struct ColumnState {
    Stocks stock{};
    double ageMoment{};
    double damageMoment{};
    double shallowWater{};
    double buriedWater{};
    std::array<double, 3> meltEnthalpy{};
    std::array<double, 3> meltWater{};
};

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

struct CrustTransportWorkspace {
    std::vector<ColumnState> state, nextState;
    std::vector<Stocks> density, nextDensity;
    std::vector<Stocks> remaining, shipped;
    std::vector<double> outflow;
    std::vector<Sweep> sweeps;
    std::vector<SphereRiverExchange> nextExchange;
    std::vector<double> blockFastest;
};

CrustTransportWorkspace& transportWorkspace() {
    static thread_local CrustTransportWorkspace ws;
    return ws;
}

template<class Work>
void forCells(const IcoGrid& grid, Workers* workers, const Work& work) {
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, work, 512);
    else work(0, grid.cells);
}

std::shared_ptr<const CrustTransportGeometry> makeGeometry(std::shared_ptr<const IcoGrid> grid, Workers* workers) {
    auto geometry = std::make_shared<CrustTransportGeometry>();
    geometry->grid = std::move(grid);
    const auto& mesh = *geometry->grid;
    geometry->cells.resize(size_t(mesh.cells));
    geometry->invArea.resize(size_t(mesh.cells));
    for (int i = 0; i < mesh.cells; ++i) geometry->invArea[size_t(i)] = 1.0 / mesh.area[size_t(i)];
    const double inverseSpacing = 1.0 / mesh.meanSpacing;
    const double project = PlanetRadius * inverseSpacing;
    std::vector<Vec3> centroids(size_t(mesh.cells));
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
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

// Compact AoS Barth-Jespersen / Lin-Rood / CICSAM column shipping.
// Loads each neighbor Stocks struct once (single cache line) and only computes
// gradients/limiters for non-zero non-Lid hosts.
void shipColumn(const IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const size_t* activeHosts, size_t activeHostCount) {
    const size_t idx = size_t(cell);
    const Stocks& stock = ws.state[idx].stock;
    const double sweptFraction = ws.outflow[idx];
    if (sweptFraction == 0.0) {
        ws.remaining[idx] = stock;
        return;
    }

    const uint8_t deg = mesh.degree[idx];
    const auto& nbrs = mesh.neighbors[idx];
    const auto& cEdges = mesh.cellEdges[idx];
    const auto& faces = geometry.cells[idx];

    int outCount = 0;
    int outFace[6], outEdge[6];
    double outArea[6], outFrac[6], outX[6], outY[6];
    for (int k = 0; k < deg; ++k) {
        const int eIdx = cEdges[k];
        const Sweep& sw = ws.sweeps[size_t(eIdx)];
        if (sw.donor != cell || sw.area <= 0.0) continue;
        const auto& face = faces[k];
        outFace[outCount] = k;
        outEdge[outCount] = eIdx;
        outArea[outCount] = sw.area;
        outFrac[outCount] = sw.fraction;
        outX[outCount] = face.centre.x - face.outwardPerM.x * sw.halfWidth;
        outY[outCount] = face.centre.y - face.outwardPerM.y * sw.halfWidth;
        ++outCount;
    }

    Stocks remStock{};
    for (int o = 0; o < outCount; ++o) ws.shipped[size_t(outEdge[o])] = {};

    size_t slopeHosts[HostCount];
    size_t slopeCount = 0;
    for (size_t hi = 0; hi < activeHostCount; ++hi) {
        const size_t h = activeHosts[hi];
        const double st = stock[h];
        if (st <= 0.0) continue;
        if (h == Lid) {
            // Lid always uses limiter == 0.0 (uniform donor-cell sweep).
            double rem = st;
            for (int o = 0; o < outCount; ++o) {
                const double paid = std::min(st * outFrac[o], rem);
                ws.shipped[size_t(outEdge[o])][Lid] = paid;
                rem -= paid;
            }
            remStock[Lid] = rem;
        } else {
            slopeHosts[slopeCount++] = h;
        }
    }

    if (slopeCount > 0) {
        const Stocks& meanDens = ws.density[idx];
        double mean[HostCount], lo[HostCount], hiVal[HostCount], slopeX[HostCount], slopeY[HostCount];
        for (size_t s = 0; s < slopeCount; ++s) {
            const double m = meanDens[slopeHosts[s]];
            mean[s] = lo[s] = hiVal[s] = m;
            slopeX[s] = slopeY[s] = 0.0;
        }
        // Single neighbor pass: 1 contiguous AoS Stocks load per neighbor.
        for (int k = 0; k < deg; ++k) {
            const Stocks& adj = ws.density[size_t(nbrs[k])];
            const double wx = faces[k].weight.x;
            const double wy = faces[k].weight.y;
            for (size_t s = 0; s < slopeCount; ++s) {
                const double a = adj[slopeHosts[s]];
                const double diff = a - mean[s];
                slopeX[s] += diff * wx;
                slopeY[s] += diff * wy;
                lo[s] = std::min(lo[s], a);
                hiVal[s] = std::max(hiVal[s], a);
            }
        }

        const double unsweptArea = mesh.area[idx] * (1.0 - sweptFraction);
        for (size_t s = 0; s < slopeCount; ++s) {
            const size_t h = slopeHosts[s];
            const double st = stock[h];
            const double m = mean[s];
            const double sx = slopeX[s], sy = slopeY[s];
            const double low = lo[s], high = hiVal[s];

            double proposed[6];
            double total = 0.0;
            if (h == Felsic && (sx * sx + sy * sy) > 0.0 && high > 0.0 && low < 0.25 * high) {
                // Compressive interface capturing (CICSAM; Ubbink & Issa 1999, credits/planet.md).
                const double gradSq = sx * sx + sy * sy;
                const double c = std::clamp(sweptFraction, 1.0e-6, 1.0);
                for (int o = 0; o < outCount; ++o) {
                    const int k = outFace[o];
                    const auto& face = faces[k];
                    const double fA = ws.density[size_t(nbrs[k])][Felsic];
                    const double gradDotD = 2.0 * (sx * face.centre.x + sy * face.centre.y);
                    const double fU = std::clamp(fA - 2.0 * gradDotD, 0.0, high);
                    const double span = fA - fU;
                    double fFace = m;
                    if (std::abs(span) > 1.0e-12) {
                        const double tildeD = (m - fU) / span;
                        if (tildeD > 0.0 && tildeD < 1.0) {
                            const double tildeCbc = std::min(1.0, tildeD / c);
                            const double tildeUq = std::clamp((8.0 * c * tildeD + (1.0 - c) * (6.0 * tildeD + 3.0)) / 8.0,
                                                              tildeD, tildeCbc);
                            const double nSq = face.outwardPerM.x * face.outwardPerM.x + face.outwardPerM.y * face.outwardPerM.y;
                            const double gDotN = sx * face.outwardPerM.x + sy * face.outwardPerM.y;
                            const double cosSq = nSq > 0.0 ? std::clamp((gDotN * gDotN) / (gradSq * nSq), 0.0, 1.0) : 0.0;
                            const double tildeF = std::lerp(tildeUq, tildeCbc, cosSq);
                            fFace = fU + span * tildeF;
                        }
                    }
                    const double p = std::max(0.0, fFace * outArea[o]);
                    proposed[o] = p;
                    total += p;
                }
            } else {
                double lim = 1.0;
                const double hiDiff = high - m;
                const double loDiff = low - m;
                for (int k = 0; k < deg; ++k) {
                    const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
                    if (delta > 0.0) lim = std::min(lim, hiDiff / delta);
                    else if (delta < 0.0) lim = std::min(lim, loDiff / delta);
                }
                for (int o = 0; o < outCount; ++o) {
                    const double change = lim * (sx * outX[o] + sy * outY[o]);
                    const double bounded = std::clamp(change, loDiff, hiDiff);
                    const double p = std::max(0.0, st * outFrac[o] + bounded * outArea[o]);
                    proposed[o] = p;
                    total += p;
                }
            }

            const double uniform = st * sweptFraction;
            const double limit = std::max(uniform, st - low * unsweptArea);
            const double corr = total > limit ? (limit - uniform) / (total - uniform) : 1.0;
            double rem = st;
            for (int o = 0; o < outCount; ++o) {
                const double u = st * outFrac[o];
                const double amount = std::lerp(u, proposed[o], corr);
                const double paid = std::min(amount, rem);
                ws.shipped[size_t(outEdge[o])][h] = paid;
                rem -= paid;
            }
            remStock[h] = rem;
        }
    }
    ws.remaining[idx] = remStock;
}

} // namespace

void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, Workers* workers) {
    const IcoGrid& mesh = *planet.grid;
    const size_t count = size_t(mesh.cells);
    const size_t edgeCount = flux.size();
    const bool hasLid = !planet.solidLid.empty();
    const bool hasExchange = std::ranges::any_of(planet.landformExchange, [](const SphereRiverExchange& exchange) {
        return exchange.removedM3 != std::array<double, 4>{} || exchange.depositedM3 != std::array<double, 2>{};
    });

    auto& ws = transportWorkspace();
    ws.outflow.resize(count);
    constexpr int OutflowBlock = 2048;
    const int blocks = (mesh.cells + OutflowBlock - 1) / OutflowBlock;
    ws.blockFastest.assign(size_t(blocks), 0.0);
    const auto computeOutflow = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * OutflowBlock;
            const int last = std::min(first + OutflowBlock, mesh.cells);
            double localFast = 0.0;
            for (int i = first; i < last; ++i) {
                double net = 0.0, out = 0.0;
                const uint8_t deg = mesh.degree[size_t(i)];
                const auto& cEdges = mesh.cellEdges[size_t(i)];
                for (int k = 0; k < deg; ++k) {
                    const int edge = cEdges[k];
                    const double outward = mesh.edges[size_t(edge)].left == i ? flux[size_t(edge)] : -flux[size_t(edge)];
                    net += outward;
                    if (outward > 0.0) out += outward;
                }
                const double invA = 1.0 / mesh.area[size_t(i)];
                const double outFrac = out * invA;
                ws.outflow[size_t(i)] = outFrac;
                planet.divergence[size_t(i)] = float(net * invA);
                if (outFrac > localFast) localFast = outFrac;
            }
            ws.blockFastest[size_t(b)] = localFast;
        }
    };
    if (workers && mesh.cells >= 4096 && blocks > 1) workers->parallelFor(blocks, computeOutflow);
    else computeOutflow(0, blocks);
    const double fastest = ws.blockFastest.empty() ? 0.0
        : *std::max_element(ws.blockFastest.begin(), ws.blockFastest.end());

    if (fastest == 0.0 || dtYears == 0.0) {
        for (size_t i = 0; i < count; ++i) {
            planet.crustAge[i] = planet.basalt[i] > 0.0 ? float(planet.crustAge[i] + dtYears) : 0.0f;
            const bool hasSupport = hasLid ? planet.solidLid[i] > 0.0f : planet.felsic[i] + planet.basalt[i] > 0.0;
            if (!hasSupport) planet.tectonics.damage[i] = 0.0f;
        }
        if (hasExchange) forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::array<double, 4> local{planet.felsic[size_t(i)], planet.basalt[size_t(i)],
                                                  planet.sediment.empty() ? 0.0 : planet.sediment[size_t(i)],
                                                  planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[size_t(i)]};
                SphereRiverExchange attached{};
                const auto& from = planet.landformExchange[size_t(i)];
                for (size_t layer = 0; layer < 4; ++layer) {
                    if (local[layer] <= 0.0) continue;
                    attached.removedM3[layer] += from.removedM3[layer];
                    if (layer >= 2) attached.depositedM3[layer - 2] += from.depositedM3[layer - 2];
                }
                planet.landformExchange[size_t(i)] = attached;
            }
        });
        return;
    }

    if (!planet.crustTransport || planet.crustTransport->grid != planet.grid)
        planet.crustTransport = makeGeometry(planet.grid, workers);
    const auto& geometry = *planet.crustTransport;
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasMelt = !planet.magmaticCrust.empty();

    std::array<size_t, HostCount> activeHosts{};
    size_t activeHostCount = 0;
    activeHosts[activeHostCount++] = Felsic;
    activeHosts[activeHostCount++] = Basalt;
    activeHosts[activeHostCount++] = FelsicSediment;
    activeHosts[activeHostCount++] = BasaltSediment;
    if (hasAltered) activeHosts[activeHostCount++] = Residue;
    if (hasLid) activeHosts[activeHostCount++] = Lid;
    if (hasMelt) {
        activeHosts[activeHostCount++] = Intrusion;
        activeHosts[activeHostCount++] = Lava;
        activeHosts[activeHostCount++] = FelsicMelt;
    }

    ws.state.resize(count);
    ws.nextState.resize(count);
    ws.density.resize(count);
    ws.nextDensity.resize(count);
    ws.remaining.resize(count);
    ws.shipped.resize(edgeCount);

    constexpr double MaxOutflow = 0.7;
    const int steps = std::max(1, int(std::ceil(dtYears * fastest / MaxOutflow)));
    if (auto* prof = activeSphereProfile()) prof->crustSubsteps.fetch_add(uint64_t(steps), std::memory_order_relaxed);
    const double step = dtYears / steps;

    // Parallel pack + initial density + outflow scaling
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            const double invA = geometry.invArea[idx];
            ColumnState col{};
            Stocks dens{};
            const double felsic = planet.felsic[idx];
            const double basalt = planet.basalt[idx];
            const double sed = planet.sediment[idx];
            const double bSed = planet.basaltSediment[idx];
            col.stock[Felsic] = felsic;
            dens[Felsic] = felsic * invA;
            col.stock[Basalt] = basalt;
            dens[Basalt] = basalt * invA;
            col.stock[FelsicSediment] = sed;
            dens[FelsicSediment] = sed * invA;
            col.stock[BasaltSediment] = bSed;
            dens[BasaltSediment] = bSed * invA;
            if (hasAltered) {
                const auto& alt = planet.alteredCrust[idx];
                col.stock[Residue] = alt.residue;
                dens[Residue] = alt.residue * invA;
                col.shallowWater = alt.shallowWater;
                col.buriedWater = alt.buriedWater;
            }
            const double lidVol = hasLid ? mesh.area[idx] * planet.solidLid[idx] : 0.0;
            if (hasLid) {
                col.stock[Lid] = lidVol;
                dens[Lid] = lidVol * invA;
            }
            col.ageMoment = basalt * (planet.crustAge[idx] + dtYears);
            const double support = hasLid ? lidVol : (felsic + basalt);
            col.damageMoment = support * planet.tectonics.damage[idx];
            if (hasMelt) {
                const auto& magma = planet.magmaticCrust[idx];
                const std::array melts{&magma.intrusion, &magma.lava, &magma.felsic};
                for (size_t m = 0; m < 3; ++m) {
                    const double v = melts[m]->volume;
                    col.stock[Intrusion + m] = v;
                    dens[Intrusion + m] = v * invA;
                    col.meltEnthalpy[m] = melts[m]->enthalpy;
                    col.meltWater[m] = melts[m]->water;
                }
            }
            ws.state[idx] = col;
            ws.density[idx] = dens;
            ws.outflow[idx] *= step;
        }
    });

    ws.sweeps.resize(edgeCount);
    const auto buildSweeps = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = mesh.edges[size_t(e)];
            const double f = flux[size_t(e)];
            const int32_t donor = f >= 0.0 ? edge.left : edge.right;
            const double area = std::abs(f) * step;
            ws.sweeps[size_t(e)] = {donor, area, area * geometry.invArea[size_t(donor)], area / (2.0 * edge.length)};
        }
    };
    if (workers && edgeCount >= 4096) workers->parallelFor(int(edgeCount), buildSweeps, 2048);
    else buildSweeps(0, int(edgeCount));

    if (hasExchange) ws.nextExchange.resize(count);

    const auto gather = [&]<bool WithExchange>(std::bool_constant<WithExchange>) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const size_t idx = size_t(i);
                const double invA = geometry.invArea[idx];
                ColumnState acc{};
                SphereRiverExchange ex{};

                const auto collectPart = [&](size_t donor, const Stocks& part) {
                    const ColumnState& dState = ws.state[donor];
                    for (size_t hi = 0; hi < activeHostCount; ++hi) {
                        const size_t h = activeHosts[hi];
                        acc.stock[h] += part[h];
                    }
                    const double partBasalt = part[Basalt];
                    if (partBasalt > 0.0) {
                        const double frac = partBasalt / dState.stock[Basalt];
                        acc.ageMoment += dState.ageMoment * frac;
                        if (hasAltered) {
                            acc.shallowWater += dState.shallowWater * frac;
                            acc.buriedWater += dState.buriedWater * frac;
                        }
                    }
                    const double partSupport = hasLid ? part[Lid] : (part[Felsic] + partBasalt);
                    if (partSupport > 0.0) {
                        const double fromSupport = hasLid ? dState.stock[Lid]
                                                          : (dState.stock[Felsic] + dState.stock[Basalt]);
                        acc.damageMoment += dState.damageMoment * (partSupport / fromSupport);
                    }
                    if (hasMelt && (part[Intrusion] > 0.0 || part[Lava] > 0.0 || part[FelsicMelt] > 0.0)) {
                        for (size_t m = 0; m < 3; ++m) {
                            const size_t h = Intrusion + m;
                            const double pm = part[h];
                            if (pm <= 0.0) continue;
                            const double frac = pm / dState.stock[h];
                            acc.meltEnthalpy[m] += dState.meltEnthalpy[m] * frac;
                            acc.meltWater[m] += dState.meltWater[m] * frac;
                        }
                    }
                    if constexpr (WithExchange) {
                        const auto& fromEx = planet.landformExchange[donor];
                        constexpr std::array<size_t, 4> exHosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
                        for (size_t layer = 0; layer < 4; ++layer) {
                            const size_t h = exHosts[layer];
                            const double p = part[h];
                            if (p <= 0.0) continue;
                            const double frac = p / dState.stock[h];
                            ex.removedM3[layer] += fromEx.removedM3[layer] * frac;
                            if (layer >= 2) ex.depositedM3[layer - 2] += fromEx.depositedM3[layer - 2] * frac;
                        }
                    }
                };

                collectPart(idx, ws.remaining[idx]);
                const uint8_t deg = mesh.degree[idx];
                const auto& cEdges = mesh.cellEdges[idx];
                for (int k = 0; k < deg; ++k) {
                    const size_t e = size_t(cEdges[k]);
                    const Sweep& sw = ws.sweeps[e];
                    if (sw.area > 0.0 && sw.donor != i) collectPart(size_t(sw.donor), ws.shipped[e]);
                }

                Stocks nextDens{};
                for (size_t hi = 0; hi < activeHostCount; ++hi) {
                    const size_t h = activeHosts[hi];
                    nextDens[h] = acc.stock[h] * invA;
                }
                ws.nextState[idx] = acc;
                ws.nextDensity[idx] = nextDens;
                if constexpr (WithExchange) ws.nextExchange[idx] = ex;
            }
        });
        if constexpr (WithExchange) planet.landformExchange.swap(ws.nextExchange);
    };

    for (int s = 0; s < steps; ++s) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i)
                shipColumn(mesh, geometry, i, ws, activeHosts.data(), activeHostCount);
        });
        if (hasExchange) gather(std::true_type{});
        else gather(std::false_type{});
        ws.state.swap(ws.nextState);
        ws.density.swap(ws.nextDensity);
    }

    // Parallel unpack
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            const ColumnState& col = ws.state[idx];
            const double felsic = col.stock[Felsic];
            const double basalt = col.stock[Basalt];
            planet.felsic[idx] = felsic;
            planet.basalt[idx] = basalt;
            planet.sediment[idx] = col.stock[FelsicSediment];
            planet.basaltSediment[idx] = col.stock[BasaltSediment];
            if (hasLid) planet.solidLid[idx] = float(col.stock[Lid] * geometry.invArea[idx]);
            if (hasAltered) planet.alteredCrust[idx] = {col.shallowWater, col.buriedWater, col.stock[Residue]};
            planet.crustAge[idx] = basalt > 0.0 ? float(col.ageMoment / basalt) : 0.0f;
            const double support = hasLid ? col.stock[Lid] : (felsic + basalt);
            planet.tectonics.damage[idx] = support > 0.0 ? float(col.damageMoment / support) : 0.0f;
            if (hasMelt) {
                auto& magma = planet.magmaticCrust[idx];
                magma.intrusion = {col.stock[Intrusion], col.meltEnthalpy[0], col.meltWater[0]};
                magma.lava = {col.stock[Lava], col.meltEnthalpy[1], col.meltWater[1]};
                magma.felsic = {col.stock[FelsicMelt], col.meltEnthalpy[2], col.meltWater[2]};
            }
        }
    });
}

} // namespace derivean::sim
