// Finite-volume reconstruction, face transfer and host inventories share one
// owner (759 lines) so every tracer follows its accepted material parcel.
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

enum Host : size_t {
    Felsic, Basalt, FelsicSediment, BasaltSediment, Residue,
    Lid, Intrusion, Lava, FelsicMelt, HostCount
};
using Stocks = std::array<double, HostCount>;

struct SecondaryTracers {
    double ageMoment{};
    double damageMoment{};
    double faultSlipMoment{};
    double cratonMoment{};
    double shallowWater{};
    double buriedWater{};
    std::array<double, 3> meltEnthalpy{};
    std::array<double, 3> meltWater{};
};

struct ColumnState {
    Stocks stock{};
    SecondaryTracers tracers{};
};

struct ShippedEdge {
    Stocks stock{};
    SecondaryTracers tracers{};
};

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

struct CrustTransportWorkspace {
    std::vector<ColumnState> state, nextState;
    std::vector<Stocks> density, nextDensity;
    std::vector<double> damageVal, nextDamageVal;
    std::vector<double> faultVal, nextFaultVal;
    std::vector<double> cratonVal, nextCratonVal;
    std::vector<Stocks> remaining;
    std::vector<SecondaryTracers> remTracers;
    std::vector<ShippedEdge> shippedEdges;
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

// Compact AoS Barth-Jespersen / CICSAM column shipping with exact remainder
// conservation on all secondary tracers (water, enthalpy, age).
void shipColumn(const IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const size_t* activeHosts, size_t activeHostCount,
                bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip) {
    const size_t idx = size_t(cell);
    const ColumnState& colState = ws.state[idx];
    const Stocks& stock = colState.stock;
    const double sweptFraction = ws.outflow[idx];
    if (sweptFraction == 0.0) {
        ws.remaining[idx] = stock;
        ws.remTracers[idx] = colState.tracers;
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
    ShippedEdge outBuf[6]{};

    size_t slopeHosts[HostCount];
    size_t slopeCount = 0;
    for (size_t hi = 0; hi < activeHostCount; ++hi) {
        const size_t h = activeHosts[hi];
        if (stock[h] > 0.0) slopeHosts[slopeCount++] = h;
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
            if (low == high) {
                for (int o = 0; o < outCount; ++o) {
                    const double p = std::max(0.0, m * outArea[o]);
                    proposed[o] = p;
                    total += p;
                }
            } else {
                // Second-order monotonic Barth-Jespersen linear reconstruction across all
                // hosts (including Lid, damage, and cratonKeel) keeps faults and craton
                // boundaries intact. At the true ocean-continent toe (low < 1.5 km felsic),
                // apply only the smooth ULTIMATE-QUICKEST blend (Ubbink & Issa 1999) without
                // Hyper-C compression so continental edges stay coherent against abyssal
                // smearing while passive margins and 12-26 km shelves keep natural tapers.
                double lim = 1.0;
                const double hiDiff = high - m;
                const double loDiff = low - m;
                for (int k = 0; k < deg; ++k) {
                    const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
                    if (delta * lim > hiDiff) {
                        lim = hiDiff / delta;
                        if (lim == 0.0) break;
                    } else if (delta * lim < loDiff) {
                        lim = loDiff / delta;
                        if (lim == 0.0) break;
                    }
                }
                const double gradNormSq = sx * sx + sy * sy;
                for (int o = 0; o < outCount; ++o) {
                    const double change = lim * (sx * outX[o] + sy * outY[o]);
                    const double bounded = std::clamp(change, loDiff, hiDiff);
                    double faceDens = std::max(0.0, m + bounded);
                    if (h == Felsic && gradNormSq > 0.0 && low < 1'500.0 && high > 3'000.0) {
                        const double recv = ws.density[size_t(nbrs[outFace[o]])][Felsic];
                        const double upw = std::clamp(2.0 * m - recv, low, high);
                        const double span = recv - upw;
                        if (std::abs(span) > 1.0e-6) {
                            const double phiC = (m - upw) / span;
                            if (phiC > 0.0 && phiC < 1.0) {
                                const double cfl = std::clamp(sweptFraction, 1.0e-4, 1.0);
                                const double phiHC = std::min(1.0, phiC / cfl);
                                const double phiUQ = std::min(phiHC, (8.0 * cfl * phiC + (1.0 - cfl) * (6.0 * phiC + 3.0)) * 0.125);
                                const double phiF = std::clamp(phiUQ, phiC, 1.0);
                                const double uqDens = upw + phiF * span;
                                const double fLo = std::min(m, recv);
                                const double fHi = std::max(m, recv);
                                faceDens = std::clamp(uqDens, fLo, fHi);
                            }
                        }
                    }
                    const double p = std::max(0.0, faceDens * outArea[o]);
                    proposed[o] = p;
                    total += p;
                }
            }

            const double uniform = st * sweptFraction;
            const double maxShip = std::max(uniform, st - low * unsweptArea);
            const double minShip = std::min(uniform, st - high * unsweptArea);
            double corr = 1.0;
            if (total > maxShip) corr = (maxShip - uniform) / (total - uniform);
            else if (total < minShip) corr = (uniform - minShip) / (uniform - total);
            double rem = st;
            for (int o = 0; o < outCount; ++o) {
                const double u = st * outFrac[o];
                const double amount = std::lerp(u, proposed[o], corr);
                const double paid = std::min(amount, rem);
                outBuf[o].stock[h] = paid;
                rem -= paid;
            }
            remStock[h] = rem;
        }
    }
    ws.remaining[idx] = remStock;

    // Exact remainder-conserving transport of secondary tracers (water, enthalpy, age,
    // plus 2nd-order Barth-Jespersen intensive advection for damage and cratonKeel).
    SecondaryTracers remTr = colState.tracers;
    const double donorSupport = hasLid ? stock[Lid] : (stock[Felsic] + stock[Basalt]);
    const double remSupport = hasLid ? remStock[Lid] : (remStock[Felsic] + remStock[Basalt]);
    const auto shipIntensiveField = [&](const std::vector<double>& vals, double totalMoment,
                                        double& remMoment, auto setEdgeMoment) {
        if (!(donorSupport > 0.0) || !(totalMoment > 0.0)) return;
        const double m = vals[idx];
        double low = m, high = m, sx = 0.0, sy = 0.0;
        for (int k = 0; k < deg; ++k) {
            const double a = vals[size_t(nbrs[k])];
            const double diff = a - m;
            sx += diff * faces[k].weight.x;
            sy += diff * faces[k].weight.y;
            low = std::min(low, a);
            high = std::max(high, a);
        }
        if (low == high) {
            for (int o = 0; o < outCount; ++o) {
                const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
                const double paid = std::clamp(pSup * m, 0.0, std::min(remMoment, pSup));
                setEdgeMoment(o, paid);
                remMoment -= paid;
            }
            return;
        }
        double lim = 1.0;
        const double hiDiff = high - m, loDiff = low - m;
        for (int k = 0; k < deg; ++k) {
            const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
            if (delta * lim > hiDiff) {
                lim = hiDiff / delta;
                if (lim == 0.0) break;
            } else if (delta * lim < loDiff) {
                lim = loDiff / delta;
                if (lim == 0.0) break;
            }
        }
        double proposed[6];
        double uniformSum = 0.0, propSum = 0.0;
        for (int o = 0; o < outCount; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double fVal = std::clamp(m + std::clamp(lim * (sx * outX[o] + sy * outY[o]), loDiff, hiDiff), 0.0, 1.0);
            proposed[o] = pSup * fVal;
            propSum += proposed[o];
            uniformSum += pSup * m;
        }
        const double maxShip = std::max(uniformSum, totalMoment - low * remSupport);
        const double minShip = std::min(uniformSum, totalMoment - high * remSupport);
        double corr = 1.0;
        if (propSum > maxShip && propSum > uniformSum) corr = (maxShip - uniformSum) / (propSum - uniformSum);
        else if (propSum < minShip && uniformSum > propSum) corr = (uniformSum - minShip) / (uniformSum - propSum);
        for (int o = 0; o < outCount; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double u = pSup * m;
            const double paid = std::clamp(std::lerp(u, proposed[o], corr), 0.0, std::min(remMoment, pSup));
            setEdgeMoment(o, paid);
            remMoment -= paid;
        }
    };
    shipIntensiveField(ws.damageVal, colState.tracers.damageMoment, remTr.damageMoment,
                       [&](int o, double v) { outBuf[o].tracers.damageMoment = v; });
    if (hasFaultSlip) {
        shipIntensiveField(ws.faultVal, colState.tracers.faultSlipMoment, remTr.faultSlipMoment,
                           [&](int o, double v) { outBuf[o].tracers.faultSlipMoment = v; });
    }
    if (hasCraton) {
        shipIntensiveField(ws.cratonVal, colState.tracers.cratonMoment, remTr.cratonMoment,
                           [&](int o, double v) { outBuf[o].tracers.cratonMoment = v; });
    }
    const double donorBasalt = stock[Basalt];
    if (donorBasalt > 0.0) {
        const double invBasalt = 1.0 / donorBasalt;
        for (int o = 0; o < outCount; ++o) {
            const double partBasalt = outBuf[o].stock[Basalt];
            if (partBasalt <= 0.0) continue;
            const double frac = std::min(1.0, partBasalt * invBasalt);
            auto& stTr = outBuf[o].tracers;
            const double agePart = std::min(remTr.ageMoment, colState.tracers.ageMoment * frac);
            stTr.ageMoment = agePart;
            remTr.ageMoment -= agePart;
            if (hasAltered) {
                const double shPart = std::min(remTr.shallowWater, colState.tracers.shallowWater * frac);
                const double buPart = std::min(remTr.buriedWater, colState.tracers.buriedWater * frac);
                stTr.shallowWater = shPart;
                stTr.buriedWater = buPart;
                remTr.shallowWater -= shPart;
                remTr.buriedWater -= buPart;
            }
        }
    }
    if (hasMelt) {
        for (size_t m = 0; m < 3; ++m) {
            const size_t h = Intrusion + m;
            const double donorMelt = stock[h];
            if (donorMelt <= 0.0) continue;
            const double invMelt = 1.0 / donorMelt;
            for (int o = 0; o < outCount; ++o) {
                const double pm = outBuf[o].stock[h];
                if (pm <= 0.0) continue;
                const double frac = std::min(1.0, pm * invMelt);
                auto& stTr = outBuf[o].tracers;
                const double ePart = std::min(remTr.meltEnthalpy[m], colState.tracers.meltEnthalpy[m] * frac);
                const double wPart = std::min(remTr.meltWater[m], colState.tracers.meltWater[m] * frac);
                stTr.meltEnthalpy[m] = ePart;
                stTr.meltWater[m] = wPart;
                remTr.meltEnthalpy[m] -= ePart;
                remTr.meltWater[m] -= wPart;
            }
        }
    }
    ws.remTracers[idx] = remTr;
    for (int o = 0; o < outCount; ++o) ws.shippedEdges[size_t(outEdge[o])] = outBuf[o];
}

} // namespace

void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, Workers* workers,
                     bool writeDivergence) {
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
                if (writeDivergence) planet.divergence[size_t(i)] = float(net * invA);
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
        const bool hasFault = planet.tectonics.faultPlasticSlipM.size() == count;
        for (size_t i = 0; i < count; ++i) {
            planet.crustAge[i] = planet.basalt[i] > 0.0 ? float(planet.crustAge[i] + dtYears) : 0.0f;
            const bool hasSupport = hasLid ? planet.solidLid[i] > 0.0f : planet.felsic[i] + planet.basalt[i] > 0.0;
            if (!hasSupport) {
                planet.tectonics.damage[i] = 0.0f;
                if (hasFault) planet.tectonics.faultPlasticSlipM[i] = 0.0f;
            }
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
    const bool hasCraton = !planet.cratonKeel.empty();
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == count;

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

    constexpr double MaxOutflow = 0.7;
    const int steps = std::max(1, int(std::ceil(dtYears * fastest / MaxOutflow)));
    SphereProfile* prof = activeSphereProfile();
    if (prof) prof->crustSubsteps.fetch_add(uint64_t(steps), std::memory_order_relaxed);
    const double step = dtYears / steps;
    {
    ScopedSphereTimer packTimer(prof ? &prof->ctPackUs : nullptr);

    ws.state.resize(count);
    ws.density.resize(count);
    ws.damageVal.resize(count);
    ws.faultVal.resize(count);
    ws.cratonVal.resize(count);
    if (steps > 1) {
        ws.nextState.resize(count);
        ws.nextDensity.resize(count);
        ws.nextDamageVal.resize(count);
        ws.nextFaultVal.resize(count);
        ws.nextCratonVal.resize(count);
    }
    ws.remaining.resize(count);
    ws.remTracers.resize(count);
    ws.shippedEdges.resize(edgeCount);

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
                col.tracers.shallowWater = alt.shallowWater;
                col.tracers.buriedWater = alt.buriedWater;
            }
            const double lidVol = hasLid ? mesh.area[idx] * planet.solidLid[idx] : 0.0;
            if (hasLid) {
                col.stock[Lid] = lidVol;
                dens[Lid] = lidVol * invA;
            }
            col.tracers.ageMoment = basalt * (planet.crustAge[idx] + dtYears);
            const double support = hasLid ? lidVol : (felsic + basalt);
            const double dmg = std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0);
            col.tracers.damageMoment = support * dmg;
            ws.damageVal[idx] = support > 0.0 ? dmg : 0.0;
            if (hasFaultSlip) {
                const double slipNorm = std::clamp(
                    double(planet.tectonics.faultPlasticSlipM[idx]) / SlabFaultWeakeningSlipM, 0.0, 1.0);
                col.tracers.faultSlipMoment = support * slipNorm;
                ws.faultVal[idx] = support > 0.0 ? slipNorm : 0.0;
            } else {
                ws.faultVal[idx] = 0.0;
            }
            if (hasCraton) {
                const double crat = std::clamp(double(planet.cratonKeel[idx]), 0.0, 1.0);
                col.tracers.cratonMoment = support * crat;
                ws.cratonVal[idx] = support > 0.0 ? crat : 0.0;
            } else {
                ws.cratonVal[idx] = 0.0;
            }
            if (hasMelt) {
                const auto& magma = planet.magmaticCrust[idx];
                const std::array melts{&magma.intrusion, &magma.lava, &magma.felsic};
                for (size_t m = 0; m < 3; ++m) {
                    const double v = melts[m]->volume;
                    col.stock[Intrusion + m] = v;
                    dens[Intrusion + m] = v * invA;
                    col.tracers.meltEnthalpy[m] = melts[m]->enthalpy;
                    col.tracers.meltWater[m] = melts[m]->water;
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
    }

    if (hasExchange) ws.nextExchange.resize(count);

    const auto gather = [&]<bool WithExchange, bool FinalStep>(
            std::bool_constant<WithExchange>, std::bool_constant<FinalStep>) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const size_t idx = size_t(i);
                const double invA = geometry.invArea[idx];
                ColumnState acc{};
                SphereRiverExchange ex{};

                const auto collectPart = [&](size_t donor, const Stocks& part, const SecondaryTracers& tr) {
                    for (size_t hi = 0; hi < activeHostCount; ++hi) {
                        const size_t h = activeHosts[hi];
                        acc.stock[h] += part[h];
                    }
                    acc.tracers.ageMoment += tr.ageMoment;
                    acc.tracers.damageMoment += tr.damageMoment;
                    if (hasFaultSlip) acc.tracers.faultSlipMoment += tr.faultSlipMoment;
                    if (hasCraton) acc.tracers.cratonMoment += tr.cratonMoment;
                    if (hasAltered) {
                        acc.tracers.shallowWater += tr.shallowWater;
                        acc.tracers.buriedWater += tr.buriedWater;
                    }
                    if (hasMelt) {
                        for (size_t m = 0; m < 3; ++m) {
                            acc.tracers.meltEnthalpy[m] += tr.meltEnthalpy[m];
                            acc.tracers.meltWater[m] += tr.meltWater[m];
                        }
                    }
                    if constexpr (WithExchange) {
                        const ColumnState& dState = ws.state[donor];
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

                collectPart(idx, ws.remaining[idx], ws.remTracers[idx]);
                const uint8_t deg = mesh.degree[idx];
                const auto& cEdges = mesh.cellEdges[idx];
                for (int k = 0; k < deg; ++k) {
                    const size_t e = size_t(cEdges[k]);
                    const Sweep& sw = ws.sweeps[e];
                    if (sw.area > 0.0 && sw.donor != i) {
                        const ShippedEdge& se = ws.shippedEdges[e];
                        collectPart(size_t(sw.donor), se.stock, se.tracers);
                    }
                }

                if constexpr (FinalStep) {
                    // Fuse final-substep unpack directly into planet fields, eliminating
                    // ws.nextState/nextDensity/nextDamageVal/nextCratonVal traffic on steps == 1.
                    const double felsic = acc.stock[Felsic];
                    const double basalt = acc.stock[Basalt];
                    planet.felsic[idx] = felsic;
                    planet.basalt[idx] = basalt;
                    planet.sediment[idx] = acc.stock[FelsicSediment];
                    planet.basaltSediment[idx] = acc.stock[BasaltSediment];
                    if (hasLid) planet.solidLid[idx] = float(acc.stock[Lid] * invA);
                    if (hasAltered) planet.alteredCrust[idx] = {acc.tracers.shallowWater, acc.tracers.buriedWater, acc.stock[Residue]};
                    planet.crustAge[idx] = basalt > 0.0 ? float(acc.tracers.ageMoment / basalt) : 0.0f;
                    const double support = hasLid ? acc.stock[Lid] : (felsic + basalt);
                    planet.tectonics.damage[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.damageMoment / support, 0.0, 1.0)) : 0.0f;
                    if (hasFaultSlip) {
                        planet.tectonics.faultPlasticSlipM[idx] = support > 0.0
                            ? float(std::clamp(acc.tracers.faultSlipMoment / support, 0.0, 1.0) * SlabFaultWeakeningSlipM)
                            : 0.0f;
                    }
                    if (hasCraton) {
                        planet.cratonKeel[idx] = support > 0.0
                            ? float(std::clamp(acc.tracers.cratonMoment / support, 0.0, 1.0)) : 0.0f;
                    }
                    if (hasMelt) {
                        auto& magma = planet.magmaticCrust[idx];
                        magma.intrusion = {acc.stock[Intrusion], acc.tracers.meltEnthalpy[0], acc.tracers.meltWater[0]};
                        magma.lava = {acc.stock[Lava], acc.tracers.meltEnthalpy[1], acc.tracers.meltWater[1]};
                        magma.felsic = {acc.stock[FelsicMelt], acc.tracers.meltEnthalpy[2], acc.tracers.meltWater[2]};
                    }
                } else {
                    Stocks nextDens{};
                    for (size_t hi = 0; hi < activeHostCount; ++hi) {
                        const size_t h = activeHosts[hi];
                        nextDens[h] = acc.stock[h] * invA;
                    }
                    ws.nextState[idx] = acc;
                    ws.nextDensity[idx] = nextDens;
                    const double nextSup = hasLid ? acc.stock[Lid] : (acc.stock[Felsic] + acc.stock[Basalt]);
                    ws.nextDamageVal[idx] = nextSup > 0.0 ? std::clamp(acc.tracers.damageMoment / nextSup, 0.0, 1.0) : 0.0;
                    ws.nextFaultVal[idx] = (hasFaultSlip && nextSup > 0.0)
                        ? std::clamp(acc.tracers.faultSlipMoment / nextSup, 0.0, 1.0) : 0.0;
                    ws.nextCratonVal[idx] = (hasCraton && nextSup > 0.0)
                        ? std::clamp(acc.tracers.cratonMoment / nextSup, 0.0, 1.0) : 0.0;
                }
                if constexpr (WithExchange) ws.nextExchange[idx] = ex;
            }
        });
        if constexpr (WithExchange) planet.landformExchange.swap(ws.nextExchange);
    };

    for (int s = 0; s < steps; ++s) {
        {
            ScopedSphereTimer shipTimer(prof ? &prof->ctShipUs : nullptr);
            forCells(mesh, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    shipColumn(mesh, geometry, i, ws, activeHosts.data(), activeHostCount,
                               hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip);
            });
        }
        const bool isFinal = (s + 1 == steps);
        {
            ScopedSphereTimer gatherTimer(prof ? &prof->ctGatherUs : nullptr);
            if (isFinal) {
                if (hasExchange) gather(std::true_type{}, std::true_type{});
                else gather(std::false_type{}, std::true_type{});
            } else {
                if (hasExchange) gather(std::true_type{}, std::false_type{});
                else gather(std::false_type{}, std::false_type{});
                ws.state.swap(ws.nextState);
                ws.density.swap(ws.nextDensity);
                ws.damageVal.swap(ws.nextDamageVal);
                ws.faultVal.swap(ws.nextFaultVal);
                ws.cratonVal.swap(ws.nextCratonVal);
            }
        }
    }
}

} // namespace derivean::sim
