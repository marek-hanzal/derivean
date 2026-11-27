// Cohesive global Killing-exact viscoplastic thin-shell Stokes solver & mantle feedback (~325 lines).
// Solves ½ Σ A_i |v_i - v_basal_i|² + ½ Σ_e η_e w_e ((v_i - v_j) · t_e)² over tangent fields on S² via
// warm-started 2x2 block-Jacobi PCG and Bercovici shear-weakening plasticity (van Heck & Tackley 2008).
#include "sphere/fn/SpherePlates.hpp"

#include "core/service/Workers.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/SphereMantle.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

struct Vec3f {
    float x, y, z;
};

struct EdgeStiff {
    float tx, ty, tz, k;
};

} // namespace

void projectFeedbackToMantle(const SpherePlanet& planet,
                             std::vector<double>& blanketing,
                             std::vector<double>& slabCooling,
                             std::vector<double>& torque) {
    const SpectralBasis& b = planet.mantle.basis;
    const IcoGrid& grid = *planet.grid;
    const size_t nGrid = size_t(b.nLat) * size_t(b.nLon);
    blanketing.assign(nGrid, 0.0);
    slabCooling.assign(nGrid, 0.0);
    torque.assign(nGrid, 0.0);
    std::vector<double> wSum(nGrid, 0.0);

    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const Vec3 u = grid.centre[i];
        const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
        double lon = std::atan2(u.y, u.x);
        if (lon < 0) lon += 2.0 * std::numbers::pi;
        int j = 0;
        while (j + 1 < b.nLat && b.lat[size_t(j + 1)] > lat) ++j;
        const int ii = int(std::floor(lon / (2.0 * std::numbers::pi) * double(b.nLon))) % b.nLon;
        const size_t idx = size_t(j) * size_t(b.nLon) + size_t(ii);

        const double hf = planet.felsic[i] / grid.area[i];
        const double blanket = std::clamp((hf - 10000.0) / 26000.0, 0.0, 1.0);
        const double conv = std::max(0.0, -double(planet.divergence[i])) * (1.0 - blanket);
        const double slab = std::clamp(conv * 2.5e7, 0.0, 1.0);

        double torqueVal = 0.0;
        const uint8_t deg = grid.degree[i];
        const double eta0 = double(planet.viscosity[i]);
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const Vec3 dr = grid.centre[nb] - u;
            const double dEta = double(planet.viscosity[nb]) - eta0;
            torqueVal += dot(u, cross(dr * dEta, planet.velocity[i]));
        }
        const double w = grid.area[i];
        blanketing[idx] += w * blanket;
        slabCooling[idx] += w * slab;
        torque[idx] += w * std::clamp(torqueVal * 1.0e-14, -1.5e-14, 1.5e-14);
        wSum[idx] += w;
    }
    for (size_t k = 0; k < nGrid; ++k) {
        if (wSum[k] > 0.0) {
            const double inv = 1.0 / wSum[k];
            blanketing[k] *= inv;
            slabCooling[k] *= inv;
            torque[k] *= inv;
        }
    }
}

void solveViscoplasticPlates(SpherePlanet& planet, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int nCells = grid.cells;
    const size_t n = size_t(nCells);
    const size_t nEdges = grid.edges.size();
    const double yieldFactor = planet.mantle.yieldStress;

    // Squared stress-transmission lengths η / γ (m²): 1-cell fault width vs rigid 1,900-3,000 km plates (6-9 plates!).
    const double lMinSq = grid.meanSpacing * grid.meanSpacing;
    constexpr double LOceanSq = 1.90e6 * 1.90e6;  // (1,900 km)² cold rigid oceanic plate
    constexpr double LCratonSq = 3.0e6 * 3.0e6;   // (3,000 km)² stiff continental craton
    const double invMeanArea = 1.0 / lMinSq;

    const auto runPar = [&](const auto& fn) {
        if (workers && nCells >= 4096) workers->parallelFor(nCells, fn, 6144);
        else fn(0, nCells);
    };

    std::vector<Vec3f> basal(n), v(n), e1(n), e2(n);
    std::vector<float> areaN(n);
    std::vector<double> thermalEta(n), epsYield(n);
    runPar([&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            const MantleSample ms = sampleMantleAt(planet.mantle, u);
            basal[i] = {float(ms.velocity.x), float(ms.velocity.y), float(ms.velocity.z)};
            planet.mantleTemp[i] = float(ms.temp);
            areaN[i] = float(grid.area[i] * invMeanArea);
            const double cold = std::clamp(1.0 - double(planet.magmaShare[i]), 0.02, 1.0);
            const double hf = planet.felsic[i] / grid.area[i];
            const double craton = std::clamp((hf - 10000.0) / 18000.0, 0.0, 1.0);
            const double ageStiff = 0.35 + 0.65 * std::clamp(double(planet.crustAge[i]) / (60.0 * Myr), 0.0, 1.0);
            // Hot upwelling mantle plumes thermally weaken overlying lithosphere (enabling supercontinent rifting!).
            const double plumeWeak = std::clamp(1.0 - std::max(0.0, ms.temp - 40.0) / 260.0, 0.35, 1.0);
            thermalEta[i] = lMinSq + (cold * cold) * ((LOceanSq * ageStiff) * (1.0 - craton) + LCratonSq * craton);
            epsYield[i] = yieldFactor * 6.5e-9 * (1.0 + 1.55 * craton) * plumeWeak;
            const Vec3 v0 = length(planet.velocity[i]) <= 1e-12 ? ms.velocity : planet.velocity[i];
            v[i] = {float(v0.x), float(v0.y), float(v0.z)};
            const Vec3 ref = std::abs(u.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
            const Vec3 b1 = normalized(cross(ref, u));
            const Vec3 b2 = cross(u, b1);
            e1[i] = {float(b1.x), float(b1.y), float(b1.z)};
            e2[i] = {float(b2.x), float(b2.y), float(b2.z)};
        }
    });

    // Basal convective strain rate (drives initial plate breakup & supercontinent rifting over hot plumes).
    std::vector<double> epsBasal(n, 0.0);
    runPar([&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            double s2 = 0.0;
            const uint8_t deg = grid.degree[i];
            const Vec3f bi = basal[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const Vec3f bn = basal[size_t(grid.neighbors[i][k])];
                const double dv = (double(bn.x - bi.x) * e.normal.x + double(bn.y - bi.y) * e.normal.y + double(bn.z - bi.z) * e.normal.z);
                const double rate = dv / std::max(1e3, e.distance);
                s2 += rate * rate;
            }
            epsBasal[i] = std::sqrt(2.0 * s2 / std::max<uint8_t>(1, deg));
        }
    });

    std::vector<double> eta(n, lMinSq);
    std::vector<EdgeStiff> eStiff(nEdges);
    std::vector<float> invM00(n), invM01(n), invM11(n);
    std::vector<Vec3f> r(n), z(n), p(n), Ap(n);

    // Warm-started outer Picard viscoplasticity iterations with Bercovici shear-weakening (p = 3).
    const int picardIters = (planet.time > 0.0) ? 2 : 3;
    for (int picard = 0; picard < picardIters; ++picard) {
        const double basalAssist = (picard == 0) ? 0.48 : 0.20;
        runPar([&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                double s2 = 0.0;
                const uint8_t deg = grid.degree[i];
                const Vec3f vi = v[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                    const Vec3f vn = v[size_t(grid.neighbors[i][k])];
                    const double dv = (double(vn.x - vi.x) * e.normal.x + double(vn.y - vi.y) * e.normal.y + double(vn.z - vi.z) * e.normal.z);
                    const double rate = dv / std::max(1e3, e.distance);
                    s2 += rate * rate;
                }
                const double epsVel = std::sqrt(2.0 * s2 / std::max<uint8_t>(1, deg));
                planet.strainRate[i] = float(epsVel);
                const double epsDrive = std::max(epsVel, basalAssist * epsBasal[i]);
                const double ratio = epsDrive / std::max(1e-11, epsYield[i]);
                const double weaken = 1.0 / (1.0 + ratio * ratio * ratio);
                const double etaTarget = lMinSq + (thermalEta[i] - lMinSq) * weaken;
                const double etaPrev = std::clamp(double(planet.viscosity[i]) * lMinSq, lMinSq, LCratonSq);
                eta[i] = (picard == 0 && planet.time > 0.0) ? (0.30 * etaPrev + 0.70 * etaTarget) : etaTarget;
                planet.viscosity[i] = float(eta[i] / lMinSq);
            }
        });

        // Pack 16-byte cache-friendly edge stiffnesses k_e = [2 η_l η_r / (η_l + η_r)] * w_e / meanArea.
        for (size_t eIdx = 0; eIdx < nEdges; ++eIdx) {
            const IcoEdge& e = grid.edges[eIdx];
            const double el = eta[size_t(e.left)], er = eta[size_t(e.right)];
            const float k = float(((2.0 * el * er) / (el + er)) * e.weight * invMeanArea);
            eStiff[eIdx] = {float(e.normal.x), float(e.normal.y), float(e.normal.z), k};
        }

        // Exact 2x2 tangent-plane block-Jacobi preconditioner (inverts anisotropic fault stiffness cleanly!).
        runPar([&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                double m00 = areaN[i], m01 = 0.0, m11 = areaN[i];
                const Vec3f b1 = e1[i], b2 = e2[i];
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const EdgeStiff& es = eStiff[size_t(grid.cellEdges[i][k])];
                    const double t1 = double(es.tx) * b1.x + double(es.ty) * b1.y + double(es.tz) * b1.z;
                    const double t2 = double(es.tx) * b2.x + double(es.ty) * b2.y + double(es.tz) * b2.z;
                    m00 += double(es.k) * t1 * t1;
                    m01 += double(es.k) * t1 * t2;
                    m11 += double(es.k) * t2 * t2;
                }
                const double invDet = 1.0 / std::max(1e-24, m00 * m11 - m01 * m01);
                invM00[i] = float(m11 * invDet);
                invM01[i] = float(-m01 * invDet);
                invM11[i] = float(m00 * invDet);
            }
        });

        const auto applyPrecond = [&](size_t i, Vec3f vec) -> Vec3f {
            const Vec3f b1 = e1[i], b2 = e2[i];
            const float v1 = vec.x * b1.x + vec.y * b1.y + vec.z * b1.z;
            const float v2 = vec.x * b2.x + vec.y * b2.y + vec.z * b2.z;
            const float c1 = invM00[i] * v1 + invM01[i] * v2;
            const float c2 = invM01[i] * v1 + invM11[i] * v2;
            return {b1.x * c1 + b2.x * c2, b1.y * c1 + b2.y * c2, b1.z * c1 + b2.z * c2};
        };

        // Exact Killing-invariant SPD operator: (A x)_i = P_i [ a_i x_i + Σ_k k_e ((x_i - x_nb) · t_e) t_e ].
        const auto applyA = [&](const std::vector<Vec3f>& x, std::vector<Vec3f>& out) {
            runPar([&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const size_t i = size_t(c);
                    const Vec3f xi = x[i];
                    const float ai = areaN[i];
                    float ax = xi.x * ai, ay = xi.y * ai, az = xi.z * ai;
                    const uint8_t deg = grid.degree[i];
                    const auto& nbs = grid.neighbors[i];
                    const auto& eds = grid.cellEdges[i];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const EdgeStiff& es = eStiff[size_t(eds[k])];
                        const Vec3f xn = x[size_t(nbs[k])];
                        const float s = es.k * ((xi.x - xn.x) * es.tx + (xi.y - xn.y) * es.ty + (xi.z - xn.z) * es.tz);
                        ax += es.tx * s;
                        ay += es.ty * s;
                        az += es.tz * s;
                    }
                    const Vec3 u = grid.centre[i];
                    const float ux = float(u.x), uy = float(u.y), uz = float(u.z);
                    const float d = ax * ux + ay * uy + az * uz;
                    out[i] = {ax - ux * d, ay - uy * d, az - uz * d};
                }
            });
        };

        // Initial residual r = b - A v, z = M^{-1} r, p = z.
        applyA(v, Ap);
        double rz = 0.0, bNorm2 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const float ai = areaN[i];
            const float bx = basal[i].x * ai, by = basal[i].y * ai, bz = basal[i].z * ai;
            bNorm2 += double(bx) * bx + double(by) * by + double(bz) * bz;
            r[i] = {bx - Ap[i].x, by - Ap[i].y, bz - Ap[i].z};
            z[i] = applyPrecond(i, r[i]);
            p[i] = z[i];
            rz += double(r[i].x) * z[i].x + double(r[i].y) * z[i].y + double(r[i].z) * z[i].z;
        }
        if (bNorm2 <= 1e-30 || rz <= 1e-30) continue;

        // Warm-started block-Jacobi PCG solves global rigid-plate Euler torque balance cleanly!
        const int maxCg = (picard == picardIters - 1) ? 18 : 14;
        for (int cg = 0; cg < maxCg; ++cg) {
            applyA(p, Ap);
            double pAp = 0.0;
            for (size_t i = 0; i < n; ++i) {
                pAp += double(p[i].x) * Ap[i].x + double(p[i].y) * Ap[i].y + double(p[i].z) * Ap[i].z;
            }
            if (pAp <= 1e-30) break;
            const float alpha = float(rz / pAp);
            double rzNext = 0.0, rNorm2 = 0.0;
            for (size_t i = 0; i < n; ++i) {
                v[i].x += p[i].x * alpha;
                v[i].y += p[i].y * alpha;
                v[i].z += p[i].z * alpha;
                r[i].x -= Ap[i].x * alpha;
                r[i].y -= Ap[i].y * alpha;
                r[i].z -= Ap[i].z * alpha;
                rNorm2 += double(r[i].x) * r[i].x + double(r[i].y) * r[i].y + double(r[i].z) * r[i].z;
                z[i] = applyPrecond(i, r[i]);
                rzNext += double(r[i].x) * z[i].x + double(r[i].y) * z[i].y + double(r[i].z) * z[i].z;
            }
            if (rNorm2 <= 3e-5 * bNorm2 || rzNext <= 1e-30) break;
            const float beta = float(rzNext / rz);
            for (size_t i = 0; i < n; ++i) {
                p[i].x = z[i].x + p[i].x * beta;
                p[i].y = z[i].y + p[i].y * beta;
                p[i].z = z[i].z + p[i].z * beta;
            }
            rz = rzNext;
        }
    }

    // Store strictly tangent double velocity and exact final Killing-invariant strain rate.
    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = grid.centre[i];
        const Vec3 vi{double(v[i].x), double(v[i].y), double(v[i].z)};
        planet.velocity[i] = vi - u * dot(vi, u);
    }
    runPar([&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            double s2 = 0.0;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double rate = dot(planet.velocity[nb] - planet.velocity[i], e.normal) / std::max(1e3, e.distance);
                s2 += rate * rate;
            }
            planet.strainRate[i] = float(std::sqrt(2.0 * s2 / std::max<uint8_t>(1, deg)));
        }
    });

    // Emergent finite-volume divergence ∇·v = (1/A_c) Σ_e l_e (v_avg · n_e) on every cell.
    planet.divergence.assign(n, 0.0f);
    for (const IcoEdge& e : grid.edges) {
        const size_t il = size_t(e.left), ir = size_t(e.right);
        const Vec3 vAvg = (planet.velocity[il] + planet.velocity[ir]) * 0.5;
        const double flux = dot(vAvg, e.normal) * e.length;
        planet.divergence[il] += float(flux / grid.area[il]);
        planet.divergence[ir] -= float(flux / grid.area[ir]);
    }
}

} // namespace derivean::sim
