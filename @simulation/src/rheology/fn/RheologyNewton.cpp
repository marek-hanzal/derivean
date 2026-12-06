// Jacobian-Free Newton-Krylov (GMRES + Krylov Levenberg-Marquardt trust-region) fallback for stiff
// non-associated viscoplastic limit cycles (Knoll & Keyes 2004; Eisenstat & Walker 1996; Saad & Schultz 1986).
#include "rheology/fn/LidMomentumInternal.hpp"
#include "rheology/fn/RheologyInternal.hpp"
#include "rheology/fn/RheologyKrylov.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::rheology {

bool runNewtonGmresFallback(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                            const LidMomentumForcing& forcing, core::Workers* workers,
                            core::Workers* workPool, RheologyWorkspace& ws,
                            double& bestError, bool& hasSavedBest) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    const int blocks = lidBlockCount(n);
    auto& lidWs = *ws.lidWs;
    const double* fabricPtr = ws.fabricYieldScale.size() == nSize ? ws.fabricYieldScale.data() : nullptr;

    std::vector<double> x(nSize, 0.0), f(nSize, 0.0), xTrial(nSize, 0.0), fTrial(nSize, 0.0), dx(nSize, 0.0);
    std::vector<double> resWeight(nSize, 1.0);
    std::vector<uint8_t> active(nSize, 0);
    std::vector<double> blockPartial(std::size_t(blocks), 0.0);
    if (hasSavedBest && ws.bestLengths.size() == nSize) {
        lidWs.tangentVelocity = lidWs.bestTangentVelocity;
        ws.rates = ws.bestRates;
        ws.lengthSquared = ws.bestLengths;
    }
    for (int i = 0; i < n; ++i) {
        const std::size_t idx = std::size_t(i);
        if (ws.cachedLid[idx] > 0.0 && ws.lengthSquared[idx] > 0.0) {
            active[idx] = 1;
            x[idx] = core::approx::log(ws.lengthSquared[idx]);
        }
    }

    profile::StepProfile* prof = profile::activeProfile();
    const auto evalResidual = [&](const std::vector<double>& xIn, std::vector<double>& fOut,
                                  double& errOut, double tolScale, bool rebuildMg) {
        if (prof) prof->picardPasses.fetch_add(1, std::memory_order_relaxed);
        forRheologyCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::size_t idx = std::size_t(i);
                ws.lengthSquared[idx] = active[idx] ? core::approx::exp(std::clamp(xIn[idx], -100.0, 100.0)) : 0.0;
            }
        });
        int cgIters = 0;
        solveLidMomentumPrepared(grid, ws.lengthSquared, ctx.lid.velocity, workers, ws.rates,
                                 geometry, forcing, lidWs, {tolScale, rebuildMg, true, false, &cgIters, false});
        forRheologyCells(n, workers, [&](int begin, int end) {
            computeLidLengthSquaredBatch(begin, end, ws.cachedLid.data(), ws.rates.data(),
                                         ws.strengthMeta.data(), ws.strengthLayers.data(),
                                         ws.updated.data(), fabricPtr);
        });
        errOut = lidMomentumForceErrorPrepared(grid, ws.updated, ctx.lid.velocity, workers,
                                               geometry, forcing, lidWs, true);
        forLidBlocks(n, workPool, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t idx = std::size_t(i);
                const double fv = (active[idx] && ws.updated[idx] > 0.0)
                    ? (core::approx::log(ws.updated[idx]) - xIn[idx]) : 0.0;
                fOut[idx] = fv;
                const double wf = resWeight[idx] * fv;
                sumSq += wf * wf;
            }
            blockPartial[std::size_t(block)] = sumSq;
        });
        double total = 0.0; for (double v : blockPartial) total += v; return std::sqrt(total);
    };

    const auto commitConverged = [&](double err) {
        ws.lengthSquared.swap(ws.updated);
        ctx.lastForceError = err;
        ctx.lastSolveConverged = true;
        return true;
    };
    const auto recordBest = [&](double err) {
        if (err < bestError) {
            bestError = err;
            saveLidBestPicardState(lidWs, ws.rates, ws.bestRates, ws.updated, ws.bestLengths, workPool);
            hasSavedBest = true;
        }
    };

    constexpr int MaxNewtonIters = 12;
    constexpr int MaxGmres = 32;
    double curErr = std::numeric_limits<double>::infinity();
    double fNorm = evalResidual(x, f, curErr, bestError < 10.0 ? 5.0e-5 : 5.0e-4, true);
    if (curErr <= 1.0) return commitConverged(curErr);
    recordBest(curErr);
    double errRef = std::min(curErr, bestError), fNormRef = fNorm;
    int stalledIters = 0;

    std::vector<std::vector<double>> krylovV(MaxGmres + 1, std::vector<double>(nSize, 0.0));
    std::vector<double> wVec(nSize, 0.0);
    std::vector<TangentVector> uBase(nSize);

    for (int newton = 0; newton < MaxNewtonIters; ++newton) {
        if (!(fNorm > 1.0e-12) || !std::isfinite(fNorm)) break;
        std::copy(lidWs.tangentVelocity.begin(), lidWs.tangentVelocity.end(), uBase.begin());

        // Freeze left force-residual weight D_i = sqrt(1 + min(1e4, cellErrorSq[i])) per Newton step
        // so GMRES prioritizes stiff cells driving L_inf forceErr while keeping D*F = 0 exact.
        const auto cellErrSq = lidCellErrorSquared(lidWs);
        const bool hasCellErr = int(cellErrSq.size()) == n;
        forLidBlocks(n, workPool, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t idx = std::size_t(i);
                const double w = hasCellErr ? std::sqrt(1.0 + std::min(1.0e4, double(cellErrSq[idx]))) : 1.0;
                resWeight[idx] = w;
                const double wf = w * f[idx];
                sumSq += wf * wf;
            }
            blockPartial[std::size_t(block)] = sumSq;
        });
        double wTotal = 0.0; for (double v : blockPartial) wTotal += v;
        fNorm = std::sqrt(wTotal);
        if (!(fNorm > 1.0e-12) || !std::isfinite(fNorm)) break;

        const double invBeta = 1.0 / fNorm;
        forRheologyCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i)
                krylovV[0][std::size_t(i)] = -resWeight[std::size_t(i)] * f[std::size_t(i)] * invBeta;
        });

        std::array<std::array<double, MaxGmres>, MaxGmres + 1> H{};
        std::array<double, MaxGmres + 1> g{};
        std::array<double, MaxGmres> cs{}, sn{};
        g[0] = fNorm;
        const double linearTol = curErr < 10.0 ? 5.0e-5 : 5.0e-4;
        const double epsBase = curErr < 10.0 ? 5.0e-4 : 1.0e-3;
        const double gmresTarget = (curErr < 5.0 ? 0.02 : 0.08) * fNorm;
        int m = 0;
        for (int j = 0; j < MaxGmres; ++j) {
            const auto& vj = krylovV[std::size_t(j)];
            forRheologyCells(n, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i) dx[std::size_t(i)] = vj[std::size_t(i)] / resWeight[std::size_t(i)];
            });
            const double pMax = krylovMaxAbs(n, workPool, dx, blockPartial);
            if (!(pMax > 0.0)) break;
            const double eps = std::min(epsBase / pMax, 1.0e-2);
            forRheologyCells(n, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    xTrial[std::size_t(i)] = x[std::size_t(i)] + eps * dx[std::size_t(i)];
            });
            std::copy(uBase.begin(), uBase.end(), lidWs.tangentVelocity.begin());
            double pertErr = 0.0;
            evalResidual(xTrial, fTrial, pertErr, linearTol, false);
            const double invEps = 1.0 / eps;
            forRheologyCells(n, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    wVec[std::size_t(i)] = resWeight[std::size_t(i)] * (fTrial[std::size_t(i)] - f[std::size_t(i)]) * invEps;
            });
            const double hNext = orthogonalizeKrylovColumn(n, j, workers, workPool, wVec, krylovV, H, blockPartial);
            if (!applyGivensColumn(j, hNext, H, g, cs, sn)) break;
            m = j + 1;
            if (std::abs(g[std::size_t(m)]) <= gmresTarget || hNext <= 1.0e-14) break;
        }
        if (m == 0) break;

        double rTrace = 0.0;
        for (int i = 0; i < m; ++i)
            for (int k = i; k < m; ++k) rTrace += H[std::size_t(i)][std::size_t(k)] * H[std::size_t(i)][std::size_t(k)];
        const double rScaleSq = std::max(1.0e-12, rTrace / double(m));

        bool accepted = false;
        double bestTrialNorm = std::numeric_limits<double>::infinity();
        std::vector<double> bestTrialX;

        // Pure Newton (mu=0) with Armijo backtracking, then Krylov Levenberg-Marquardt trust-region steps.
        struct TrialSpec { double muFrac; double alpha; };
        constexpr std::array<TrialSpec, 8> Trials{{
            {0.0, 1.0}, {0.0, 0.5}, {0.0, 0.25}, {0.0, 0.125},
            {1.0e-3, 1.0}, {1.0e-2, 1.0}, {5.0e-2, 1.0}, {0.25, 1.0}
        }};
        std::array<double, MaxGmres> y{};
        double lastMu = -1.0;
        for (const auto& [muFrac, alpha] : Trials) {
            if (muFrac != lastMu) {
                if (!solveHessenbergTrustRegion(m, H, g, muFrac * rScaleSq, y)) continue;
                lastMu = muFrac;
                dx.assign(nSize, 0.0);
                for (int j = 0; j < m; ++j) {
                    const double yj = y[std::size_t(j)];
                    const auto& vj = krylovV[std::size_t(j)];
                    forRheologyCells(n, workers, [&](int begin, int end) {
                        for (int k = begin; k < end; ++k) dx[std::size_t(k)] += yj * vj[std::size_t(k)];
                    });
                }
                forRheologyCells(n, workers, [&](int begin, int end) {
                    for (int k = begin; k < end; ++k) dx[std::size_t(k)] /= resWeight[std::size_t(k)];
                });
            }
            const double maxStep = krylovMaxAbs(n, workPool, dx, blockPartial);
            const double s = alpha * (maxStep > 2.5 ? (2.5 / maxStep) : 1.0);
            forRheologyCells(n, workers, [&](int begin, int end) {
                for (int k = begin; k < end; ++k) xTrial[std::size_t(k)] = x[std::size_t(k)] + s * dx[std::size_t(k)];
            });
            std::copy(uBase.begin(), uBase.end(), lidWs.tangentVelocity.begin());
            double errTrial = 0.0;
            const double normTrial = evalResidual(xTrial, fTrial, errTrial, linearTol, muFrac == 0.0 && alpha == 1.0);
            if (errTrial <= 1.0) return commitConverged(errTrial);
            recordBest(errTrial);
            if (normTrial < bestTrialNorm) {
                bestTrialNorm = normTrial;
                bestTrialX = xTrial;
            }
            if (normTrial < (1.0 - 1.0e-4 * alpha) * fNorm || errTrial < 0.85 * curErr) {
                x.swap(xTrial);
                f.swap(fTrial);
                fNorm = normTrial;
                curErr = errTrial;
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            if (bestTrialX.empty()) break;
            x.swap(bestTrialX);
            std::copy(uBase.begin(), uBase.end(), lidWs.tangentVelocity.begin());
            fNorm = evalResidual(x, f, curErr, linearTol, true);
            if (curErr <= 1.0) return commitConverged(curErr);
            recordBest(curErr);
        }
        // Early-bail stalled Newton cycles so the outer step controller halves dt and converges fast.
        const double stepErr = std::min(curErr, bestError);
        const bool errProgress = (stepErr <= 1.25) ? (stepErr < errRef) : (stepErr <= 0.94 * errRef);
        const bool normProgress = fNorm <= 0.75 * fNormRef;
        if (errProgress) errRef = stepErr;
        if (normProgress) fNormRef = fNorm;
        if (errProgress || normProgress) stalledIters = 0;
        else if (++stalledIters >= (stepErr > 1.5 ? 2 : 3)) break;
    }
    return false;
}

} // namespace derivean::rheology
