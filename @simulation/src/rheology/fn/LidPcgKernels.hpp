#pragma once

#include "rheology/fn/LidBlockOps.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::rheology {

inline double lidApplyRowRange(int first, int last, const LidRow* __restrict rowPtr,
                               const std::array<int32_t, 6>* __restrict nbrPtr,
                               const TangentVector* __restrict uPtr,
                               TangentVector* __restrict appPtr) {
    double q = 0.0;
    int i = first;
    for (; i + 2 <= last; i += 2) {
        TangentVector v0, v1;
        applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], uPtr, i, i + 1, v0, v1);
        appPtr[i] = v0;
        appPtr[i + 1] = v1;
        q += dot(uPtr[i], v0);
        q += dot(uPtr[i + 1], v1);
    }
    for (; i < last; ++i) {
        const TangentVector value = applyLidRow(rowPtr[i], nbrPtr[i], uPtr, i);
        appPtr[i] = value;
        q += dot(uPtr[i], value);
    }
    return q;
}

inline double lidApplyResidualRange(int first, int last, const LidRow* __restrict rowPtr,
                                    const std::array<int32_t, 6>* __restrict nbrPtr,
                                    const TangentVector* __restrict rhsPtr,
                                    const TangentVector* __restrict velPtr,
                                    const double* __restrict invAreaPtr,
                                    TangentVector* __restrict resPtr,
                                    bool fuseStep1,
                                    const ColBlock2x2F32* __restrict invDiagF32Ptr,
                                    TangentVectorF32* __restrict mgBPtr,
                                    TangentVectorF32* __restrict mgStep1Ptr,
                                    float fineStep1Omega) {
    double peak = 0.0;
    int i = first;
    for (; i + 2 <= last; i += 2) {
        TangentVector v0, v1;
        applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], velPtr, i, i + 1, v0, v1);
        const TangentVector r0 = rhsPtr[i] - v0;
        const TangentVector r1 = rhsPtr[i + 1] - v1;
        resPtr[i] = r0;
        resPtr[i + 1] = r1;
        if (fuseStep1) {
            const TangentVectorF32 b0{float(r0.x), float(r0.y)};
            const TangentVectorF32 b1{float(r1.x), float(r1.y)};
            mgBPtr[i] = b0;
            mgBPtr[i + 1] = b1;
            mgStep1Ptr[i] = invDiagF32Ptr[i].apply(b0) * fineStep1Omega;
            mgStep1Ptr[i + 1] = invDiagF32Ptr[i + 1].apply(b1) * fineStep1Omega;
        }
        const double ia0 = invAreaPtr[i], ia1 = invAreaPtr[i + 1];
        const double sq0 = dot(r0, r0) * ia0 * ia0;
        const double sq1 = dot(r1, r1) * ia1 * ia1;
        peak = std::isfinite(sq0) ? std::max(peak, sq0) : std::numeric_limits<double>::infinity();
        peak = std::isfinite(sq1) ? std::max(peak, sq1) : std::numeric_limits<double>::infinity();
    }
    for (; i < last; ++i) {
        const TangentVector r = rhsPtr[i] - applyLidRow(rowPtr[i], nbrPtr[i], velPtr, i);
        resPtr[i] = r;
        if (fuseStep1) {
            const TangentVectorF32 bi{float(r.x), float(r.y)};
            mgBPtr[i] = bi;
            mgStep1Ptr[i] = invDiagF32Ptr[i].apply(bi) * fineStep1Omega;
        }
        const double invA = invAreaPtr[i];
        const double resSq = dot(r, r) * invA * invA;
        peak = std::isfinite(resSq) ? std::max(peak, resSq) : std::numeric_limits<double>::infinity();
    }
    return peak;
}

inline double lidDiagPrecondRange(int first, int last, const LidRow* __restrict rowPtr,
                                  const TangentVector* __restrict rIn,
                                  TangentVector* __restrict zOut) {
    double q = 0.0;
    for (int i = first; i < last; ++i) {
        const ColBlock2x2& d = rowPtr[i].diag;
        const Block2x2 invD = invertBlock({d.c0x, d.c1x, d.c0y, d.c1y});
        const TangentVector zi = invD.apply(rIn[i]);
        zOut[i] = zi;
        q += dot(rIn[i], zi);
    }
    return q;
}

inline double lidStepVelocityResidualRange(int first, int last, double step,
                                           TangentVector* __restrict velPtr,
                                           const TangentVector* __restrict dirPtr,
                                           TangentVector* __restrict resPtr,
                                           const TangentVector* __restrict appPtr,
                                           const double* __restrict invAreaPtr,
                                           bool loopFuse,
                                           const ColBlock2x2F32* __restrict invDiagF32Ptr,
                                           TangentVectorF32* __restrict mgBPtr,
                                           TangentVectorF32* __restrict mgStep1Ptr,
                                           float fineStep1Omega) {
    double peak = 0.0;
    for (int i = first; i < last; ++i) {
        velPtr[i] = velPtr[i] + dirPtr[i] * step;
        const auto r = resPtr[i] - appPtr[i] * step;
        resPtr[i] = r;
        if (loopFuse) {
            const TangentVectorF32 bi{float(r.x), float(r.y)};
            mgBPtr[i] = bi;
            mgStep1Ptr[i] = invDiagF32Ptr[i].apply(bi) * fineStep1Omega;
        }
        const double invA = invAreaPtr[i];
        const double resSq = dot(r, r) * invA * invA;
        peak = std::isfinite(resSq) ? std::max(peak, resSq) : std::numeric_limits<double>::infinity();
    }
    return peak;
}

} // namespace derivean::rheology
