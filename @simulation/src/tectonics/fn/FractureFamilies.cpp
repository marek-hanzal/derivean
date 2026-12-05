#include "tectonics/fn/GeologicalMemory.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {
namespace {

// Angular clustering threshold preserving orthogonal and conjugate 3D fracture/joint sets (Pollard & Aydin 1988).
// Two families merge only when their unoriented 3D plane normals agree within 25 deg:
//   n = cos(dip) * u + sin(dip) * dipAzimuthSign * (u x strikeAxis),  |dot(nA, nB)| >= cos(25 deg).
constexpr double CosMergePlaneAngle = 0.9063077870366499; // cos(25 deg)
constexpr double HalfPi = 0.5 * std::numbers::pi;

geometry::Vec3 projectUnitTangent(geometry::Vec3 v, geometry::Vec3 normal) {
    const geometry::Vec3 t = v - normal * dot(v, normal);
    const double len = length(t);
    return len > 1.0e-12 ? t * (1.0 / len) : geometry::Vec3{};
}

geometry::Vec3 planeNormal3D(geometry::Vec3 u, geometry::Vec3 strikeAxis, float dipRad, float dipAzimuthSign) {
    const double dip = std::clamp(double(dipRad), 0.0, HalfPi);
    double s = 0.0, c = 1.0;
    core::exact::sincos(dip, s, c);
    const double sgn = dipAzimuthSign >= 0.0f ? 1.0 : -1.0;
    const geometry::Vec3 dipDir = cross(u, strikeAxis) * sgn;
    return normalized(u * c + dipDir * s);
}

void sortFamiliesDeterministic(std::array<StructuralFamily, MaxStructuralFamilies>& fams,
                               std::array<double, MaxStructuralFamilies>& weights,
                               uint8_t count) {
    for (std::size_t i = 1; i < count; ++i) {
        const StructuralFamily keyFam = fams[i];
        const double keyW = weights[i];
        std::size_t j = i;
        while (j > 0) {
            const bool better = keyW > weights[j - 1]
                || (keyW == weights[j - 1] && uint8_t(keyFam.kind) < uint8_t(fams[j - 1].kind))
                || (keyW == weights[j - 1] && keyFam.kind == fams[j - 1].kind && keyFam.dipRad < fams[j - 1].dipRad);
            if (!better) break;
            fams[j] = fams[j - 1];
            weights[j] = weights[j - 1];
            --j;
        }
        fams[j] = keyFam;
        weights[j] = keyW;
    }
}

void blendFamilyInto(StructuralFamily& dst, double& dstW,
                     const StructuralFamily& src, double srcW,
                     geometry::Vec3 targetNormal, geometry::Vec3 srcStrike,
                     bool saturatingUnion) {
    const double wSum = dstW + srcW;
    if (!(wSum > 0.0)) return;
    geometry::Vec3 alignedStrike = srcStrike;
    float alignedDipSign = src.dipAzimuthSign >= 0.0f ? 1.0f : -1.0f;
    if (dot(dst.strikeAxis, alignedStrike) < 0.0) {
        alignedStrike = -alignedStrike;
        alignedDipSign = -alignedDipSign;
    }
    const geometry::Vec3 sumStrike = dst.strikeAxis * dstW + alignedStrike * srcW;
    const geometry::Vec3 unitStrike = projectUnitTangent(sumStrike, targetNormal);
    if (length(unitStrike) > 0.5) dst.strikeAxis = unitStrike;

    const double invW = 1.0 / wSum;
    dst.dipRad = float(std::clamp((double(dst.dipRad) * dstW + double(src.dipRad) * srcW) * invW, 0.0, HalfPi));
    const double signBlend = double(dst.dipAzimuthSign >= 0.0f ? 1.0f : -1.0f) * dstW + double(alignedDipSign) * srcW;
    dst.dipAzimuthSign = signBlend >= 0.0 ? 1.0f : -1.0f;
    dst.spacingM = float(std::max(0.05, (double(dst.spacingM) * dstW + double(src.spacingM) * srcW) * invW));
    dst.continuity = float(std::clamp((double(dst.continuity) * dstW + double(src.continuity) * srcW) * invW, 0.0, 1.0));
    dst.competenceContrast = float(std::clamp(
        (double(dst.competenceContrast) * dstW + double(src.competenceContrast) * srcW) * invW, 0.0, 1.0));
    dst.phaseAgeYears = float((double(dst.phaseAgeYears) * dstW + double(src.phaseAgeYears) * srcW) * invW);
    if (srcW > dstW) dst.kind = src.kind;
    if (saturatingUnion) {
        const double a = std::clamp(dstW, 0.0, 1.0);
        const double b = std::clamp(srcW, 0.0, 1.0);
        dstW = a + b - a * b;
    } else {
        dstW = wSum;
    }
}

void mergeFamilyImpl(std::array<StructuralFamily, MaxStructuralFamilies>& dst,
                     std::array<double, MaxStructuralFamilies>& dstWeight,
                     uint8_t& dstCount,
                     geometry::Vec3 targetNormal,
                     const StructuralFamily& src,
                     double srcWeight,
                     bool saturatingUnion,
                     std::array<geometry::Vec3, MaxStructuralFamilies>* dstNormals = nullptr,
                     uint8_t* cachedNormalCount = nullptr) {
    if (!(srcWeight > 0.0)) return;
    const geometry::Vec3 srcStrike = projectUnitTangent(src.strikeAxis, targetNormal);
    if (length(srcStrike) < 0.5) return;
    const geometry::Vec3 nSrc = planeNormal3D(targetNormal, srcStrike, src.dipRad, src.dipAzimuthSign);
    if (dstNormals && cachedNormalCount) {
        while (*cachedNormalCount < dstCount) {
            const auto& d = dst[*cachedNormalCount];
            (*dstNormals)[*cachedNormalCount] = planeNormal3D(targetNormal, d.strikeAxis, d.dipRad, d.dipAzimuthSign);
            ++(*cachedNormalCount);
        }
    }

    int bestMatch = -1;
    double bestAlign = CosMergePlaneAngle;
    for (int i = 0; i < int(dstCount); ++i) {
        const auto& d = dst[std::size_t(i)];
        const bool kindCompatible = d.kind == src.kind
            || ((d.kind == StructuralFamilyKind::Foliation || d.kind == StructuralFamilyKind::ShearZone)
                && (src.kind == StructuralFamilyKind::Foliation || src.kind == StructuralFamilyKind::ShearZone));
        if (!kindCompatible) continue;
        const geometry::Vec3 nDst = dstNormals ? (*dstNormals)[std::size_t(i)]
            : planeNormal3D(targetNormal, d.strikeAxis, d.dipRad, d.dipAzimuthSign);
        const double align3D = std::abs(dot(nDst, nSrc));
        if (align3D >= bestAlign) { bestAlign = align3D; bestMatch = i; }
    }

    if (bestMatch >= 0) {
        auto& dm = dst[std::size_t(bestMatch)];
        blendFamilyInto(dm, dstWeight[std::size_t(bestMatch)], src, srcWeight, targetNormal, srcStrike, saturatingUnion);
        if (dstNormals) (*dstNormals)[std::size_t(bestMatch)] = planeNormal3D(targetNormal, dm.strikeAxis, dm.dipRad, dm.dipAzimuthSign);
        return;
    }

    StructuralFamily clean = src;
    clean.strikeAxis = srcStrike;
    clean.dipRad = float(std::clamp(double(src.dipRad), 0.0, HalfPi));
    clean.dipAzimuthSign = src.dipAzimuthSign >= 0.0f ? 1.0f : -1.0f;
    clean.spacingM = float(std::max(0.05, double(src.spacingM)));
    clean.continuity = float(std::clamp(double(src.continuity), 0.0, 1.0));
    clean.competenceContrast = float(std::clamp(double(src.competenceContrast), 0.0, 1.0));

    if (dstCount < MaxStructuralFamilies) {
        const std::size_t slot = dstCount++;
        dst[slot] = clean; dstWeight[slot] = srcWeight;
        if (dstNormals && cachedNormalCount) { (*dstNormals)[slot] = nSrc; *cachedNormalCount = dstCount; }
        return;
    }
    std::size_t minSlot = 0;
    for (std::size_t i = 1; i < MaxStructuralFamilies; ++i)
        if (dstWeight[i] < dstWeight[minSlot]) minSlot = i;
    if (srcWeight > dstWeight[minSlot]) {
        dst[minSlot] = clean; dstWeight[minSlot] = srcWeight;
        if (dstNormals) (*dstNormals)[minSlot] = nSrc;
    }
}

} // namespace

float andersonDipForBoundary(BoundaryClass boundary) {
    // Anderson (1951) fault mechanics: ~30 deg thrust, ~60 deg normal, ~88 deg strike-slip.
    switch (boundary) {
    case BoundaryClass::Suture: case BoundaryClass::ActiveTrench: return float(30.0 * std::numbers::pi / 180.0);
    case BoundaryClass::Rift: case BoundaryClass::PassiveMargin: case BoundaryClass::PullApart: return float(60.0 * std::numbers::pi / 180.0);
    case BoundaryClass::Transform: return float(88.0 * std::numbers::pi / 180.0);
    case BoundaryClass::None: break;
    }
    return float(45.0 * std::numbers::pi / 180.0);
}

geometry::Vec3 parallelTransportTangentS2(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to) {
    const double denom = 1.0 + dot(from, to);
    const geometry::Vec3 res = denom > 1.0e-12 ? (v - (from + to) * (dot(v, to) / denom)) : v;
    return res - to * dot(res, to);
}

void sortStructuralFamilies(std::array<StructuralFamily, MaxStructuralFamilies>& fams, uint8_t count) {
    const uint8_t n = std::min<uint8_t>(count, uint8_t(MaxStructuralFamilies));
    for (uint8_t i = 1; i < n; ++i) {
        const StructuralFamily key = fams[i];
        int j = int(i) - 1;
        while (j >= 0) {
            const auto& prev = fams[std::size_t(j)];
            const bool better = key.intensity > prev.intensity
                || (key.intensity == prev.intensity && uint8_t(key.kind) < uint8_t(prev.kind))
                || (key.intensity == prev.intensity && key.kind == prev.kind && key.dipRad < prev.dipRad);
            if (!better) break;
            fams[std::size_t(j + 1)] = prev;
            --j;
        }
        fams[std::size_t(j + 1)] = key;
    }
}

void mergeWeightedFamilies(std::array<StructuralFamily, MaxStructuralFamilies>& dst,
                           std::array<double, MaxStructuralFamilies>& dstWeight,
                           uint8_t& dstCount, geometry::Vec3 targetNormal,
                           const StructuralFamily& src, double srcWeight) {
    mergeFamilyImpl(dst, dstWeight, dstCount, targetNormal, src, srcWeight, false);
}

void mergeWeightedFamiliesCached(std::array<StructuralFamily, MaxStructuralFamilies>& dst,
                                 std::array<double, MaxStructuralFamilies>& dstWeight,
                                 uint8_t& dstCount,
                                 std::array<geometry::Vec3, MaxStructuralFamilies>& dstNormals,
                                 uint8_t& cachedNormalCount, geometry::Vec3 targetNormal,
                                 const StructuralFamily& src, double srcWeight) {
    mergeFamilyImpl(dst, dstWeight, dstCount, targetNormal, src, srcWeight, false, &dstNormals, &cachedNormalCount);
}

void recordStructuralFamily(CellFabric& cell, geometry::Vec3 cellNormal, const StructuralFamily& incoming) {
    if (!(incoming.intensity > 0.0f)) return;
    std::array<double, MaxStructuralFamilies> weights{};
    const uint8_t countBefore = std::min<uint8_t>(cell.familyCount, uint8_t(MaxStructuralFamilies));
    cell.familyCount = countBefore;
    for (std::size_t i = 0; i < countBefore; ++i) {
        weights[i] = std::clamp(double(cell.families[i].intensity), 0.0, 1.0);
        const geometry::Vec3 proj = projectUnitTangent(cell.families[i].strikeAxis, cellNormal);
        if (length(proj) > 0.5) cell.families[i].strikeAxis = proj;
    }

    const double inWeight = std::clamp(double(incoming.intensity), 0.0, 1.0);
    mergeFamilyImpl(cell.families, weights, cell.familyCount, cellNormal, incoming, inWeight, true);
    for (std::size_t i = 0; i < cell.familyCount; ++i) {
        cell.families[i].intensity = float(std::clamp(weights[i], 0.0, 1.0));
        weights[i] = double(cell.families[i].intensity);
    }
    sortFamiliesDeterministic(cell.families, weights, cell.familyCount);
}

void recordEdgeDeformationFamily(CellFabric& cell, geometry::Vec3 cellNormal, geometry::Vec3 strikeAtCell,
                                 BoundaryClass boundary, float dipAzimuthSign, double edgeGain, double ageYears) {
    const bool steep = boundary == BoundaryClass::Transform || boundary == BoundaryClass::Rift;
    const bool shear = boundary == BoundaryClass::Transform || boundary == BoundaryClass::PullApart;
    recordStructuralFamily(cell, cellNormal, {
        .strikeAxis = strikeAtCell,
        .dipRad = andersonDipForBoundary(boundary),
        .dipAzimuthSign = dipAzimuthSign,
        .intensity = float(edgeGain),
        .spacingM = steep ? 6.0f : 15.0f,
        .continuity = float(std::clamp(0.35 + 0.60 * edgeGain, 0.0, 1.0)),
        .competenceContrast = maxCompetenceContrastOf(cell),
        .phaseAgeYears = float(ageYears),
        .kind = shear ? StructuralFamilyKind::ShearZone : StructuralFamilyKind::Foliation,
    });
}

} // namespace derivean::tectonics
