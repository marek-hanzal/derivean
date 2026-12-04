#include "mantle/fn/MantleMelting.hpp"

#include "mantle/fn/MantleMeltingInternal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcPetrology.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::mantle {
namespace {

template <int DepthSegs>
double columnMassOnlyAt(const TabulatedColumn<DepthSegs>& column, double lidM) {
    const double onsetM = double(column.onsetDepthM);
    const double depth = onsetM - std::max(0.0, lidM);
    if (depth <= 0.0 || onsetM <= 0.0) return 0.0;
    const double q = depth / onsetM;
    const int d = std::min(int(std::sqrt(q) * DepthSegs), DepthSegs - 1);
    const double low = meltAscentAt<DepthSegs>(d);
    const double fraction = std::clamp((q - low) / (meltAscentAt<DepthSegs>(d + 1) - low), 0.0, 1.0);
    const double mass = std::lerp(double(column.integrals[size_t(d)].uniform.mass),
                                  double(column.integrals[size_t(d + 1)].uniform.mass), fraction);
    return std::min(depth, onsetM * mass);
}

} // namespace

double solveSelfConsistentMeltRoofM(double potentialK, double baseRoofM, double lidM,
                                    double overburdenM, const MantleWaterSliceLookup& water,
                                    double basaltFraction) {
    if (!(potentialK > 0.0) || !(basaltFraction > 0.0) || !std::isfinite(potentialK) || !std::isfinite(basaltFraction)
        || baseRoofM >= lidM)
        return baseRoofM;
    const double lookupK = potentialK - petrology::peridotiteDepletionShiftK(basaltFraction);
    if (!(lookupK > 0.0)) return baseRoofM;
    const double capacity = std::min(1.0, basaltFraction / petrology::PrimordialBasaltFraction);
    if (!water.tabulated) {
        double z = baseRoofM;
        for (int it = 0; it < 6; ++it) {
            const auto col = hydrousDecompressionMelting(lookupK, z, 0.0, water.waterMassFraction);
            const double meltM = std::min(col.meltColumnM, capacity * col.sourceFluxDepthM);
            const double nextZ = std::max(baseRoofM, overburdenM + meltM);
            if (std::abs(nextZ - z) <= 1.0) return nextZ;
            z = 0.5 * (z + nextZ);
        }
        return z;
    }

    // Precompute the 2 (dry) or 4 (hydrous) temperature-bracketed column pointers once before iterating.
    const auto resolveDry = [&](const MeltingSlice<DryDepthSegments>& sl,
                                const TabulatedColumn<DryDepthSegments>*& c0,
                                const TabulatedColumn<DryDepthSegments>*& c1, double& f) {
        if (lookupK <= sl.solidusPotentialK) { c0 = c1 = nullptr; f = 0.0; return; }
        const double idx = std::min(1.0, (lookupK - sl.solidusPotentialK) / (sl.liquidusPotentialK - sl.solidusPotentialK))
                         * DryPotentialSegments;
        const int t = std::min(int(idx), DryPotentialSegments - 1);
        c0 = &sl.columns[size_t(t)];
        c1 = &sl.columns[size_t(t + 1)];
        f = idx - double(t);
    };
    const auto resolveHyd = [&](const MeltingSlice<HydrousDepthSegments>& sl,
                                const TabulatedColumn<HydrousDepthSegments>*& c0,
                                const TabulatedColumn<HydrousDepthSegments>*& c1, double& f) {
        if (lookupK <= sl.solidusPotentialK) { c0 = c1 = nullptr; f = 0.0; return; }
        const double idx = std::min(1.0, (lookupK - sl.solidusPotentialK) / (sl.liquidusPotentialK - sl.solidusPotentialK))
                         * HydrousPotentialSegments;
        const int t = std::min(int(idx), HydrousPotentialSegments - 1);
        c0 = &sl.columns[size_t(t)];
        c1 = &sl.columns[size_t(t + 1)];
        f = idx - double(t);
    };

    const TabulatedColumn<DryDepthSegments>* d0 = nullptr, * d1 = nullptr;
    double df = 0.0;
    const TabulatedColumn<HydrousDepthSegments>* hL0 = nullptr, * hL1 = nullptr, * hH0 = nullptr, * hH1 = nullptr;
    double hLf = 0.0, hHf = 0.0;

    if (water.useDry) {
        resolveDry(dryMeltingSlice(), d0, d1, df);
        if (!d0) return baseRoofM;
    } else {
        const auto& grid = hydrousMeltingGrid();
        if (water.lowSlice == 0) resolveDry(dryMeltingSlice(), d0, d1, df);
        else resolveHyd(grid.slices[size_t(water.lowSlice - 1)], hL0, hL1, hLf);
        resolveHyd(grid.slices[size_t(water.highSlice - 1)], hH0, hH1, hHf);
        if (!d0 && !hL0 && !hH0) return baseRoofM;
    }

    double z = baseRoofM;
    for (int it = 0; it < 6; ++it) {
        double meltM = 0.0;
        double sourceDepthM = 0.0;
        const double clampedZ = std::max(0.0, z);
        const auto depthAt = [&](double onset) { return std::max(0.0, onset - clampedZ); };
        if (water.useDry) {
            meltM = std::lerp(columnMassOnlyAt(*d0, z), columnMassOnlyAt(*d1, z), df);
            sourceDepthM = std::lerp(depthAt(double(d0->onsetDepthM)), depthAt(double(d1->onsetDepthM)), df);
        } else {
            const double loM = (water.lowSlice == 0)
                ? (d0 ? std::lerp(columnMassOnlyAt(*d0, z), columnMassOnlyAt(*d1, z), df) : 0.0)
                : (hL0 ? std::lerp(columnMassOnlyAt(*hL0, z), columnMassOnlyAt(*hL1, z), hLf) : 0.0);
            const double loD = (water.lowSlice == 0)
                ? (d0 ? std::lerp(depthAt(double(d0->onsetDepthM)), depthAt(double(d1->onsetDepthM)), df) : 0.0)
                : (hL0 ? std::lerp(depthAt(double(hL0->onsetDepthM)), depthAt(double(hL1->onsetDepthM)), hLf) : 0.0);
            const double hiM = hH0 ? std::lerp(columnMassOnlyAt(*hH0, z), columnMassOnlyAt(*hH1, z), hHf) : 0.0;
            const double hiD = hH0 ? std::lerp(depthAt(double(hH0->onsetDepthM)), depthAt(double(hH1->onsetDepthM)), hHf) : 0.0;
            meltM = std::lerp(loM, hiM, water.waterFrac);
            sourceDepthM = std::lerp(loD, hiD, water.waterFrac);
        }
        meltM = std::min(meltM, capacity * sourceDepthM);
        const double nextZ = std::max(baseRoofM, overburdenM + meltM);
        if (std::abs(nextZ - z) <= 1.0) return nextZ;
        z = 0.5 * (z + nextZ);
    }
    return z;
}

} // namespace derivean::mantle
