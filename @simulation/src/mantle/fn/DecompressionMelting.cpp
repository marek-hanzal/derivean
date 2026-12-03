#include "mantle/fn/MantleMelting.hpp"

#include "mantle/fn/MantleMeltingInternal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcPetrology.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::mantle {
namespace {

template <int DepthSegs>
std::pair<MeltMoment, MeltMoment> integralAt(const TabulatedColumn<DepthSegs>& column, double q, bool depthWeighted) {
    const int d = std::min(int(std::sqrt(q) * DepthSegs), DepthSegs - 1);
    const double low = meltAscentAt<DepthSegs>(d);
    const double fraction = std::clamp((q - low) / (meltAscentAt<DepthSegs>(d + 1) - low), 0.0, 1.0);
    const auto& prefix = column.integrals[size_t(d)];
    const MeltMoment prefU = meltMomentToDouble(prefix.uniform);
    const MeltMoment uniform = blendMeltMoments(prefU, meltMomentToDouble(column.integrals[size_t(d + 1)].uniform), fraction);
    const MeltMoment depth = depthWeighted ? integrateMeltMoment(meltMomentToDouble(prefix.depth), prefU, uniform, q - low) : MeltMoment{};
    return {uniform, depth};
}

template <int DepthSegs>
ColumnEvaluation columnMeltAt(const TabulatedColumn<DepthSegs>& column, double lidM, double buoyantShare) {
    const double onsetM = double(column.onsetDepthM);
    const double depth = onsetM - std::max(0.0, lidM);
    if (depth <= 0.0 || onsetM <= 0.0) return {};
    const double q = depth / onsetM;
    const auto [uniform, depthMoment] = integralAt(column, q, buoyantShare > 0.0);
    MeltMoment moments = uniform;
    if (buoyantShare > 0.0) {
        const double relativeShearDepth = petrology::AsthenosphereShearDepthM / onsetM;
        const double cappedQ = std::max(0.0, q - relativeShearDepth);
        const MeltMoment below = cappedQ > 0.0 ? integralAt(column, cappedQ, true).second : MeltMoment{};
        const MeltMoment buoyant{(depthMoment.mass - below.mass) / relativeShearDepth,
                                 (depthMoment.thermal - below.thermal) / relativeShearDepth,
                                 (depthMoment.water - below.water) / relativeShearDepth,
                                 (depthMoment.carbon - below.carbon) / relativeShearDepth};
        moments = blendMeltMoments(uniform, buoyant, buoyantShare);
    }
    const double meltColumn = std::min(depth, onsetM * moments.mass);
    const double thermalColumn = std::min(depth, onsetM * moments.thermal);
    const double waterColumn = std::min(depth, onsetM * moments.water);
    const double carbonColumn = std::min(depth, onsetM * moments.carbon);
    const double shearedDepth = std::min(depth, petrology::AsthenosphereShearDepthM);
    const double buoyantFluxDepth = depth - shearedDepth + 0.5 * shearedDepth * (shearedDepth / petrology::AsthenosphereShearDepthM);
    const double sourceFluxDepth = std::lerp(depth, buoyantFluxDepth, buoyantShare);
    return {depth, meltColumn, thermalColumn, waterColumn, carbonColumn, sourceFluxDepth};
}

template <int DepthSegs>
ColumnEvaluation evaluateSlice(const MeltingSlice<DepthSegs>& slice, int potentialSegs,
                               double potentialK, double lidM, double buoyantShare) {
    if (potentialK <= slice.solidusPotentialK) return {};
    const double tempShare = std::min(1.0, (potentialK - slice.solidusPotentialK)
                                         / (slice.liquidusPotentialK - slice.solidusPotentialK));
    const double index = tempShare * potentialSegs;
    const int t = std::min(int(index), potentialSegs - 1);
    const double fraction = index - t;
    return blendColumnEvaluations(columnMeltAt(slice.columns[size_t(t)], lidM, buoyantShare),
                                  columnMeltAt(slice.columns[size_t(t + 1)], lidM, buoyantShare), fraction);
}

ColumnEvaluation evaluateWaterSlice(int sliceIdx, double potentialK, double lidM, double share) {
    if (sliceIdx == 0)
        return evaluateSlice(dryMeltingSlice(), DryPotentialSegments, potentialK, lidM, share);
    return evaluateSlice(hydrousMeltingGrid().slices[size_t(sliceIdx - 1)], HydrousPotentialSegments, potentialK, lidM, share);
}

} // namespace

MantleWaterSliceLookup prepareMantleWaterLookup(double waterMassFraction) {
    if (!(waterMassFraction > 0.0) || !std::isfinite(waterMassFraction))
        return {0.0, 0, 0, 0.0, true, true};
    if (waterMassFraction > MaxTabulatedWater)
        return {waterMassFraction, 0, 0, 0.0, false, false};
    const double u = std::sqrt(waterMassFraction / MaxTabulatedWater) * HydrousWaterSlices;
    const int lowIdx = std::min(int(u), HydrousWaterSlices - 1);
    return {waterMassFraction, lowIdx, lowIdx + 1, u - double(lowIdx), false, true};
}

DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare,
                                          const MantleWaterSliceLookup& water, double basaltFraction) {
    if (!(potentialK > 0.0) || !(basaltFraction > 0.0) || !std::isfinite(potentialK) || !std::isfinite(lidM) ||
        !std::isfinite(buoyantShare) || !std::isfinite(basaltFraction) || lidM >= MeltMaximumDepth)
        return {};
    const double share = std::clamp(buoyantShare, 0.0, 1.0);
    // Nielsen & Hopper (2004): depletion raises the solidus by 440 D / (1 - D),
    // while sensible heat uses the actual unshifted source potential temperature.
    // Xie & Tackley (2004): scale remaining fertility smoothly to zero as extractable
    // basalt is exhausted (preserving hot Archean komatiitic melting for fertile pyrolite).
    const double lookupK = potentialK - petrology::peridotiteDepletionShiftK(basaltFraction);
    if (!(lookupK > 0.0)) return {};
    const double capacity = std::min(1.0, basaltFraction / petrology::PrimordialBasaltFraction);
    const auto capAndFinish = [&](ColumnEvaluation eval) {
        const double maxMelt = capacity * eval.sourceFluxDepth;
        if (eval.meltColumn > maxMelt && eval.meltColumn > 0.0) {
            const double scale = maxMelt / eval.meltColumn;
            eval.meltColumn = maxMelt;
            eval.thermalColumn *= scale;
            eval.waterColumn *= scale;
            eval.carbonColumn *= scale;
        }
        return toDecompressionMelting(eval, potentialK);
    };
    if (water.useDry)
        return capAndFinish(evaluateSlice(dryMeltingSlice(), DryPotentialSegments, lookupK, lidM, share));
    if (!water.tabulated) {
        auto result = hydrousDecompressionMelting(lookupK, lidM, share, water.waterMassFraction);
        const double maxMelt = capacity * result.sourceFluxDepthM;
        if (result.meltColumnM > maxMelt && result.meltColumnM > 0.0) {
            const double scale = maxMelt / result.meltColumnM;
            result.meltColumnM = maxMelt;
            result.waterEquivalentColumnM *= scale;
            result.carbonEquivalentColumnM *= scale;
        }
        if (result.meltColumnM > 0.0) result.meltPotentialK *= potentialK / lookupK;
        return result;
    }
    const auto low = evaluateWaterSlice(water.lowSlice, lookupK, lidM, share);
    const auto high = evaluateWaterSlice(water.highSlice, lookupK, lidM, share);
    return capAndFinish(blendColumnEvaluations(low, high, water.waterFrac));
}

DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare,
                                          double waterMassFraction, double basaltFraction) {
    return decompressionMelting(potentialK, lidM, buoyantShare, prepareMantleWaterLookup(waterMassFraction), basaltFraction);
}

} // namespace derivean::mantle
