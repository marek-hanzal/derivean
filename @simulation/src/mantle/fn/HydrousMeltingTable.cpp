#include "mantle/fn/MantleMeltingInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcPetrology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::mantle {
namespace {

template <int DepthSegs, typename OnsetFn, typename MeltFn>
void populateSlice(MeltingSlice<DepthSegs>& slice, int potentialSegs, OnsetFn&& onsetFn, MeltFn&& meltFn) {
    slice.columns.resize(size_t(potentialSegs) + 1);
    for (int t = 1; t < potentialSegs; ++t) {
        const double potential = std::lerp(slice.solidusPotentialK, slice.liquidusPotentialK,
                                           double(t) / potentialSegs);
        const double onset = onsetFn(potential);
        auto& col = slice.columns[size_t(t)];
        col.onsetDepthM = float(onset / MeltPressurePerMetre);
        if (onset <= 0.0) continue;
        MeltMoment previous = onset == MeltMaximumPressure ? meltFn(potential, onset) : MeltMoment{};
        MeltMoment accUniform{}, accDepth{};
        for (int d = 1; d <= DepthSegs; ++d) {
            const double q = meltAscentAt<DepthSegs>(d);
            const auto current = meltFn(potential, onset * (1.0 - q));
            const double span = q - meltAscentAt<DepthSegs>(d - 1);
            const auto uniform = integrateMeltMoment(accUniform, previous, current, span);
            const auto depth = integrateMeltMoment(accDepth, accUniform, uniform, span);
            col.integrals[size_t(d)] = {meltMomentToFloat(uniform), meltMomentToFloat(depth)};
            accUniform = uniform;
            accDepth = depth;
            previous = current;
        }
    }
    auto& full = slice.columns.back();
    full.onsetDepthM = float(MeltMaximumDepth);
    const double moltenThermal = meltThermalMoment(1.0);
    for (int d = 1; d <= DepthSegs; ++d) {
        const double q = meltAscentAt<DepthSegs>(d);
        const double first = 0.5 * q * q;
        full.integrals[size_t(d)] = {
            meltMomentToFloat({q, q * moltenThermal, q, q}),
            meltMomentToFloat({first, first * moltenThermal, first, first})
        };
    }
}

double dryOnsetPressure(double potentialK) {
    const auto solidusPotential = [](double pressure) {
        return petrology::dryPeridotiteCurve(pressure).solidus * core::exact::exp(-MeltAdiabat * pressure);
    };
    static const double baseSolidus = solidusPotential(MeltMaximumPressure);
    if (potentialK >= baseSolidus) return MeltMaximumPressure;
    double low = 0.0, high = MeltMaximumPressure;
    for (int i = 0; i < 32; ++i) {
        const double middle = std::midpoint(low, high);
        if (potentialK > solidusPotential(middle)) low = middle;
        else high = middle;
    }
    return std::midpoint(low, high);
}

MeltMoment dryAdiabaticMelt(double potentialK, double pressure) {
    const auto curve = petrology::dryPeridotiteCurve(pressure);
    const double unmeltedK = potentialK * core::exact::exp(MeltAdiabat * pressure);
    if (unmeltedK <= curve.solidus) return {};
    static const double fullMeltCooling = core::exact::exp(-MeltEntropyRatio);
    static const double fullThermalMoment = meltThermalMoment(1.0);
    if (unmeltedK * fullMeltCooling >= curve.liquidus) return {1.0, fullThermalMoment, 1.0, 1.0};
    double low = 0.0, high = petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK);
    for (int i = 0; i < 22; ++i) {
        const double middle = std::midpoint(low, high);
        const double cooledK = unmeltedK * core::exact::exp(-MeltEntropyRatio * middle);
        if (petrology::equilibriumPeridotiteMeltFraction(curve, cooledK) > middle) low = middle;
        else high = middle;
    }
    return momentForMelt(std::midpoint(low, high));
}

double hydrousSolidusPotentialK(double pressurePa, double bulkWaterReq) {
    const double w0 = std::min(petrology::hydrousPeridotiteWaterSatWtPercent(pressurePa), bulkWaterReq);
    const double shift = petrology::hydrousPeridotiteSolidusShiftK(w0);
    return (petrology::dryPeridotiteCurve(pressurePa).solidus - shift) * core::exact::exp(-MeltAdiabat * pressurePa);
}

// Golden-section minimization of the strictly unimodal hydrous solidus potential temperature
// T_sol_pot(P) on [0, 3.5 GPa] finds exact (pStar, minSolidusK) for a water slice in 42 evals.
std::pair<double, double> findHydrousSolidusMinimum(double bulkWaterReq) {
    if (!(bulkWaterReq > 0.0)) return {0.0, petrology::dryPeridotiteCurve(0.0).solidus};
    // Saturation crossover P_sat where sat(P) == bulkWaterReq bounds the dip tightly.
    double lo = 0.0, hi = 3.5e9;
    constexpr double InvPhi = 0.6180339887498948482;
    double x1 = hi - InvPhi * (hi - lo);
    double x2 = lo + InvPhi * (hi - lo);
    double f1 = hydrousSolidusPotentialK(x1, bulkWaterReq);
    double f2 = hydrousSolidusPotentialK(x2, bulkWaterReq);
    for (int it = 0; it < 42; ++it) {
        if (f1 < f2) {
            hi = x2;
            x2 = x1; f2 = f1;
            x1 = hi - InvPhi * (hi - lo);
            f1 = hydrousSolidusPotentialK(x1, bulkWaterReq);
        } else {
            lo = x1;
            x1 = x2; f1 = f2;
            x2 = lo + InvPhi * (hi - lo);
            f2 = hydrousSolidusPotentialK(x2, bulkWaterReq);
        }
    }
    const double pStar = std::midpoint(lo, hi);
    return {pStar, hydrousSolidusPotentialK(pStar, bulkWaterReq)};
}

// Given the unimodal minimum pStar, T_sol_pot(P) is strictly increasing on [pStar, MeltMaximumPressure],
// so a single 22-step bisection locates the exact onset pressure even < 0.1 K above solidus.
double bisectHydrousOnset(double potentialK, double pStart, double bulkWaterReq) {
    if (potentialK >= hydrousSolidusPotentialK(MeltMaximumPressure, bulkWaterReq)) return MeltMaximumPressure;
    if (potentialK <= hydrousSolidusPotentialK(pStart, bulkWaterReq)) return 0.0;
    double lo = pStart, hi = MeltMaximumPressure;
    for (int i = 0; i < 22; ++i) {
        const double mid = std::midpoint(lo, hi);
        if (potentialK > hydrousSolidusPotentialK(mid, bulkWaterReq)) lo = mid;
        else hi = mid;
    }
    return std::midpoint(lo, hi);
}

double hydrousMeltAt(double potentialK, double pressurePa, double waterMassFraction) {
    const auto curve = petrology::dryPeridotiteCurve(pressurePa);
    const double unmeltedK = potentialK * core::exact::exp(MeltAdiabat * pressurePa);
    const double bulkWtPercent = 100.0 * std::min(1.0, waterMassFraction);
    const double saturation = petrology::hydrousPeridotiteWaterSatWtPercent(pressurePa);
    const double w0 = std::min(saturation, bulkWtPercent / petrology::PeridotiteWaterPartition);
    const double maxShift = petrology::hydrousPeridotiteSolidusShiftK(w0);
    if (unmeltedK + maxShift <= curve.solidus) return 0.0;
    const auto residual = [&](double f) {
        const double water = std::min(saturation, bulkWtPercent / (petrology::PeridotiteWaterPartition + (1.0 - petrology::PeridotiteWaterPartition) * f));
        const double shift = petrology::hydrousPeridotiteSolidusShiftK(water);
        return petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK * core::exact::exp(-MeltEntropyRatio * f) + shift) - f;
    };
    const double hi = petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK + maxShift);
    return core::illinoisRoot(0.0, hi, hi, residual(hi), residual, 24, 1.0e-5);
}

double peakLiquidusPotentialK() {
    double best = 0.0;
    for (int k = 0; k <= 40; ++k) {
        const double p = (MeltMaximumPressure * k) / 40.0;
        const double tp = petrology::dryPeridotiteCurve(p).liquidus * core::exact::exp(MeltEntropyRatio - MeltAdiabat * p);
        if (tp > best) best = tp;
    }
    return best;
}

} // namespace

const MeltingSlice<DryDepthSegments>& dryMeltingSlice() {
    static const MeltingSlice<DryDepthSegments> slice = [] {
        MeltingSlice<DryDepthSegments> result{petrology::dryPeridotiteCurve(0.0).solidus, peakLiquidusPotentialK(), {}};
        populateSlice(result, DryPotentialSegments, dryOnsetPressure, dryAdiabaticMelt);
        return result;
    }();
    return slice;
}

DecompressionMelting hydrousDecompressionMelting(double potentialK, double lidM, double share, double waterMassFraction) {
    const double clampedLidM = std::max(0.0, lidM);
    const double lidPressure = clampedLidM * MeltPressurePerMetre;
    const double bulkWaterReq = 100.0 * std::min(1.0, waterMassFraction) / 0.01;
    const auto [pStar, minSolidus] = findHydrousSolidusMinimum(bulkWaterReq);
    if (potentialK <= minSolidus) return {};
    const double onsetPressurePa = bisectHydrousOnset(potentialK, std::max(lidPressure, pStar), bulkWaterReq);
    const double depth = onsetPressurePa / MeltPressurePerMetre - clampedLidM;
    if (depth <= 0.0) return {};

    constexpr std::array<double, 8> glX{
        -0.960289856497536231684, -0.796666477413626739592, -0.525532409916328985818, -0.183434642495649804939,
         0.183434642495649804939,  0.525532409916328985818,  0.796666477413626739592,  0.960289856497536231684
    };
    constexpr std::array<double, 8> glW{
        0.101228536290376259153, 0.222381034453374470544, 0.313706645877887287338, 0.362683783378361982965,
        0.362683783378361982965, 0.313706645877887287338, 0.222381034453374470544, 0.101228536290376259153
    };
    double meltCol = 0.0, thermCol = 0.0, waterCol = 0.0, carbonCol = 0.0, fluxDepth = 0.0;
    const double halfDepth = 0.5 * depth;
    const double midDepth = clampedLidM + halfDepth;
    for (size_t q = 0; q < glX.size(); ++q) {
        const double z = midDepth + halfDepth * glX[q];
        const double weight = halfDepth * glW[q] * std::lerp(1.0, std::min(1.0, (z - clampedLidM) / petrology::AsthenosphereShearDepthM), share);
        const auto m = momentForMelt(hydrousMeltAt(potentialK, z * MeltPressurePerMetre, waterMassFraction));
        meltCol += weight * m.mass;
        thermCol += weight * m.thermal;
        waterCol += weight * m.water;
        carbonCol += weight * m.carbon;
        fluxDepth += weight;
    }
    return toDecompressionMelting({depth, std::min(depth, meltCol), thermCol,
                                   std::min(depth, waterCol), std::min(depth, carbonCol), fluxDepth}, potentialK);
}

const HydrousMeltingGrid& hydrousMeltingGrid() {
    static const HydrousMeltingGrid grid = [] {
        HydrousMeltingGrid result;
        const double liquidusPotential = peakLiquidusPotentialK();
        for (int s = 1; s <= HydrousWaterSlices; ++s) {
            const double u = double(s) / HydrousWaterSlices;
            const double water = MaxTabulatedWater * u * u;
            const double bulkWaterReq = 100.0 * std::min(1.0, water) / 0.01;
            const auto [pStar, minSolidus] = findHydrousSolidusMinimum(bulkWaterReq);
            auto& slice = result.slices[size_t(s - 1)];
            slice.solidusPotentialK = minSolidus;
            slice.liquidusPotentialK = liquidusPotential;
            populateSlice(slice, HydrousPotentialSegments,
                [pStar, bulkWaterReq](double potential) { return bisectHydrousOnset(potential, pStar, bulkWaterReq); },
                [water](double potential, double pressure) { return momentForMelt(hydrousMeltAt(potential, pressure, water)); });
        }
        return result;
    }();
    return grid;
}

} // namespace derivean::mantle
